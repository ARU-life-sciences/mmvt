//! POSIX basic regular expressions as glibc's `regcomp(re, s, REG_NOSUB
//! [| REG_ICASE])` reads them and `regexec` tests them, for the `~` and
//! `!~` operators (bcftools calls the C library; this is glibc 2.35's
//! syntax, `RE_SYNTAX_POSIX_BASIC`, in the C locale).
//!
//! What that syntax has: `.` (any byte, newline included), bracket
//! expressions (`[a-z]`, `[^]x]`, `[[:alpha:]]`, `[[=a=]]`, `[[.-.]]`,
//! ranges by byte value, a backslash is literal inside), `*`, `\+`, `\?`,
//! `\{m,n\}` (at most 32767), groups `\(...\)`, alternation `\|`, back
//! references `\1` to `\9`, the anchors `^` and `$` (only where POSIX
//! makes them anchors: `^` first in the expression or after `\(` or
//! `\|`, `$` last or before `\)` or `\|`; elsewhere they are literal), and
//! GNU's `\w \W \s \S \b \B \< \> \` \'`. A `*` where an expression has
//! to start is literal; `\{` there, or two repetitions in a row
//! (`a**`, `a*\{2\}`), is an error, as in glibc.
//!
//! With `REG_ICASE`, glibc uppercases the subject and the pattern, except
//! the byte after a backslash and the names of character classes (and
//! `[:lower:]`/`[:upper:]` mean `[:alpha:]`); so does this.
//!
//! Only whether there is a match is computed (`REG_NOSUB`).

use std::fmt;

/// A compiled expression.
#[derive(Clone)]
pub(crate) struct Regex {
    prog: Vec<Inst>,
    sets: Vec<[bool; 256]>,
    nsub: usize,
    nreg: usize,
    backrefs: bool,
    icase: bool,
}

impl fmt::Debug for Regex {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "Regex({} instructions)", self.prog.len())
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Ctx {
    LineFirst,
    LineLast,
    BufFirst,
    BufLast,
    WordFirst,
    WordLast,
    InsideWord,
    InsideNotWord,
}

#[derive(Clone, Copy, Debug)]
enum Inst {
    Char(u8),
    Any,
    Set(usize),
    Split(usize, usize),
    Jmp(usize),
    Assert(Ctx),
    Save(usize),
    Backref(usize),
    RepStart(usize),
    RepCheck(usize),
    Match,
}

#[derive(Clone, Debug)]
enum Node {
    Char(u8),
    Any,
    Set(Box<[bool; 256]>),
    Assert(Ctx),
    Group(usize, Option<Box<Node>>),
    Backref(usize),
    Concat(Vec<Node>),
    Alt(Option<Box<Node>>, Option<Box<Node>>),
    Repeat(Box<Node>, u32, Option<u32>),
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum T {
    Character,
    End,
    BackSlash,
    Alt,
    BackRef,
    Anchor,
    Word,
    NotWord,
    Space,
    NotSpace,
    OpenSubexp,
    CloseSubexp,
    DupPlus,
    DupQuestion,
    DupAsterisk,
    OpenDupNum,
    CloseDupNum,
    OpenBracket,
    Period,
}

#[derive(Clone, Copy, Debug)]
struct Token {
    t: T,
    c: u8,
    ctx: Ctx,
    len: usize,
}

// glibc's error messages (regerror)
const BADRPT: &str = "Invalid preceding regular expression";
const EBRACK: &str = "Unmatched [, [^, [:, [., or [=";
const EPAREN: &str = "Unmatched ( or \\(";
const ERPAREN: &str = "Unmatched ) or \\)";
const BADBR: &str = "Invalid content of \\{\\}";
const EBRACE: &str = "Unmatched \\{";
const ERANGE: &str = "Invalid range end";
const ECTYPE: &str = "Invalid character class name";
const ECOLLATE: &str = "Invalid collation character";
const EESCAPE: &str = "Trailing backslash";
const ESUBREG: &str = "Invalid back reference";
const ESIZE: &str = "Regular expression too big";

const RE_DUP_MAX: i64 = 0x7fff;

struct Parser<'a> {
    raw: &'a [u8],
    tr: Vec<u8>,
    i: usize,
    nsub: usize,
    completed: u32,
    icase: bool,
}

fn is_word(c: u8) -> bool {
    c.is_ascii_alphanumeric() || c == b'_'
}

fn class(name: &[u8], icase: bool) -> Option<[bool; 256]> {
    let name: &[u8] = if icase && (name == b"upper" || name == b"lower") { b"alpha" } else { name };
    let f: fn(u8) -> bool = match name {
        b"alnum" => |c| c.is_ascii_alphanumeric(),
        b"cntrl" => |c| c < 32 || c == 127,
        b"lower" => |c| c.is_ascii_lowercase(),
        b"space" => |c| matches!(c, b' ' | b'\t' | b'\n' | b'\x0b' | b'\x0c' | b'\r'),
        b"alpha" => |c| c.is_ascii_alphabetic(),
        b"digit" => |c| c.is_ascii_digit(),
        b"print" => |c| (32..127).contains(&c),
        b"upper" => |c| c.is_ascii_uppercase(),
        b"blank" => |c| c == b' ' || c == b'\t',
        b"graph" => |c| (33..127).contains(&c),
        b"punct" => |c| (33..127).contains(&c) && !c.is_ascii_alphanumeric(),
        b"xdigit" => |c| c.is_ascii_hexdigit(),
        _ => return None,
    };
    let mut s = [false; 256];
    for (c, x) in s.iter_mut().enumerate() {
        *x = f(c as u8);
    }
    Some(s)
}

/// A bracket expression's element.
enum Elem {
    Char(u8),
    Coll(Vec<u8>),
    Equiv(Vec<u8>),
    Class(Vec<u8>),
}

impl Parser<'_> {
    fn len(&self) -> usize {
        self.raw.len()
    }

    /// `peek_token` at `self.i`.
    fn peek(&self, caret_here: bool) -> Token {
        self.peek_at(self.i, caret_here)
    }

    fn peek_at(&self, i: usize, caret_here: bool) -> Token {
        let mut tok = Token { t: T::Character, c: 0, ctx: Ctx::LineFirst, len: 1 };
        if i >= self.len() {
            tok.t = T::End;
            tok.len = 0;
            return tok;
        }
        let c = self.tr[i];
        tok.c = c;
        if c == b'\\' {
            if i + 1 >= self.len() {
                tok.t = T::BackSlash;
                return tok;
            }
            let c2 = self.raw[i + 1];
            tok.c = c2;
            tok.len = 2;
            match c2 {
                b'|' => tok.t = T::Alt,
                b'1'..=b'9' => {
                    tok.t = T::BackRef;
                    tok.c = c2 - b'1';
                }
                b'<' => (tok.t, tok.ctx) = (T::Anchor, Ctx::WordFirst),
                b'>' => (tok.t, tok.ctx) = (T::Anchor, Ctx::WordLast),
                // \b and \B become alternatives below; marked with c
                b'b' => (tok.t, tok.ctx) = (T::Anchor, Ctx::InsideWord),
                b'B' => (tok.t, tok.ctx) = (T::Anchor, Ctx::InsideNotWord),
                b'w' => tok.t = T::Word,
                b'W' => tok.t = T::NotWord,
                b's' => tok.t = T::Space,
                b'S' => tok.t = T::NotSpace,
                b'`' => (tok.t, tok.ctx) = (T::Anchor, Ctx::BufFirst),
                b'\'' => (tok.t, tok.ctx) = (T::Anchor, Ctx::BufLast),
                b'(' => tok.t = T::OpenSubexp,
                b')' => tok.t = T::CloseSubexp,
                b'+' => tok.t = T::DupPlus,
                b'?' => tok.t = T::DupQuestion,
                b'{' => tok.t = T::OpenDupNum,
                b'}' => tok.t = T::CloseDupNum,
                _ => {}
            }
            return tok;
        }
        match c {
            b'*' => tok.t = T::DupAsterisk,
            b'[' => tok.t = T::OpenBracket,
            b'.' => tok.t = T::Period,
            b'^' => {
                if caret_here || i == 0 {
                    (tok.t, tok.ctx) = (T::Anchor, Ctx::LineFirst);
                }
            }
            b'$' => {
                let anchor = if i + 1 != self.len() {
                    let next = self.peek_at(i + 1, caret_here);
                    next.t == T::Alt || next.t == T::CloseSubexp
                } else {
                    true
                };
                if anchor {
                    (tok.t, tok.ctx) = (T::Anchor, Ctx::LineLast);
                }
            }
            _ => {}
        }
        tok
    }

    fn fetch(&mut self, caret_here: bool) -> Token {
        let t = self.peek(caret_here);
        self.i += t.len;
        t
    }

    fn reg_exp(&mut self, tok: &mut Token, nest: usize) -> Result<Option<Node>, &'static str> {
        let mut tree = self.branch(tok, nest)?;
        while tok.t == T::Alt {
            *tok = self.fetch(true);
            let b = if tok.t != T::Alt && tok.t != T::End && (nest == 0 || tok.t != T::CloseSubexp) {
                self.branch(tok, nest)?
            } else {
                None
            };
            tree = Some(Node::Alt(tree.map(Box::new), b.map(Box::new)));
        }
        Ok(tree)
    }

    fn branch(&mut self, tok: &mut Token, nest: usize) -> Result<Option<Node>, &'static str> {
        let mut parts = Vec::new();
        if let Some(e) = self.expression(tok, nest)? {
            parts.push(e);
        }
        while tok.t != T::Alt && tok.t != T::End && (nest == 0 || tok.t != T::CloseSubexp) {
            if let Some(e) = self.expression(tok, nest)? {
                parts.push(e);
            }
        }
        Ok(match parts.len() {
            0 => None,
            1 => parts.pop(),
            _ => Some(Node::Concat(parts)),
        })
    }

    fn expression(&mut self, tok: &mut Token, nest: usize) -> Result<Option<Node>, &'static str> {
        let mut tree = match tok.t {
            T::Character => Some(Node::Char(tok.c)),
            T::OpenSubexp => Some(self.sub_exp(tok, nest)?),
            T::OpenBracket => Some(self.bracket()?),
            T::BackRef => {
                if self.completed & (1 << tok.c) == 0 {
                    return Err(ESUBREG);
                }
                Some(Node::Backref(tok.c as usize))
            }
            T::OpenDupNum => return Err(BADRPT),
            T::DupAsterisk | T::DupPlus | T::DupQuestion | T::CloseDupNum => Some(Node::Char(tok.c)),
            T::CloseSubexp => return Err(ERPAREN),
            T::Anchor => {
                let node = match (tok.ctx, tok.c) {
                    (Ctx::InsideWord, b'b') => Node::Alt(
                        Some(Box::new(Node::Assert(Ctx::WordFirst))),
                        Some(Box::new(Node::Assert(Ctx::WordLast))),
                    ),
                    (Ctx::InsideNotWord, b'B') => Node::Alt(
                        Some(Box::new(Node::Assert(Ctx::InsideWord))),
                        Some(Box::new(Node::Assert(Ctx::InsideNotWord))),
                    ),
                    (c, _) => Node::Assert(c),
                };
                // anchors take no repetition: "^*" is ^ and a literal *
                *tok = self.fetch(false);
                return Ok(Some(node));
            }
            T::Period => Some(Node::Any),
            T::Word | T::NotWord => {
                let mut s = class(b"alnum", false).expect("known");
                s[b'_' as usize] = true;
                if tok.t == T::NotWord {
                    s.iter_mut().for_each(|x| *x = !*x);
                }
                Some(Node::Set(Box::new(s)))
            }
            T::Space | T::NotSpace => {
                let mut s = class(b"space", false).expect("known");
                if tok.t == T::NotSpace {
                    s.iter_mut().for_each(|x| *x = !*x);
                }
                Some(Node::Set(Box::new(s)))
            }
            T::Alt | T::End => return Ok(None),
            T::BackSlash => return Err(EESCAPE),
        };
        *tok = self.fetch(false);
        while matches!(tok.t, T::DupAsterisk | T::DupPlus | T::DupQuestion | T::OpenDupNum) {
            tree = self.dup_op(tree, tok)?;
            // in BRE consecutive duplications are not allowed
            if matches!(tok.t, T::DupAsterisk | T::OpenDupNum) {
                return Err(BADRPT);
            }
        }
        Ok(tree)
    }

    fn sub_exp(&mut self, tok: &mut Token, nest: usize) -> Result<Node, &'static str> {
        let cur = self.nsub;
        self.nsub += 1;
        *tok = self.fetch(true);
        let inner = if tok.t == T::CloseSubexp {
            None
        } else {
            let t = self.reg_exp(tok, nest + 1)?;
            if tok.t != T::CloseSubexp {
                return Err(EPAREN);
            }
            t
        };
        if cur <= 8 {
            self.completed |= 1 << cur;
        }
        Ok(Node::Group(cur, inner.map(Box::new)))
    }

    /// `fetch_number`: -1 for none, -2 for an invalid one.
    fn number(&mut self, tok: &mut Token) -> i64 {
        let mut num: i64 = -1;
        loop {
            *tok = self.fetch(false);
            let c = tok.c;
            if tok.t == T::End {
                return -2;
            }
            if tok.t == T::CloseDupNum || c == b',' {
                break;
            }
            num = if tok.t != T::Character || !c.is_ascii_digit() || num == -2 {
                -2
            } else if num == -1 {
                (c - b'0') as i64
            } else {
                (RE_DUP_MAX + 1).min(num * 10 + (c - b'0') as i64)
            };
        }
        num
    }

    fn dup_op(&mut self, elem: Option<Node>, tok: &mut Token) -> Result<Option<Node>, &'static str> {
        let (start, end);
        if tok.t == T::OpenDupNum {
            let mut st = *tok;
            let mut s = self.number(&mut st);
            if s == -1 {
                if st.t == T::Character && st.c == b',' {
                    s = 0;
                } else {
                    return Err(BADBR);
                }
            }
            let mut e = 0;
            *tok = st;
            if s != -2 {
                e = if tok.t == T::CloseDupNum {
                    s
                } else if tok.t == T::Character && tok.c == b',' {
                    self.number(tok)
                } else {
                    -2
                };
            }
            if s == -2 || e == -2 {
                return Err(if tok.t == T::End { EBRACE } else { BADBR });
            }
            if (e != -1 && s > e) || tok.t != T::CloseDupNum {
                return Err(BADBR);
            }
            if RE_DUP_MAX < (if e == -1 { s } else { e }) {
                return Err(ESIZE);
            }
            start = s;
            end = e;
        } else {
            start = if tok.t == T::DupPlus { 1 } else { 0 };
            end = if tok.t == T::DupQuestion { 1 } else { -1 };
        }
        *tok = self.fetch(false);
        let Some(elem) = elem else { return Ok(None) };
        if start == 0 && end == 0 {
            return Ok(None);
        }
        Ok(Some(Node::Repeat(Box::new(elem), start as u32, (end >= 0).then_some(end as u32))))
    }

    /// `peek_token_bracket`: (kind, byte, length); kinds: b'c' a byte,
    /// b'.', b'=', b':' an opening `[.`, `[=`, `[:`, b'-', b']', b'^', 0 the end.
    fn peek_bracket(&self) -> (u8, u8, usize) {
        let i = self.i;
        if i >= self.len() {
            return (0, 0, 0);
        }
        let c = self.tr[i];
        if c == b'[' {
            let c2 = if i + 1 < self.len() { self.tr[i + 1] } else { 0 };
            return match c2 {
                b'.' | b'=' | b':' => (c2, c2, 2),
                _ => (b'c', c, 1),
            };
        }
        match c {
            b'-' => (b'-', c, 1),
            b']' => (b']', c, 1),
            b'^' => (b'^', c, 1),
            _ => (b'c', c, 1),
        }
    }

    /// `parse_bracket_symbol`, after `[.`, `[=` or `[:`.
    fn bracket_symbol(&mut self, delim: u8) -> Result<Elem, &'static str> {
        if self.i >= self.len() {
            return Err(EBRACK);
        }
        let mut name = Vec::new();
        loop {
            if name.len() >= 32 {
                return Err(EBRACK);
            }
            // class names are read as written, the others as translated
            let ch = if delim == b':' { self.raw[self.i] } else { self.tr[self.i] };
            self.i += 1;
            if self.i >= self.len() {
                return Err(EBRACK);
            }
            if ch == delim && self.tr[self.i] == b']' {
                break;
            }
            name.push(ch);
        }
        self.i += 1;
        Ok(match delim {
            b'.' => Elem::Coll(name),
            b'=' => Elem::Equiv(name),
            _ => Elem::Class(name),
        })
    }

    /// `parse_bracket_element` for the token (kind, byte, len) at `self.i`.
    fn bracket_element(&mut self, tok: (u8, u8, usize), accept_hyphen: bool) -> Result<Elem, &'static str> {
        self.i += tok.2;
        if matches!(tok.0, b'.' | b'=' | b':') {
            return self.bracket_symbol(tok.0);
        }
        if tok.0 == b'-' && !accept_hyphen && self.peek_bracket().0 != b']' {
            return Err(ERANGE);
        }
        Ok(Elem::Char(tok.1))
    }

    fn bracket(&mut self) -> Result<Node, &'static str> {
        let mut set = [false; 256];
        let mut tok = self.peek_bracket();
        if tok.0 == 0 {
            return Err(EBRACK);
        }
        let mut non_match = false;
        if tok.0 == b'^' {
            non_match = true;
            self.i += tok.2;
            tok = self.peek_bracket();
            if tok.0 == 0 {
                return Err(EBRACK);
            }
        }
        if tok.0 == b']' {
            tok.0 = b'c';
        }
        let mut first = true;
        loop {
            let start = self.bracket_element(tok, first)?;
            first = false;
            tok = self.peek_bracket();
            let mut range_end = None;
            if !matches!(start, Elem::Class(_) | Elem::Equiv(_)) {
                if tok.0 == 0 {
                    return Err(EBRACK);
                }
                if tok.0 == b'-' {
                    self.i += tok.2;
                    let tok2 = self.peek_bracket();
                    if tok2.0 == 0 {
                        return Err(EBRACK);
                    }
                    if tok2.0 == b']' {
                        // a last '-' is a byte
                        self.i -= tok.2;
                        tok.0 = b'c';
                    } else {
                        let end = self.bracket_element(tok2, true)?;
                        tok = self.peek_bracket();
                        range_end = Some(end);
                    }
                }
            }
            match range_end {
                Some(end) => {
                    let seq = |e: &Elem| -> Result<u32, &'static str> {
                        match e {
                            Elem::Char(c) => Ok(*c as u32),
                            Elem::Coll(n) if n.len() == 1 => Ok(n[0] as u32),
                            Elem::Coll(_) => Err(ECOLLATE),
                            _ => Err(ERANGE),
                        }
                    };
                    if matches!(start, Elem::Equiv(_) | Elem::Class(_)) || matches!(end, Elem::Equiv(_) | Elem::Class(_)) {
                        return Err(ERANGE);
                    }
                    let (a, b) = (seq(&start)?, seq(&end)?);
                    if a > b {
                        return Err(ERANGE);
                    }
                    for c in a..=b {
                        set[c as usize] = true;
                    }
                }
                None => match start {
                    Elem::Char(c) => set[c as usize] = true,
                    Elem::Equiv(n) | Elem::Coll(n) => {
                        if n.len() != 1 {
                            return Err(ECOLLATE);
                        }
                        set[n[0] as usize] = true;
                    }
                    Elem::Class(n) => {
                        let s = class(&n, self.icase).ok_or(ECTYPE)?;
                        for (x, y) in set.iter_mut().zip(s.iter()) {
                            *x |= *y;
                        }
                    }
                },
            }
            if tok.0 == 0 {
                return Err(EBRACK);
            }
            if tok.0 == b']' {
                self.i += tok.2;
                break;
            }
        }
        if non_match {
            set.iter_mut().for_each(|x| *x = !*x);
        }
        // a NUL never matches (subjects are C strings)
        set[0] = false;
        Ok(Node::Set(Box::new(set)))
    }
}

const MAX_PROG: usize = 1 << 21;

struct Emit {
    prog: Vec<Inst>,
    sets: Vec<[bool; 256]>,
    nreg: usize,
}

impl Emit {
    fn push(&mut self, i: Inst) -> Result<usize, &'static str> {
        if self.prog.len() >= MAX_PROG {
            return Err(ESIZE);
        }
        self.prog.push(i);
        Ok(self.prog.len() - 1)
    }

    fn node(&mut self, n: &Node) -> Result<(), &'static str> {
        match n {
            Node::Char(c) => {
                self.push(Inst::Char(*c))?;
            }
            Node::Any => {
                self.push(Inst::Any)?;
            }
            Node::Set(s) => {
                self.sets.push(**s);
                let k = self.sets.len() - 1;
                self.push(Inst::Set(k))?;
            }
            Node::Assert(c) => {
                self.push(Inst::Assert(*c))?;
            }
            Node::Group(k, inner) => {
                self.push(Inst::Save(2 * k))?;
                if let Some(i) = inner {
                    self.node(i)?;
                }
                self.push(Inst::Save(2 * k + 1))?;
            }
            Node::Backref(k) => {
                self.push(Inst::Backref(*k))?;
            }
            Node::Concat(v) => {
                for x in v {
                    self.node(x)?;
                }
            }
            Node::Alt(a, b) => {
                let split = self.push(Inst::Split(0, 0))?;
                if let Some(a) = a {
                    self.node(a)?;
                }
                let jmp = self.push(Inst::Jmp(0))?;
                let l2 = self.prog.len();
                if let Some(b) = b {
                    self.node(b)?;
                }
                let end = self.prog.len();
                self.prog[split] = Inst::Split(split + 1, l2);
                self.prog[jmp] = Inst::Jmp(end);
            }
            Node::Repeat(x, min, max) => {
                for _ in 0..*min {
                    self.node(x)?;
                }
                match max {
                    None => {
                        let r = self.nreg;
                        self.nreg += 1;
                        let split = self.push(Inst::Split(0, 0))?;
                        self.push(Inst::RepStart(r))?;
                        self.node(x)?;
                        self.push(Inst::RepCheck(r))?;
                        self.push(Inst::Jmp(split))?;
                        let end = self.prog.len();
                        self.prog[split] = Inst::Split(split + 1, end);
                    }
                    Some(max) => {
                        let mut splits = Vec::new();
                        for _ in *min..*max {
                            splits.push(self.push(Inst::Split(0, 0))?);
                            self.node(x)?;
                        }
                        let end = self.prog.len();
                        for s in splits {
                            self.prog[s] = Inst::Split(s + 1, end);
                        }
                    }
                }
            }
        }
        Ok(())
    }
}

impl Regex {
    /// `regcomp(pattern, REG_NOSUB | (icase ? REG_ICASE : 0))`; the error
    /// is glibc's message.
    pub(crate) fn new(pattern: &[u8], icase: bool) -> Result<Regex, String> {
        // the C string ends at a NUL
        let pattern = &pattern[..memchr::memchr(0, pattern).unwrap_or(pattern.len())];
        let tr = if icase { pattern.to_ascii_uppercase() } else { pattern.to_vec() };
        let mut p = Parser { raw: pattern, tr, i: 0, nsub: 0, completed: 0, icase };
        let mut tok = p.fetch(true);
        let tree = p.reg_exp(&mut tok, 0).map_err(str::to_string)?;
        let mut e = Emit { prog: Vec::new(), sets: Vec::new(), nreg: 0 };
        if let Some(t) = &tree {
            e.node(t).map_err(str::to_string)?;
        }
        e.push(Inst::Match).map_err(str::to_string)?;
        let backrefs = e.prog.iter().any(|i| matches!(i, Inst::Backref(_)));
        Ok(Regex { prog: e.prog, sets: e.sets, nsub: p.nsub, nreg: e.nreg, backrefs, icase })
    }

    /// `regexec(subject) == 0`, for a subject up to its first NUL.
    pub(crate) fn is_match(&self, subject: &[u8]) -> bool {
        let s = &subject[..memchr::memchr(0, subject).unwrap_or(subject.len())];
        if self.icase {
            let up = s.to_ascii_uppercase();
            self.search(&up)
        } else {
            self.search(s)
        }
    }

    fn search(&self, s: &[u8]) -> bool {
        let n = s.len();
        let mut visited = if self.backrefs { Vec::new() } else { vec![0u64; (self.prog.len() * (n + 1)).div_ceil(64)] };
        let mut slots = vec![usize::MAX; 2 * self.nsub];
        let mut regs = vec![usize::MAX; self.nreg];
        let mut stack: Vec<Job> = Vec::new();
        for start in 0..=n {
            stack.clear();
            stack.push(Job::Run(0, start));
            if self.run(s, &mut stack, &mut visited, &mut slots, &mut regs) {
                return true;
            }
        }
        false
    }

    fn ctx_ok(c: Ctx, s: &[u8], pos: usize) -> bool {
        let prev = pos > 0 && is_word(s[pos - 1]);
        let next = pos < s.len() && is_word(s[pos]);
        match c {
            Ctx::LineFirst | Ctx::BufFirst => pos == 0,
            Ctx::LineLast | Ctx::BufLast => pos == s.len(),
            Ctx::WordFirst => !prev && next,
            Ctx::WordLast => prev && !next,
            Ctx::InsideWord => prev && next,
            Ctx::InsideNotWord => !prev && !next,
        }
    }

    fn run(&self, s: &[u8], stack: &mut Vec<Job>, visited: &mut [u64], slots: &mut [usize], regs: &mut [usize]) -> bool {
        let n = s.len();
        while let Some(job) = stack.pop() {
            let (mut pc, mut pos) = match job {
                Job::Run(pc, pos) => (pc, pos),
                Job::Slot(k, v) => {
                    slots[k] = v;
                    continue;
                }
                Job::Reg(k, v) => {
                    regs[k] = v;
                    continue;
                }
            };
            loop {
                if !self.backrefs {
                    let bit = pc * (n + 1) + pos;
                    if visited[bit / 64] & (1 << (bit % 64)) != 0 {
                        break;
                    }
                    visited[bit / 64] |= 1 << (bit % 64);
                }
                match self.prog[pc] {
                    Inst::Char(c) => {
                        if pos < n && s[pos] == c {
                            pc += 1;
                            pos += 1;
                        } else {
                            break;
                        }
                    }
                    Inst::Any => {
                        if pos < n {
                            pc += 1;
                            pos += 1;
                        } else {
                            break;
                        }
                    }
                    Inst::Set(k) => {
                        if pos < n && self.sets[k][s[pos] as usize] {
                            pc += 1;
                            pos += 1;
                        } else {
                            break;
                        }
                    }
                    Inst::Split(a, b) => {
                        stack.push(Job::Run(b, pos));
                        pc = a;
                    }
                    Inst::Jmp(a) => pc = a,
                    Inst::Assert(c) => {
                        if Self::ctx_ok(c, s, pos) {
                            pc += 1;
                        } else {
                            break;
                        }
                    }
                    Inst::Save(k) => {
                        if self.backrefs {
                            stack.push(Job::Slot(k, slots[k]));
                            slots[k] = pos;
                        }
                        pc += 1;
                    }
                    Inst::Backref(g) => {
                        let (b, e) = (slots[2 * g], slots[2 * g + 1]);
                        if b == usize::MAX || e == usize::MAX || e < b {
                            break;
                        }
                        let len = e - b;
                        if pos + len <= n && s[pos..pos + len] == s[b..e] {
                            pos += len;
                            pc += 1;
                        } else {
                            break;
                        }
                    }
                    Inst::RepStart(r) => {
                        if self.backrefs {
                            stack.push(Job::Reg(r, regs[r]));
                            regs[r] = pos;
                        }
                        pc += 1;
                    }
                    Inst::RepCheck(r) => {
                        // an iteration that matched nothing ends the loop
                        if self.backrefs && regs[r] == pos {
                            break;
                        }
                        pc += 1;
                    }
                    Inst::Match => return true,
                }
            }
        }
        false
    }
}

enum Job {
    Run(usize, usize),
    Slot(usize, usize),
    Reg(usize, usize),
}

#[cfg(test)]
mod tests {
    use super::*;

    fn m(p: &str, s: &str) -> bool {
        Regex::new(p.as_bytes(), false).unwrap().is_match(s.as_bytes())
    }

    fn mi(p: &str, s: &str) -> bool {
        Regex::new(p.as_bytes(), true).unwrap().is_match(s.as_bytes())
    }

    fn err(p: &str) -> String {
        Regex::new(p.as_bytes(), false).unwrap_err()
    }

    #[test]
    fn basic_syntax_as_glibc() {
        assert!(m("abc", "xxabcxx"));
        assert!(!m("abd", "xxabcxx"));
        assert!(m("^ab", "abc"));
        assert!(!m("^bc", "abc"));
        assert!(m("bc$", "abc"));
        assert!(m("a^b", "a^b"));
        assert!(m("a$b", "a$b"));
        assert!(m("*a", "*a"));
        assert!(!m("*a", "a"));
        assert!(m("a+", "a+"));
        assert!(!m("a+", "aa"));
        assert!(m("ba\\+c", "baac"));
        assert!(m("ba\\?c", "bc"));
        assert!(m("^a\\{2,3\\}$", "aaa"));
        assert!(!m("^a\\{2,3\\}$", "aaaa"));
        assert!(m("^a\\{,2\\}$", ""));
        assert!(m("\\(ab\\)\\1", "abab"));
        assert!(!m("^\\(ab\\)\\1$", "abac"));
        assert!(m("a\\|x", "x"));
        assert!(m("\\(^a\\)", "ab"));
        assert!(m("[]a]", "]"));
        assert!(m("[^]a]", "b"));
        assert!(!m("[^]a]", "]"));
        assert!(m("[a-]", "-"));
        assert!(m("[[:digit:]]", "x1"));
        assert!(m("[\\]", "\\"));
        assert!(m("\\bfoo\\b", "a foo b"));
        assert!(!m("\\bfoo\\b", "afoob"));
        assert!(m("\\<f", "x f"));
        assert!(m("\\w\\W", "a-"));
        assert!(m("", "anything"));
        assert!(m(".", "\n"));
        assert!(m("\\(a*\\)*b", "b"));
        assert!(m("^\\(a*\\)*$", "aaa"));
    }

    #[test]
    fn icase_as_glibc() {
        assert!(mi("abc", "xABCx"));
        assert!(mi("[a-c]", "B"));
        assert!(mi("[[:lower:]]", "Q"));
        // the byte after a backslash keeps its case
        assert!(!mi("\\a", "a"));
    }

    #[test]
    fn errors_as_glibc() {
        assert_eq!(err("a**"), BADRPT);
        assert_eq!(err("\\{1\\}"), BADRPT);
        assert_eq!(err("a\\{1\\}\\{2\\}"), BADRPT);
        assert_eq!(err("[a"), EBRACK);
        assert_eq!(err("\\(a"), EPAREN);
        assert_eq!(err("a\\)"), ERPAREN);
        assert_eq!(err("a\\{2,1\\}"), BADBR);
        assert_eq!(err("a\\{1"), EBRACE);
        assert_eq!(err("[z-a]"), ERANGE);
        assert_eq!(err("[[:foo:]]"), ECTYPE);
        assert_eq!(err("[[.ab.]]"), ECOLLATE);
        assert_eq!(err("a\\"), EESCAPE);
        assert_eq!(err("\\1"), ESUBREG);
        assert_eq!(err("a\\{40000\\}"), ESIZE);
        assert_eq!(err("[a-z-0]"), ERANGE);
    }
}
