//! Reading an expression into tokens in reverse Polish order, as
//! filter.c's `filter_init` does: `filters_next_token`, the shunting-yard
//! loop of `filter_init_`, `filters_init1` (what each name or value is),
//! `parse_idxs` and `parse_tag_idx` (subscripts), and the pass over the
//! tokens that ties `TYPE`, `GT`, `FILTER`, `".."` and regular
//! expressions to their neighbours.
//!
//! The C code reads neighbouring tokens past either end of the list in a
//! few malformed expressions; here such a neighbour is an empty token.

// loops index as filter.c's do, to be read side by side with it
#![allow(clippy::needless_range_loop)]

use super::bre::Regex;
use super::cnum::{is_space, long_to_int, strtod, strtol};
use crate::bcf::{BcfHeader, TagNumber, TagType};
use anyhow::{Result, bail};
use std::collections::{HashMap, HashSet};

// filter.c's token types (TOK_*)
pub(crate) const TOK_VAL: u8 = 0;
pub(crate) const TOK_LFT: u8 = 1;
pub(crate) const TOK_RGT: u8 = 2;
pub(crate) const TOK_LE: u8 = 3;
pub(crate) const TOK_LT: u8 = 4;
pub(crate) const TOK_EQ: u8 = 5;
pub(crate) const TOK_BT: u8 = 6;
pub(crate) const TOK_BE: u8 = 7;
pub(crate) const TOK_NE: u8 = 8;
pub(crate) const TOK_OR: u8 = 9;
pub(crate) const TOK_AND: u8 = 10;
pub(crate) const TOK_ADD: u8 = 11;
pub(crate) const TOK_SUB: u8 = 12;
pub(crate) const TOK_MULT: u8 = 13;
pub(crate) const TOK_DIV: u8 = 14;
pub(crate) const TOK_MAX: u8 = 15;
pub(crate) const TOK_MIN: u8 = 16;
pub(crate) const TOK_AVG: u8 = 17;
pub(crate) const TOK_AND_VEC: u8 = 18;
pub(crate) const TOK_OR_VEC: u8 = 19;
pub(crate) const TOK_LIKE: u8 = 20;
pub(crate) const TOK_NLIKE: u8 = 21;
pub(crate) const TOK_SUM: u8 = 22;
pub(crate) const TOK_ABS: u8 = 23;
pub(crate) const TOK_LEN: u8 = 24;
pub(crate) const TOK_FUNC: u8 = 25;
pub(crate) const TOK_CNT: u8 = 26;
pub(crate) const TOK_PERLSUB: u8 = 27;
pub(crate) const TOK_BINOM: u8 = 28;
pub(crate) const TOK_PHRED: u8 = 29;
pub(crate) const TOK_MEDIAN: u8 = 30;
pub(crate) const TOK_STDEV: u8 = 31;
pub(crate) const TOK_SMAX: u8 = 32;
pub(crate) const TOK_SMIN: u8 = 33;
pub(crate) const TOK_SAVG: u8 = 34;
pub(crate) const TOK_SMEDIAN: u8 = 35;
pub(crate) const TOK_SSTDEV: u8 = 36;
pub(crate) const TOK_SSUM: u8 = 37;
pub(crate) const TOK_IN: u8 = 38;
pub(crate) const TOK_NOT_IN: u8 = 39;
pub(crate) const TOK_MODULO: u8 = 40;
pub(crate) const TOK_EXT: u8 = 41;
pub(crate) const TOK_FISHER: u8 = 42;
pub(crate) const TOK_SCOUNT: u8 = 43;

const OP_PREC: [u8; 44] = [
    0, 1, 1, 5, 5, 5, 5, 5, 5, 2, 3, 6, 6, 7, 7, 8, 8, 8, 3, 2, 5, 5, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 7, 0, 8, 8,
];

/// htslib's `BCF_VL_R`.
pub(crate) const VL_R: u8 = 4;

/// What a value token reads from the record (filter.c's setters).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Setter {
    Qual,
    Type,
    /// `filters_set_info`: an INFO tag with Number=1
    Info1,
    InfoInt,
    InfoFloat,
    InfoString,
    InfoFlag,
    FmtInt,
    FmtFloat,
    FmtString,
    /// `GT` against rr, ra, aa, aA, r, a
    Gt2,
    /// `GT` against hom, het, hap
    Gt3,
    /// `GT` against mis, ref, alt
    Gt4,
    GtString,
    Ilen,
    Ref,
    Alt,
    NMissing,
    NAlt,
    Chrom,
    Pos,
    Ac,
    An,
    Mac,
    Af,
    Maf,
}

/// A function or logical operator (filter.c's `func`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Func {
    Max,
    Min,
    Avg,
    Median,
    Stdev,
    Sum,
    Abs,
    Count,
    Strlen,
    Phred,
    Binom,
    Fisher,
    SCount,
    SMax,
    SMin,
    SAvg,
    SMedian,
    SStdev,
    SSum,
    /// `N_PASS` (true) or `F_PASS` (false)
    NPass(bool),
    Or,
    And,
}

impl Func {
    pub(crate) fn name(self) -> &'static str {
        match self {
            Func::Max => "MAX",
            Func::Min => "MIN",
            Func::Avg => "AVG",
            Func::Median => "MEDIAN",
            Func::Stdev => "STDEV",
            Func::Sum => "SUM",
            Func::Abs => "ABS",
            Func::Count => "COUNT",
            Func::Strlen => "STRLEN",
            Func::Phred => "PHRED",
            Func::Binom => "BINOM",
            Func::Fisher => "FISHER",
            Func::SCount => "SMPL_COUNT",
            Func::SMax => "SMPL_MAX",
            Func::SMin => "SMPL_MIN",
            Func::SAvg => "SMPL_AVG",
            Func::SMedian => "SMPL_MEDIAN",
            Func::SStdev => "SMPL_STDEV",
            Func::SSum => "SMPL_SUM",
            Func::NPass(true) => "N_PASS",
            Func::NPass(false) => "F_PASS",
            Func::Or => "|",
            Func::And => "&",
        }
    }
}

/// A comparison a value token brings with it (filter.c's `comparator`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Cmp {
    BitAnd,
    Filter,
    StringHash,
    Id,
}

/// htslib's header line types (`BCF_HL_*`), -1 for none.
pub(crate) const HL_NONE: i8 = -1;
pub(crate) const HL_FLT: i8 = 0;
pub(crate) const HL_INFO: i8 = 1;
pub(crate) const HL_FMT: i8 = 2;

/// htslib's value types (`BCF_HT_*`), -1 for none.
pub(crate) const HT_FLAG: i8 = 0;
pub(crate) const HT_INT: i8 = 1;
pub(crate) const HT_REAL: i8 = 2;
pub(crate) const HT_STR: i8 = 3;

/// One token, as filter_init leaves it (its fields that stay the same for
/// every record), and its shape: how many samples it has and which of
/// them it uses (`nsamples`, `usmpl`), worked out once for the whole
/// expression.
#[derive(Clone, Debug)]
pub(crate) struct Tok {
    pub t: u8,
    pub nargs: usize,
    pub key: Option<Vec<u8>>,
    pub tag: Option<Vec<u8>>,
    pub threshold: f64,
    pub is_constant: bool,
    pub hdr_id: i32,
    pub hl: i8,
    pub ht: i8,
    pub vl_len: u8,
    pub idx: i32,
    pub idxs: Vec<i32>,
    pub nuidxs: usize,
    pub usmpl: Option<Vec<u8>>,
    pub nsamples: usize,
    pub setter: Option<Setter>,
    pub func: Option<Func>,
    pub comparator: Option<Cmp>,
    pub hash: Option<HashSet<Vec<u8>>>,
    pub regex: Option<Regex>,
    pub is_str: bool,
    /// values and their count before the first record: a string
    /// constant's `values[0]` is its length, `"."` compared with a number
    /// is missing, and a FILTER value holds the FILTER numbers
    pub init_values: Vec<f64>,
    pub init_nvalues: usize,
}

impl Default for Tok {
    fn default() -> Tok {
        Tok {
            t: TOK_VAL,
            nargs: 0,
            key: None,
            tag: None,
            threshold: 0.0,
            is_constant: false,
            hdr_id: 0,
            hl: 0,
            ht: 0,
            vl_len: 0,
            idx: 0,
            idxs: Vec::new(),
            nuidxs: 0,
            usmpl: None,
            nsamples: 0,
            setter: None,
            func: None,
            comparator: None,
            hash: None,
            regex: None,
            is_str: false,
            init_values: vec![0.0],
            init_nvalues: 0,
        }
    }
}

impl Tok {
    /// A token as `filters_init1` starts one.
    fn val() -> Tok {
        Tok { hdr_id: -1, hl: HL_NONE, ht: -1, ..Tok::default() }
    }

    fn op(t: u8) -> Tok {
        Tok { t, ..Tok::default() }
    }

    /// Whether the token holds a string when evaluated (CHROM's setter
    /// marks it so).
    pub(crate) fn is_str_eval(&self) -> bool {
        self.is_str || self.setter == Some(Setter::Chrom)
    }
}

/// The empty token the C code finds past either end of the list.
fn none() -> &'static Tok {
    static NONE: std::sync::OnceLock<Tok> = std::sync::OnceLock::new();
    NONE.get_or_init(Tok::default)
}

/// `strncasecmp(s, kw, len(s)) == 0`: `s` (not NUL-terminated) is a
/// prefix of `kw`, ignoring case.
fn kw_ci(s: &[u8], kw: &[u8]) -> bool {
    s.len() <= kw.len() && s.eq_ignore_ascii_case(&kw[..s.len()])
}

/// `strncmp(s, kw, len(s)) == 0`.
fn kw_cs(s: &[u8], kw: &[u8]) -> bool {
    s.len() <= kw.len() && s == &kw[..s.len()]
}

/// `strncasecmp(at, p, len(p)) == 0` on a C string.
fn starts_ci(at: &[u8], p: &[u8]) -> bool {
    at.len() >= p.len() && at[..p.len()].eq_ignore_ascii_case(p)
}

/// The header facts filter.c asks htslib for (`bcf_hdr_id2*`), with what
/// htslib's packed words give for a type the name is not declared as.
pub(crate) struct Hdr<'a> {
    pub h: &'a BcfHeader,
}

impl Hdr<'_> {
    pub(crate) fn id(&self, name: &[u8]) -> i32 {
        self.h.tag_id(name).map_or(-1, |i| i as i32)
    }

    fn def(&self, hl: i8, id: i32) -> Option<crate::bcf::TagDef> {
        if id < 0 {
            return None;
        }
        match hl {
            HL_INFO => self.h.info(id as usize),
            HL_FMT => self.h.format(id as usize),
            _ => None,
        }
    }

    pub(crate) fn exists(&self, hl: i8, id: i32) -> bool {
        if id < 0 {
            return false;
        }
        match hl {
            HL_FLT => self.h.is_filter(id as usize),
            _ => self.def(hl, id).is_some(),
        }
    }

    pub(crate) fn ty(&self, hl: i8, id: i32) -> i8 {
        match self.def(hl, id).map(|d| d.ty) {
            Some(TagType::Integer) => HT_INT,
            Some(TagType::Float) => HT_REAL,
            Some(TagType::String) => HT_STR,
            _ => HT_FLAG,
        }
    }

    fn number(&self, hl: i8, id: i32) -> u32 {
        match self.def(hl, id).map(|d| d.number) {
            Some(TagNumber::Fixed(n)) => n,
            Some(_) => 0xfffff,
            None => 0,
        }
    }

    pub(crate) fn length(&self, hl: i8, id: i32) -> u8 {
        match self.def(hl, id).map(|d| d.number) {
            Some(TagNumber::Var) => 1,
            Some(TagNumber::A) => 2,
            Some(TagNumber::G) => 3,
            Some(TagNumber::R) => 4,
            Some(TagNumber::P) => 5,
            Some(TagNumber::LA) => 6,
            Some(TagNumber::LG) => 7,
            Some(TagNumber::LR) => 8,
            Some(TagNumber::M) => 9,
            _ => 0,
        }
    }

    fn nsamples(&self) -> usize {
        self.h.samples().len()
    }
}

/// What `filter_init` makes of an expression.
pub(crate) struct Parsed {
    pub toks: Vec<Tok>,
    /// whether it reads FORMAT fields (`max_unpack & BCF_UN_FMT`)
    pub fmt: bool,
    /// filter.c's `max_unpack`: BCF_UN_STR (1), with BCF_UN_FLT (2),
    /// BCF_UN_INFO (4) and BCF_UN_FMT (8) for what it reads
    pub unpack: u8,
    /// the warning about commas in strings, if it applies
    pub comma_warning: bool,
    /// whether it reads AC, AN, AF, MAC or MAF that filter.c counts
    /// (`filters_cache_AC_stats`), not an INFO tag of that name
    pub counts: bool,
    /// whether filter.c works out some token's samples only at a record
    /// where both operands have values, so that the shapes depend on the
    /// records before (see [`reshape`](super::eval::reshape))
    pub order: bool,
}

/// `filters_next_token`: the type of the token at `*p` (moving `*p` past
/// an operator, or to the token's start), and the length of a value
/// token in `len`. Negative for functions with their own argument lists,
/// -1 for a missing closing quote.
fn next_token(s: &[u8], p: &mut usize, len: &mut usize) -> i32 {
    let at = |i: usize| s.get(i).copied().unwrap_or(0);
    let mut tmp = *p;
    while at(tmp) != 0 && is_space(at(tmp)) {
        tmp += 1;
    }
    *p = tmp;
    *len = 0;
    if at(*p).is_ascii_digit() || at(*p) == b'.' {
        let (_, n, _) = strtod(&s[*p..]);
        let e = *p + n;
        if n > 0 && (at(e) == 0 || !at(e).is_ascii_alphanumeric()) {
            *len = n;
            return TOK_VAL as i32;
        }
        tmp = *p;
    }
    let rest = &s[tmp..];
    const FUNCS: [(&[u8], usize, u8); 34] = [
        (b"SMPL_COUNT(", 10, TOK_SCOUNT),
        (b"SMPL_MAX(", 8, TOK_SMAX),
        (b"SMPL_MIN(", 8, TOK_SMIN),
        (b"SMPL_MEAN(", 9, TOK_SAVG),
        (b"SMPL_MEDIAN(", 11, TOK_SMEDIAN),
        (b"SMPL_AVG(", 8, TOK_SAVG),
        (b"SMPL_STDEV(", 10, TOK_SSTDEV),
        (b"SMPL_SUM(", 8, TOK_SSUM),
        (b"sCOUNT(", 6, TOK_SCOUNT),
        (b"sMAX(", 4, TOK_SMAX),
        (b"sMIN(", 4, TOK_SMIN),
        (b"sMEAN(", 5, TOK_SAVG),
        (b"sMEDIAN(", 7, TOK_SMEDIAN),
        (b"sAVG(", 4, TOK_SAVG),
        (b"sSTDEV(", 6, TOK_SSTDEV),
        (b"sSUM(", 4, TOK_SSUM),
        (b"MAX(", 3, TOK_MAX),
        (b"MIN(", 3, TOK_MIN),
        (b"MEAN(", 4, TOK_AVG),
        (b"MEDIAN(", 6, TOK_MEDIAN),
        (b"AVG(", 3, TOK_AVG),
        (b"STDEV(", 5, TOK_STDEV),
        (b"SUM(", 3, TOK_SUM),
        (b"ABS(", 3, TOK_ABS),
        (b"COUNT(", 5, TOK_CNT),
        (b"STRLEN(", 6, TOK_LEN),
        (b"BINOM(", 5, 128 | TOK_BINOM),
        // filter.c compares 6 bytes of "FISHER(" and steps over them
        (b"FISHER", 6, 128 | TOK_FISHER),
        (b"PHRED(", 5, TOK_PHRED),
        (b"%MAX(", 4, TOK_MAX),
        (b"%MIN(", 4, TOK_MIN),
        (b"%AVG(", 4, TOK_AVG),
        (b"%SUM(", 4, TOK_SUM),
        (b"", 0, 0),
    ];
    for &(f, step, t) in FUNCS.iter().take(33) {
        if starts_ci(rest, f) {
            *p += step;
            return if t & 128 != 0 { -((t & 127) as i32) } else { t as i32 };
        }
    }
    if starts_ci(&s[tmp..], b"INFO/") {
        tmp += 5;
    }
    if starts_ci(&s[tmp..], b"FORMAT/") {
        tmp += 7;
    }
    if starts_ci(&s[tmp..], b"FMT/") {
        tmp += 4;
    }
    let rest = &s[tmp..];
    if starts_ci(rest, b"PERL.") {
        *p += 5;
        return -(TOK_PERLSUB as i32);
    }
    if starts_ci(rest, b"N_PASS(") || starts_ci(rest, b"F_PASS(") {
        *len = 6;
        *p += 6;
        return -(TOK_FUNC as i32);
    }
    if starts_ci(rest, b"%ILEN") {
        *len = 5;
        return TOK_VAL as i32;
    }
    if starts_ci(rest, b"{}") || starts_ci(rest, b"{STR}") || starts_ci(rest, b"{INT}") || starts_ci(rest, b"{FLOAT}") {
        *len = if starts_ci(rest, b"{}") {
            2
        } else if starts_ci(rest, b"{FLOAT}") {
            7
        } else {
            5
        };
        return TOK_EXT as i32;
    }
    if at(tmp) == b'@' {
        while at(tmp) != 0 && !is_space(at(tmp)) && at(tmp) != b'=' && at(tmp) != b'!' {
            tmp += 1;
        }
        *len = tmp - *p;
        return TOK_VAL as i32;
    }
    let mut square = 0;
    while at(tmp) != 0 {
        let c = at(tmp);
        if square == 0
            && matches!(c, b'"' | b'\'' | b'<' | b'>' | b'=' | b'!' | b'&' | b'|' | b'(' | b')' | b'+' | b'*' | b'-' | b'/' | b'~' | b'%')
        {
            break;
        }
        if square == 0 && is_space(c) {
            break;
        }
        if c == b']' {
            if square != 0 {
                tmp += 1;
            }
            break;
        }
        if c == b'[' {
            square += 1;
        }
        tmp += 1;
    }
    if tmp > *p {
        *len = tmp - *p;
        return TOK_VAL as i32;
    }
    let c = at(tmp);
    if c == b'"' || c == b'\'' {
        tmp += 1;
        while at(tmp) != 0 && at(tmp) != c {
            tmp += 1;
        }
        if at(tmp) == 0 {
            return -1;
        }
        *len = tmp - *p + 1;
        return TOK_VAL as i32;
    }
    let c1 = at(tmp + 1);
    let (t, n) = match c {
        b'!' if c1 == b'=' => (TOK_NE, 2),
        b'!' if c1 == b'~' => (TOK_NLIKE, 2),
        b'<' if c1 == b'=' => (TOK_LE, 2),
        b'<' => (TOK_LT, 1),
        b'>' if c1 == b'=' => (TOK_BE, 2),
        b'>' => (TOK_BT, 1),
        b'=' if c1 == b'=' => (TOK_EQ, 2),
        b'=' => (TOK_EQ, 1),
        b'(' => (TOK_LFT, 1),
        b')' => (TOK_RGT, 1),
        b'&' if c1 == b'&' => (TOK_AND_VEC, 2),
        b'|' if c1 == b'|' => (TOK_OR_VEC, 2),
        b'&' => (TOK_AND, 1),
        b'|' => (TOK_OR, 1),
        b'+' => (TOK_ADD, 1),
        b'-' => (TOK_SUB, 1),
        b'*' => (TOK_MULT, 1),
        b'/' => (TOK_DIV, 1),
        b'~' => (TOK_LIKE, 1),
        b'%' => (TOK_MODULO, 1),
        _ => {
            *len = tmp - *p;
            return TOK_VAL as i32;
        }
    };
    *p += n;
    t as i32
}

/// `parse_tag_list`: the arguments of BINOM(...) and FISHER(...), split at
/// commas outside brackets.
fn tag_list(s: &[u8]) -> Vec<&[u8]> {
    let mut v = Vec::new();
    let (mut q, mut esc) = (0, 0usize);
    for p in 0..=s.len() {
        let c = s.get(p).copied().unwrap_or(0);
        if (c == b',' && esc == 0) || c == 0 {
            // a NUL inside ends the C string
            v.push(&s[q..p]);
            q = p + 1;
        }
        if c == 0 {
            break;
        }
        if c == b'[' || c == b'(' {
            esc += 1;
        }
        if (c == b']' || c == b')') && esc > 0 {
            esc -= 1;
        }
    }
    v
}

/// Bytes as an OS string: as they are on Unix; elsewhere (Windows) read as
/// UTF-8, an invalid sequence replaced.
fn os_string(b: &[u8]) -> std::ffi::OsString {
    #[cfg(unix)]
    {
        use std::os::unix::ffi::OsStrExt;
        std::ffi::OsStr::from_bytes(b).to_os_string()
    }
    #[cfg(not(unix))]
    {
        String::from_utf8_lossy(b).into_owned().into()
    }
}

/// `expand_path`: `~`, `~/x`, `~user/x` and `$VAR`.
pub(crate) fn expand_path(path: &[u8]) -> Vec<u8> {
    if path.first() == Some(&b'~') {
        if path.len() == 1 || path[1] == b'/' {
            let mut s = match std::env::var_os("HOME") {
                Some(h) => h.as_encoded_bytes().to_vec(),
                None => b".".to_vec(),
            };
            s.extend_from_slice(&path[1..]);
            return s;
        }
        // ~user/path: the user's home directory from the password file
        let end = path.iter().position(|&c| c == b'/').unwrap_or(path.len());
        let user = &path[1..end];
        let mut s = match home_of(user) {
            Some(h) => h,
            None => path[..end].to_vec(),
        };
        s.extend_from_slice(&path[end..]);
        return s;
    }
    if path.first() == Some(&b'$')
        && let Some(v) = std::env::var_os(os_string(&path[1..]))
    {
        return v.as_encoded_bytes().to_vec();
    }
    path.to_vec()
}

/// A user's home directory, from /etc/passwd (getpwnam reads it there
/// first on this farm's systems).
fn home_of(user: &[u8]) -> Option<Vec<u8>> {
    let text = std::fs::read("/etc/passwd").ok()?;
    for line in text.split(|&c| c == b'\n') {
        let f: Vec<&[u8]> = line.split(|&c| c == b':').collect();
        if f.len() >= 6 && f[0] == user {
            return Some(f[5].to_vec());
        }
    }
    None
}

/// `hts_readlist(fname, 1, ...)`: the lines of a file (plain or
/// compressed), empty ones left out; None if it cannot be read.
fn read_lines(fname: &[u8]) -> Option<Vec<Vec<u8>>> {
    use std::io::Read;
    let path = std::path::PathBuf::from(os_string(fname));
    let (mut src, _) = mmft::io::input::open(&path, 1).ok()?;
    let mut text = Vec::new();
    src.read_to_end(&mut text).ok()?;
    let mut v = Vec::new();
    for line in text.split(|&c| c == b'\n') {
        // bgzf_getline drops the newline (and a CR before it); a line
        // holding a NUL is cut there by strdup
        let line = line.strip_suffix(b"\r").unwrap_or(line);
        if line.is_empty() {
            continue;
        }
        let line = match memchr::memchr(0, line) {
            Some(i) => &line[..i],
            None => line,
        };
        v.push(line.to_vec());
    }
    Some(v)
}

/// `parse_idxs`: a subscript (`*`, `GT`, `2`, `0,2`, `1-3`, `2-`) as
/// (idx, idxs): idx -2 for a list in idxs (1 = keep, a final -1 = and
/// everything after), -3 for GT.
fn parse_idxs(s: &[u8], what: &[u8]) -> Result<(i32, Vec<i32>)> {
    if s.is_empty() || s == b"*" {
        return Ok((-2, vec![-1]));
    }
    if s == b"GT" {
        return Ok((-3, vec![-1]));
    }
    let bad = || anyhow::anyhow!("Could not parse the index: {}", String::from_utf8_lossy(what));
    let (v, n) = strtol(s);
    let idx = long_to_int(v);
    if idx >= 0 && n == s.len() {
        return Ok((idx, Vec::new()));
    }
    let mut idxs: Vec<i32> = Vec::new();
    let mut ibeg: i32 = -1;
    let mut beg = 0;
    while beg < s.len() {
        let (v, n) = strtol(&s[beg..]);
        let num = long_to_int(v);
        let end = beg + n;
        match s.get(end) {
            Some(b',') => beg = end + 1,
            None => beg = end,
            Some(b'-') => {
                beg = end + 1;
                ibeg = num;
                continue;
            }
            _ => return Err(bad()),
        }
        if num < 0 {
            // bcftools writes before its array here
            bail!("negative indexes are not supported: {}", String::from_utf8_lossy(what));
        }
        if num > 10_000_000 {
            bail!("the index is too large: {}", String::from_utf8_lossy(what));
        }
        let num = num as usize;
        if num >= idxs.len() {
            idxs.resize(num + 1, 0);
        }
        if ibeg >= 0 {
            for i in ibeg as usize..=num {
                idxs[i] = 1;
            }
            ibeg = -1;
        }
        idxs[num] = 1;
    }
    if ibeg >= 0 {
        if ibeg > 10_000_000 {
            bail!("the index is too large: {}", String::from_utf8_lossy(what));
        }
        let ib = ibeg as usize;
        if ib >= idxs.len() {
            idxs.resize(ib + 1, 0);
        }
        idxs[ib] = -1;
    }
    Ok((-2, idxs))
}

/// The parser's state.
struct Init<'a> {
    hdr: Hdr<'a>,
    expr: &'a [u8],
    fmt: bool,
    /// it reads INFO (`max_unpack & BCF_UN_INFO`), FILTER (`BCF_UN_FLT`)
    info: bool,
    flt: bool,
}

impl Init<'_> {
    fn text(&self) -> String {
        String::from_utf8_lossy(self.expr).into_owned()
    }

    /// `init_usmpl`: every sample.
    fn init_usmpl(&self, tok: &mut Tok) {
        if tok.nsamples != 0 {
            return;
        }
        tok.nsamples = self.hdr.nsamples();
        tok.usmpl = Some(vec![1; tok.nsamples]);
    }

    /// `parse_tag_idx`: the subscript of `tag` (the text after `[`).
    fn parse_tag_idx(&self, is_fmt: bool, tag: &[u8], sub: &[u8], tok: &mut Tok) -> Result<()> {
        let sub = sub.strip_suffix(b"]").unwrap_or(sub);
        let ori = sub;
        let nsmpl = self.hdr.nsamples();
        let (mut idx1, mut idxs1) = (0i32, Vec::new());
        let mut set_samples = false;
        let colon = sub.iter().rposition(|&c| c == b':');
        if sub.first() == Some(&b'@') {
            if !is_fmt {
                bail!(
                    "Could not parse \"{}\". (Not a FORMAT tag yet a sample list provided.)",
                    String::from_utf8_lossy(ori)
                );
            }
            let mut fname = expand_path(&sub[1..]);
            let mut list = read_lines(&fname);
            let mut colon = colon;
            if list.is_none() && colon.is_some() {
                let c = fname.iter().rposition(|&c| c == b':');
                // filter.c parses the index after the last colon of the
                // subscript, then cuts the file name at its own last colon
                let (idx2, idxs2) = parse_idxs(&sub[colon.expect("some") + 1..], ori)?;
                tok.idxs = idxs2;
                tok.idx = idx2;
                if let Some(c) = c {
                    fname.truncate(c);
                }
                list = read_lines(&fname);
                colon = c;
            }
            let Some(list) = list else {
                bail!("Could not read: {}", String::from_utf8_lossy(&fname));
            };
            tok.nsamples = nsmpl;
            let mut us = vec![0u8; nsmpl];
            let names: HashMap<&[u8], usize> =
                self.hdr.h.samples().iter().enumerate().map(|(i, s)| (s.as_slice(), i)).collect();
            for s in &list {
                match names.get(s.as_slice()) {
                    Some(&i) => us[i] = 1,
                    None => bail!("No such sample in the VCF: \"{}\"", String::from_utf8_lossy(s)),
                }
            }
            tok.usmpl = Some(us);
            if colon.is_none() {
                tok.idxs = vec![-1];
                tok.idx = -2;
            }
        } else if let Some(c) = colon {
            if !is_fmt {
                bail!(
                    "Could not parse the index \"{}\". (Not a FORMAT tag yet sample index implied.)",
                    String::from_utf8_lossy(ori)
                );
            }
            (idx1, idxs1) = parse_idxs(&sub[..c], ori)?;
            let (idx2, idxs2) = parse_idxs(&sub[c + 1..], ori)?;
            tok.idxs = idxs2;
            tok.idx = idx2;
            set_samples = true;
        } else {
            (idx1, idxs1) = parse_idxs(sub, ori)?;
            if is_fmt {
                if idxs1.len() == 1 && idxs1[0] == -1 {
                    tok.idxs = vec![-1];
                    tok.idx = idx1;
                } else if tok.hdr_id >= 0 && self.hdr.number(HL_FMT, tok.hdr_id) != 1 {
                    let t = String::from_utf8_lossy(tag);
                    bail!("The FORMAT tag {t} can have multiple subfields, run as {t}[sample:subfield]");
                } else {
                    tok.idx = 0;
                }
                set_samples = true;
            } else {
                tok.idxs = idxs1.clone();
                tok.idx = idx1;
            }
        }
        if set_samples {
            tok.nsamples = nsmpl;
            let mut us = vec![0u8; nsmpl];
            let large = || anyhow::anyhow!("The sample index is too large: {}", String::from_utf8_lossy(ori));
            if idx1 >= 0 {
                if idx1 as usize >= nsmpl {
                    return Err(large());
                }
                us[idx1 as usize] = 1;
            } else if idx1 == -2 || idx1 == -3 {
                let mut i = 0;
                while i < idxs1.len() {
                    if idxs1[i] == 0 {
                        i += 1;
                        continue;
                    }
                    if idxs1[i] == -1 {
                        break;
                    }
                    if i >= nsmpl {
                        return Err(large());
                    }
                    us[i] = 1;
                    i += 1;
                }
                if idxs1.last() == Some(&-1) {
                    for u in us.iter_mut().skip(i) {
                        *u = 1;
                    }
                }
            } else {
                bail!("Could not parse the index: {}", String::from_utf8_lossy(ori));
            }
            tok.usmpl = Some(us);
        }
        if !tok.idxs.is_empty() && *tok.idxs.last().expect("some") != -1 {
            tok.nuidxs = tok.idxs.iter().filter(|&&x| x != 0).count();
        }
        Ok(())
    }

    /// `filters_init1`: what a value token is.
    fn init1(&mut self, s: &[u8]) -> Result<Tok> {
        let mut tok = Tok::val();
        if let Some(&q) = s.first()
            && (q == b'"' || q == b'\'')
        {
            if s.len() < 2 || s[s.len() - 1] != q {
                bail!("Could not parse the string in: {}", self.text());
            }
            let key = s[1..s.len() - 1].to_vec();
            tok.init_values = vec![(s.len() - 2) as f64];
            tok.init_nvalues = key.len();
            tok.key = Some(key);
            tok.is_str = true;
            tok.ht = HT_STR;
            return Ok(tok);
        }
        if s.first() == Some(&b'@') {
            tok.tag = Some(s.to_vec());
            let fname = expand_path(&s[1..]);
            let Some(list) = read_lines(&fname) else {
                bail!("Could not read: {}", String::from_utf8_lossy(&fname));
            };
            let mut h = HashSet::new();
            for l in list {
                let e = l.iter().position(|&c| is_space(c)).unwrap_or(l.len());
                h.insert(l[..e].to_vec());
            }
            tok.hash = Some(h);
            return Ok(tok);
        }
        let mut s = s;
        let mut is_fmt: i32 = -1;
        if starts_ci(s, b"FMT/") {
            s = &s[4..];
            is_fmt = 1;
        } else if starts_ci(s, b"FORMAT/") {
            s = &s[7..];
            is_fmt = 1;
        } else if starts_ci(s, b"INFO/") {
            is_fmt = 0;
            s = &s[5..];
        } else if kw_ci(s, b"QUAL") || kw_cs(s, b"%QUAL") {
            tok.setter = Some(Setter::Qual);
            tok.tag = Some(b"QUAL".to_vec());
            tok.ht = HT_REAL;
            return Ok(tok);
        } else if kw_ci(s, b"TYPE") || kw_cs(s, b"%TYPE") {
            tok.setter = Some(Setter::Type);
            tok.tag = Some(b"TYPE".to_vec());
            tok.ht = HT_STR;
            return Ok(tok);
        } else if kw_ci(s, b"FILTER") || kw_cs(s, b"%FILTER") {
            self.flt = true;
            tok.comparator = Some(Cmp::Filter);
            tok.tag = Some(b"FILTER".to_vec());
            tok.hl = HL_FLT;
            tok.ht = HT_STR;
            return Ok(tok);
        } else if kw_ci(s, b"ID") || kw_ci(s, b"%ID") {
            tok.comparator = Some(Cmp::Id);
            tok.tag = Some(b"ID".to_vec());
            tok.ht = HT_STR;
            return Ok(tok);
        } else if kw_ci(s, b"CHROM") {
            tok.setter = Some(Setter::Chrom);
            tok.tag = Some(b"CHROM".to_vec());
            tok.ht = HT_STR;
            return Ok(tok);
        } else if kw_ci(s, b"POS") {
            tok.setter = Some(Setter::Pos);
            tok.tag = Some(b"POS".to_vec());
            tok.ht = HT_INT;
            return Ok(tok);
        } else if kw_ci(s, b"REF") {
            tok.setter = Some(Setter::Ref);
            tok.is_str = true;
            tok.tag = Some(b"REF".to_vec());
            tok.ht = HT_STR;
            return Ok(tok);
        } else if kw_ci(s, b"ALT") {
            tok.setter = Some(Setter::Alt);
            tok.is_str = true;
            tok.tag = Some(b"ALT".to_vec());
            tok.ht = HT_STR;
            tok.idxs = vec![-1];
            tok.idx = -2;
            return Ok(tok);
        } else if kw_ci(s, b"N_ALT") {
            tok.setter = Some(Setter::NAlt);
            tok.tag = Some(b"N_ALT".to_vec());
            tok.ht = HT_INT;
            return Ok(tok);
        } else if kw_ci(s, b"N_SAMPLES") {
            tok.threshold = self.hdr.nsamples() as f64;
            tok.is_constant = true;
            tok.ht = HT_INT;
            return Ok(tok);
        } else if kw_ci(s, b"N_MISSING") || kw_ci(s, b"F_MISSING") {
            let n = kw_ci(s, b"N_MISSING");
            self.fmt = true;
            tok.setter = Some(Setter::NMissing);
            tok.tag = Some(if n { b"N_MISSING".to_vec() } else { b"F_MISSING".to_vec() });
            tok.ht = if n { HT_INT } else { HT_REAL };
            // init_usmpl, and the setter sets nsamples to 0 at the first
            // record (before anything uses the token)
            tok.usmpl = Some(vec![1; self.hdr.nsamples()]);
            return Ok(tok);
        }

        // a subscript?
        let mut name = s;
        let mut sub: Option<&[u8]> = None;
        if s.last() == Some(&b']')
            && let Some(i) = s.iter().position(|&c| c == b'[')
        {
            name = &s[..i];
            sub = Some(&s[i + 1..]);
        }
        // the C string stops at a NUL
        let cname = match memchr::memchr(0, name) {
            Some(i) => &name[..i],
            None => name,
        };
        tok.hdr_id = self.hdr.id(cname);
        if is_fmt == -1 {
            if tok.hdr_id >= 0 {
                let is_info = self.hdr.exists(HL_INFO, tok.hdr_id);
                let f = self.hdr.exists(HL_FMT, tok.hdr_id);
                if is_info && f {
                    let t = String::from_utf8_lossy(cname);
                    bail!(
                        "Error: ambiguous filtering expression, both INFO/{t} and FORMAT/{t} are defined in the VCF header."
                    );
                }
                is_fmt = f as i32;
            }
            if is_fmt == -1 {
                is_fmt = 0;
            }
        }
        let is_fmt = is_fmt == 1;
        if let Some(sub) = sub {
            self.parse_tag_idx(is_fmt, cname, sub, &mut tok)?;
            if tok.idx == -3 && self.hdr.length(HL_FMT, tok.hdr_id) != VL_R {
                bail!("Error: GT subscripts can be used only with Number=R tags");
            }
        } else if is_fmt {
            self.init_usmpl(&mut tok);
        }
        tok.hl = if is_fmt { HL_FMT } else { HL_INFO };
        if tok.hdr_id >= 0 {
            tok.vl_len = self.hdr.length(tok.hl, tok.hdr_id);
        }
        if is_fmt {
            self.fmt = true;
        }
        let is_array = sub.is_some();
        if tok.hdr_id >= 0 {
            if is_fmt && cname == b"GT" {
                tok.setter = Some(Setter::GtString);
                tok.is_str = true;
                tok.ht = HT_STR;
            } else if is_fmt {
                if !self.hdr.exists(HL_FMT, tok.hdr_id) {
                    bail!("No such FORMAT field: {}", String::from_utf8_lossy(cname));
                }
                if self.hdr.number(HL_FMT, tok.hdr_id) != 1 && !is_array {
                    tok.idxs = vec![-1];
                    tok.idx = -2;
                }
                match self.hdr.ty(HL_FMT, tok.hdr_id) {
                    HT_INT => {
                        tok.setter = Some(Setter::FmtInt);
                        tok.ht = HT_INT;
                    }
                    HT_REAL => {
                        tok.setter = Some(Setter::FmtFloat);
                        tok.ht = HT_REAL;
                    }
                    HT_STR => {
                        tok.setter = Some(Setter::FmtString);
                        tok.ht = HT_STR;
                        tok.is_str = true;
                    }
                    _ => bail!("FORMAT/{} is a Flag, which bcftools cannot filter on", String::from_utf8_lossy(cname)),
                }
            } else if !self.hdr.exists(HL_INFO, tok.hdr_id) {
                bail!("No such INFO field: {}", String::from_utf8_lossy(cname));
            } else if self.hdr.ty(HL_INFO, tok.hdr_id) == HT_FLAG {
                self.info = true;
                tok.setter = Some(Setter::InfoFlag);
                tok.ht = HT_INT;
            } else {
                self.info = true;
                tok.ht = self.hdr.ty(HL_INFO, tok.hdr_id);
                if tok.ht == HT_STR {
                    tok.is_str = true;
                }
                if self.hdr.number(HL_INFO, tok.hdr_id) == 1 {
                    tok.setter = Some(Setter::Info1);
                } else {
                    tok.setter = Some(match tok.ht {
                        HT_INT => Setter::InfoInt,
                        HT_REAL => Setter::InfoFloat,
                        _ => Setter::InfoString,
                    });
                    if !is_array {
                        tok.idx = -2;
                        tok.idxs = vec![-1];
                    }
                }
            }
            tok.tag = Some(cname.to_vec());
            return Ok(tok);
        }
        if cname.eq_ignore_ascii_case(b"ALT") {
            tok.setter = Some(Setter::Alt);
            tok.is_str = true;
            tok.ht = HT_STR;
            tok.tag = Some(cname.to_vec());
            return Ok(tok);
        }
        if cname.eq_ignore_ascii_case(b"AN") {
            self.fmt = true;
            tok.setter = Some(Setter::An);
            tok.tag = Some(b"AN".to_vec());
            tok.ht = HT_INT;
            return Ok(tok);
        }
        if cname.eq_ignore_ascii_case(b"AC") {
            self.fmt = true;
            tok.setter = Some(Setter::Ac);
            tok.tag = Some(b"AC".to_vec());
            tok.idx = -2;
            tok.ht = HT_INT;
            return Ok(tok);
        }
        if cname.eq_ignore_ascii_case(b"MAC") || cname.eq_ignore_ascii_case(b"AF") || cname.eq_ignore_ascii_case(b"MAF") {
            // max_ac_an_unpack: FORMAT unless the header has INFO/AC and INFO/AN
            let ac = self.hdr.id(b"AC");
            let an = self.hdr.id(b"AN");
            if !(self.hdr.exists(HL_INFO, ac) && self.hdr.exists(HL_INFO, an)) {
                self.fmt = true;
            } else {
                self.info = true;
            }
            if cname.eq_ignore_ascii_case(b"MAC") {
                tok.setter = Some(Setter::Mac);
                tok.tag = Some(b"MAC".to_vec());
                tok.ht = HT_INT;
            } else if cname.eq_ignore_ascii_case(b"AF") {
                tok.setter = Some(Setter::Af);
                tok.tag = Some(b"AF".to_vec());
                tok.idx = -2;
                tok.ht = HT_REAL;
            } else {
                tok.setter = Some(Setter::Maf);
                tok.tag = Some(b"MAF".to_vec());
                tok.ht = HT_REAL;
            }
            return Ok(tok);
        }
        if cname.eq_ignore_ascii_case(b"ILEN") || cname.eq_ignore_ascii_case(b"%ILEN") {
            tok.setter = Some(Setter::Ilen);
            tok.tag = Some(b"ILEN".to_vec());
            tok.ht = HT_INT;
            return Ok(tok);
        }
        // a number: an integer if strtol reads the whole name, else strtod
        // must read the whole token, subscript and all
        let (v, n) = strtol(cname);
        if n != cname.len() {
            let (d, n, erange) = strtod(cname);
            if erange || n != s.len() {
                bail!("Error: the tag \"{}\" is not defined in the VCF header", String::from_utf8_lossy(cname));
            }
            tok.threshold = d;
            tok.ht = HT_REAL;
        } else {
            tok.threshold = v as f64;
            tok.ht = HT_INT;
        }
        tok.is_constant = true;
        Ok(tok)
    }
}

/// `filter_init`: the expression in reverse Polish order, checked against
/// the header.
pub(crate) fn parse(hdr: &BcfHeader, expr: &[u8]) -> Result<Parsed> {
    let mut init = Init { hdr: Hdr { h: hdr }, expr, fmt: false, info: false, flt: false };
    let text = init.text();
    let s = expr;
    let at = |i: usize| s.get(i).copied().unwrap_or(0);
    {
        let mut b = 0;
        while at(b) != 0 && is_space(at(b)) {
            b += 1;
        }
        if starts_ci(&s[b..], b"perl:") {
            bail!("perl: expressions are not supported (bcftools needs to be built with --enable-perl-filters for them)");
        }
    }
    let mut out: Vec<Tok> = Vec::new();
    let mut ops: Vec<Tok> = Vec::new();
    let mut last_op: i32 = -1;
    let mut p = 0;
    while at(p) != 0 {
        let mut len = 0;
        let mut ret = next_token(s, &mut p, &mut len);
        if ret == -1 {
            bail!("Missing quotes in: {text}");
        }
        if ret == TOK_LFT as i32 {
            ops.push(Tok::op(TOK_LFT));
        } else if ret == TOK_RGT as i32 {
            while let Some(o) = ops.pop() {
                if o.t == TOK_LFT {
                    ops.push(o);
                    break;
                }
                out.push(o);
            }
            if ops.pop().is_none() {
                bail!("Could not parse: {text}");
            }
        } else if ret == TOK_EXT as i32 {
            bail!("the placeholders {{}}, {{STR}}, {{INT}} and {{FLOAT}} are not supported (they are for bcftools plugins): {text}");
        } else if ret != TOK_VAL as i32 {
            if ret == TOK_SUB as i32 && last_op != TOK_VAL as i32 && last_op != TOK_RGT as i32 {
                // unary minus: -1 * value
                out.push(Tok { hdr_id: -1, threshold: -1.0, is_constant: true, ..Tok::default() });
                ret = TOK_MULT as i32;
            } else if ret == -(TOK_FUNC as i32) {
                let name = &s[p - len..];
                let npass = if starts_ci(name, b"N_PASS") {
                    true
                } else if starts_ci(name, b"F_PASS") {
                    false
                } else {
                    bail!("The function \"{}\" is not supported", String::from_utf8_lossy(name));
                };
                init.fmt = true;
                ops.push(Tok {
                    t: TOK_FUNC,
                    hdr_id: -1,
                    threshold: -1.0,
                    func: Some(Func::NPass(npass)),
                    tag: Some(if npass { b"N_PASS".to_vec() } else { b"F_PASS".to_vec() }),
                    ..Tok::default()
                });
                continue;
            } else if ret < 0 {
                let t = (-ret) as u8;
                if t == TOK_PERLSUB {
                    bail!("PERL.subroutine() expressions are not supported (bcftools needs perl filters built in)");
                }
                p += len;
                let beg = p;
                let mut end = beg;
                while at(end) != 0 && at(end) != b')' {
                    end += 1;
                }
                if at(end) == 0 {
                    bail!("Could not parse the expression: {text}");
                }
                let args = &s[(beg + 1).min(end)..end];
                let mut nargs = 0;
                for a in tag_list(args) {
                    out.push(init.init1(a)?);
                    nargs += 1;
                }
                out.push(Tok { t, nargs, hdr_id: -1, threshold: -1.0, ..Tok::default() });
                p = end + 1;
                continue;
            } else {
                let r = ret as usize;
                while let Some(o) = ops.last() {
                    if OP_PREC[r] < OP_PREC[o.t as usize] {
                        out.push(ops.pop().expect("some"));
                    } else {
                        break;
                    }
                }
            }
            ops.push(Tok::op(ret as u8));
        } else if len == 0 {
            if at(p) != 0 && !is_space(at(p)) {
                bail!("Could not parse the expression: [{text}]");
            }
            break;
        } else {
            let l = if s[p + len - 1] == b',' { len - 1 } else { len };
            out.push(init.init1(&s[p..p + l])?);
            p += len;
        }
        last_op = ret;
    }
    while let Some(o) = ops.pop() {
        if o.t == TOK_LFT || o.t == TOK_RGT {
            bail!("Could not parse the expression: [{text}]");
        }
        out.push(o);
    }
    if out.is_empty() {
        bail!("Error: could not parse the expression \"{text}\"");
    }
    let comma_warning = post_pass(&init, &mut out)?;
    for t in out.iter_mut() {
        let f = match t.t {
            TOK_MAX => Func::Max,
            TOK_MIN => Func::Min,
            TOK_AVG => Func::Avg,
            TOK_MEDIAN => Func::Median,
            TOK_STDEV => Func::Stdev,
            TOK_SUM => Func::Sum,
            TOK_ABS => Func::Abs,
            TOK_CNT => Func::Count,
            TOK_LEN => Func::Strlen,
            TOK_PHRED => Func::Phred,
            TOK_BINOM => Func::Binom,
            TOK_FISHER => Func::Fisher,
            TOK_SCOUNT => Func::SCount,
            TOK_SMAX => Func::SMax,
            TOK_SMIN => Func::SMin,
            TOK_SAVG => Func::SAvg,
            TOK_SMEDIAN => Func::SMedian,
            TOK_SSTDEV => Func::SStdev,
            TOK_SSUM => Func::SSum,
            _ => continue,
        };
        t.func = Some(f);
        t.t = TOK_FUNC;
    }
    let order = shapes(&mut out);
    let unpack = 1 | if init.flt { 2 } else { 0 } | if init.info { 4 } else { 0 } | if init.fmt { 8 } else { 0 };
    let counts = out.iter().any(|t| {
        matches!(t.setter, Some(Setter::Ac | Setter::An | Setter::Af | Setter::Mac | Setter::Maf))
    });
    Ok(Parsed { toks: out, fmt: init.fmt, unpack, comma_warning, counts, order })
}

/// The pass after the shunting-yard loop. Returns whether the warning
/// about commas in strings applies.
fn post_pass(init: &Init, out: &mut [Tok]) -> Result<bool> {
    let text = init.text();
    let n = out.len();
    let mut comma = false;
    let get = |out: &[Tok], i: isize| -> Tok {
        if i >= 0 && (i as usize) < out.len() { out[i as usize].clone() } else { none().clone() }
    };
    let mut i = 0usize;
    while i < n {
        let ii = i as isize;
        if i + 1 < n && (out[i].t == TOK_LT || out[i].t == TOK_BT) && out[i + 1].t == TOK_EQ {
            bail!("Error parsing the expression: \"{text}\"");
        }
        if out[i].hash.is_some() {
            let j = if get(out, ii + 1).t == TOK_VAL { ii + 1 } else { ii - 1 };
            if j >= 0 && (j as usize) < n {
                let j = j as usize;
                if out[j].comparator != Some(Cmp::Id) {
                    if out[j].comparator.is_some() {
                        bail!("Error: could not parse the expression with \"@file_name\" syntax (possible todo)");
                    }
                    out[j].comparator = Some(Cmp::StringHash);
                }
            }
        }
        if out[i].t == TOK_OR || out[i].t == TOK_OR_VEC {
            out[i].func = Some(Func::Or);
        }
        if out[i].t == TOK_AND || out[i].t == TOK_AND_VEC {
            out[i].func = Some(Func::And);
        }
        if out[i].t == TOK_EQ || out[i].t == TOK_NE {
            let (mut j, mut k) = (ii - 1, ii - 2);
            if !get(out, j).is_str {
                k = ii - 1;
                j = ii - 2;
            }
            let tj = get(out, j);
            if tj.is_str && tj.key.as_deref() == Some(b".") {
                let tk = get(out, k);
                let mut set_missing = false;
                if tk.hdr_id > 0 {
                    let ty = init.hdr.ty(tk.hl, tk.hdr_id);
                    if ty == HT_INT || ty == HT_REAL {
                        set_missing = true;
                    }
                } else if tk.tag.is_none() {
                    bail!("Error: could not parse the expression");
                } else if tk.tag.as_deref() == Some(b"QUAL") {
                    set_missing = true;
                }
                if set_missing && j >= 0 {
                    let t = &mut out[j as usize];
                    t.is_str = false;
                    t.init_values = vec![super::eval::MISSING];
                }
            }
        }
        if out[i].t == TOK_LIKE || out[i].t == TOK_NLIKE {
            if i == 0 || out[i - 1].key.is_none() {
                bail!("Could not parse the expression, wrong value for regex operator: {text}");
            }
            let t = &mut out[i - 1];
            let key = t.key.as_mut().expect("checked");
            let l = key.len();
            let mut icase = false;
            if l > 2 && key[l - 1] == b'i' && key[l - 2] == b'/' && key[l - 3] != b'\\' {
                key.truncate(l - 2);
                icase = true;
                t.init_nvalues = key.len();
            }
            match Regex::new(key, icase) {
                Ok(r) => t.regex = Some(r),
                Err(e) => bail!("Could not compile the regex expression \"{}\": {text} ({e})", String::from_utf8_lossy(key)),
            }
        }
        if out[i].is_str && out[i].t == TOK_VAL && out[i].key.as_ref().is_some_and(|k| k.contains(&b',')) {
            let n1 = get(out, ii + 1);
            let n2 = get(out, ii + 2);
            if n1.t == TOK_EQ || (n1.is_str && n2.t == TOK_EQ) || n1.t == TOK_NE || (n1.is_str && n2.t == TOK_NE) {
                comma = true;
            }
        }
        if out[i].t != TOK_VAL || out[i].tag.is_none() {
            i += 1;
            continue;
        }
        if out[i].setter == Some(Setter::Type) {
            if i + 1 == n || out[i + 1].key.is_none() {
                bail!("Could not parse the expression: {text}");
            }
            let n1 = out[i + 1].t;
            let n2 = get(out, ii + 2).t;
            let (itok, ival) = if n1 == TOK_EQ || n1 == TOK_NE || n1 == TOK_LIKE || n1 == TOK_NLIKE {
                (ii + 1, ii - 1)
            } else if n2 == TOK_EQ || n2 == TOK_NE || n2 == TOK_LIKE || n2 == TOK_NLIKE {
                (ii + 2, ii + 1)
            } else {
                bail!("Could not parse the expression: {text}");
            };
            if ival < 0 || out[ival as usize].key.is_none() {
                bail!("Could not parse the expression: {text}");
            }
            let v = &mut out[ival as usize];
            let key = v.key.clone().expect("checked");
            let th = match key.to_ascii_lowercase().as_slice() {
                b"snp" | b"snps" => 2.0,
                b"indel" | b"indels" => 8.0,
                b"mnp" | b"mnps" => 4.0,
                b"other" => 16.0,
                b"bnd" => 32.0,
                b"overlap" => 64.0,
                b"ref" => 1.0,
                _ => bail!("The type \"{}\" not recognised: {text}", String::from_utf8_lossy(&key)),
            };
            v.threshold = th;
            v.is_str = false;
            v.is_constant = true;
            v.tag = Some(key);
            v.key = None;
            let it = itok as usize;
            if out[it].t == TOK_LIKE || out[it].t == TOK_NLIKE {
                out[it].comparator = Some(Cmp::BitAnd);
            }
            i = it + 1;
            continue;
        }
        if out[i].tag.as_deref() == Some(b"GT") {
            if i + 1 == n {
                bail!("Could not parse the expression: {text}");
            }
            let n1 = out[i + 1].t;
            let n2 = get(out, ii + 2).t;
            let ival = if n1 == TOK_EQ || n1 == TOK_NE || n1 == TOK_LIKE || n1 == TOK_NLIKE {
                ii - 1
            } else if n2 == TOK_EQ || n2 == TOK_NE || n2 == TOK_LIKE || n2 == TOK_NLIKE {
                ii + 1
            } else {
                bail!("Could not parse the expression: {text}");
            };
            if ival < 0 || out[ival as usize].key.is_none() {
                bail!("Comparison between samples is not supported, sorry!");
            }
            let key = out[ival as usize].key.clone().expect("checked");
            let lower = key.to_ascii_lowercase();
            let (setter, newkey): (Option<Setter>, Option<Vec<u8>>) = match lower.as_slice() {
                b"hom" | b"het" | b"hap" => (Some(Setter::Gt3), Some(lower.clone())),
                b"mis" | b"ref" | b"alt" => (Some(Setter::Gt4), Some(lower.clone())),
                b"rr" => (Some(Setter::Gt2), Some(lower.clone())),
                b"ra" | b"ar" => (Some(Setter::Gt2), Some(b"ra".to_vec())),
                _ if key == b"aA" || key == b"Aa" => (Some(Setter::Gt2), Some(b"aA".to_vec())),
                b"aa" => (Some(Setter::Gt2), Some(b"aa".to_vec())),
                b"a" => (Some(Setter::Gt2), Some(b"a".to_vec())),
                b"r" => (Some(Setter::Gt2), Some(b"r".to_vec())),
                _ => (None, None),
            };
            if let (Some(st), Some(k)) = (setter, newkey) {
                out[i].setter = Some(st);
                let v = &mut out[ival as usize];
                v.init_nvalues = k.len();
                v.key = Some(k);
            }
            i += 1;
            continue;
        }
        if out[i].hl == HL_FLT {
            if i + 1 == n {
                bail!("Could not parse the expression: {text}");
            }
            let itok = i;
            let n1 = out[i + 1].t;
            let n2 = get(out, ii + 2).t;
            let ival = if n1 == TOK_EQ || n1 == TOK_NE {
                ii - 1
            } else if n1 == TOK_LIKE {
                out[i + 1].t = TOK_IN;
                ii - 1
            } else if n1 == TOK_NLIKE {
                out[i + 1].t = TOK_NOT_IN;
                ii - 1
            } else if n2 == TOK_EQ || n2 == TOK_NE {
                i += 1;
                i as isize
            } else if n2 == TOK_LIKE {
                out[i + 2].t = TOK_IN;
                i += 1;
                i as isize
            } else if n2 == TOK_NLIKE {
                out[i + 2].t = TOK_NOT_IN;
                i += 1;
                i as isize
            } else {
                bail!("Could not parse the expression: {text}");
            };
            if ival < 0 || out[ival as usize].t != TOK_VAL || out[ival as usize].key.is_none() {
                bail!("Could not parse the expression, an unquoted string value perhaps? {text}");
            }
            let key = out[ival as usize].key.clone().expect("checked");
            let mut vals = Vec::new();
            let mut has_missing = false;
            // filter.c's loop ends at the end of the string, so an empty
            // piece after a final ';' is never looked up
            let mut parts: Vec<&[u8]> = key.split(|&c| c == b';').collect();
            if parts.last().is_some_and(|p| p.is_empty()) {
                parts.pop();
            }
            for part in parts {
                if part == b"." {
                    has_missing = true;
                } else {
                    let id = init.hdr.id(part);
                    if !init.hdr.exists(HL_FLT, id) {
                        bail!("The filter \"{}\" not present in the VCF header", String::from_utf8_lossy(part));
                    }
                    vals.push(id as f64);
                }
            }
            if has_missing && !vals.is_empty() {
                bail!(
                    "The FILTER expression cannot contain missing value AND filters: \"{}\" ({})",
                    String::from_utf8_lossy(&key),
                    vals.len()
                );
            }
            let v = &mut out[ival as usize];
            v.init_nvalues = vals.len();
            v.init_values = if vals.is_empty() { vec![0.0] } else { vals };
            v.tag = Some(key);
            v.key = None;
            let hid = out[ival as usize].hdr_id;
            out[itok].hdr_id = hid;
            i += 1;
            continue;
        }
        i += 1;
    }
    Ok(comma)
}

/// The samples each token works on, as the evaluation leaves them: a
/// comparison, arithmetic or logical operation takes the union of its
/// operands' samples (`tok_init_samples`), a comparison of two per-sample
/// values only the samples both use, and the per-sample functions those of
/// their argument. filter.c works these out at the first record that
/// reaches each token, and keeps them; but an arithmetic result's at the
/// first record where both operands have values (VECTOR_ARITHMETICS), and
/// a comparison of two per-sample values drops the samples either leaves
/// out only at such a record (CMP_VECTORS). Returns whether the expression
/// has such a token, whose shapes then depend on the records before.
fn shapes(toks: &mut [Tok]) -> bool {
    let mut order = false;
    let mut stack: Vec<usize> = Vec::new();
    for i in 0..toks.len() {
        let t = toks[i].t;
        if t == TOK_VAL {
            stack.push(i);
            continue;
        }
        if let Some(f) = toks[i].func {
            let nargs = match f {
                Func::Or | Func::And => 2,
                Func::Binom | Func::Fisher => toks[i].nargs,
                _ => 1,
            };
            if stack.len() < nargs.max(1) {
                return order;
            }
            let base = stack.len() - nargs.max(1);
            let a = stack[base];
            let (ns, us) = match f {
                Func::Or | Func::And => union(&toks[a], &toks[stack[base + 1]]),
                Func::SMax | Func::SMin | Func::SAvg | Func::SMedian | Func::SStdev | Func::SSum | Func::SCount => {
                    if toks[a].nsamples > 0 {
                        (toks[a].nsamples, toks[a].usmpl.clone())
                    } else {
                        (0, None)
                    }
                }
                Func::Binom | Func::Fisher => {
                    if toks[a].nsamples > 0 {
                        (toks[a].nsamples, toks[a].usmpl.clone())
                    } else {
                        (0, None)
                    }
                }
                Func::Abs => {
                    let ta = &toks[a];
                    (ta.nsamples, ta.usmpl.as_ref().map(|u| u[..ta.nsamples.min(u.len())].to_vec()))
                }
                Func::Phred => {
                    let ta = &toks[a];
                    (ta.nsamples, Some(ta.usmpl.as_ref().map_or(Vec::new(), |u| u[..ta.nsamples.min(u.len())].to_vec())))
                }
                _ => (0, None),
            };
            toks[i].nsamples = ns;
            toks[i].usmpl = us;
            stack.truncate(base);
            stack.push(i);
            continue;
        }
        if stack.len() < 2 {
            return order;
        }
        let b = stack.pop().expect("two");
        let a = stack.pop().expect("two");
        let (ta, tb) = (&toks[a], &toks[b]);
        let (ns, us) = if matches!(t, TOK_ADD | TOK_SUB | TOK_MULT | TOK_DIV | TOK_MODULO) {
            let (ns, us) = union(ta, tb);
            order |= ns > 0;
            (ns, us)
        } else if toks[i].comparator.is_some() {
            (0, None)
        } else if let Some(c) = tb.comparator.or(ta.comparator) {
            match c {
                Cmp::StringHash => {
                    // the operand that is not the file
                    let other = if tb.comparator.is_some() {
                        if ta.hash.is_some() { tb } else { ta }
                    } else if tb.hash.is_some() {
                        ta
                    } else {
                        tb
                    };
                    if other.nsamples > 0 { union(ta, tb) } else { (0, None) }
                }
                _ => (0, None),
            }
        } else if ta.is_str_eval() && tb.is_str_eval() {
            union(ta, tb)
        } else if ta.is_str_eval() || tb.is_str_eval() {
            (0, None)
        } else {
            // CMP_VECTORS drops the samples either per-sample operand
            // leaves out (when both have values, and from then on)
            let (ns, mut us) = union(ta, tb);
            if ta.nsamples > 0 && tb.nsamples > 0 && ta.nsamples == tb.nsamples
                && let Some(u) = us.as_mut()
            {
                order |= drop_unshared(u, ta, tb);
            }
            (ns, us)
        };
        toks[i].nsamples = ns;
        toks[i].usmpl = us;
        stack.push(i);
    }
    order
}

/// CMP_VECTORS on two per-sample values: the samples either operand
/// leaves out are left out of the result, `u`, from then on. Returns
/// whether that changed any.
pub(crate) fn drop_unshared(u: &mut [u8], a: &Tok, b: &Tok) -> bool {
    let used = |t: &Tok, s: usize| t.usmpl.as_ref().is_some_and(|x| x.get(s).is_some_and(|&v| v != 0));
    let mut changed = false;
    for s in 0..u.len() {
        if u[s] != 0 && (!used(a, s) || !used(b, s)) {
            u[s] = 0;
            changed = true;
        }
    }
    changed
}

/// `tok_init_samples` for a result made from `a` and `b`.
pub(crate) fn union(a: &Tok, b: &Tok) -> (usize, Option<Vec<u8>>) {
    if a.nsamples == 0 && b.nsamples == 0 {
        return (0, None);
    }
    let ns = if a.nsamples > 0 { a.nsamples } else { b.nsamples };
    let mut u = vec![0u8; ns];
    for t in [a, b] {
        if let Some(x) = &t.usmpl {
            for s in 0..t.nsamples.min(ns).min(x.len()) {
                u[s] |= x[s];
            }
        }
    }
    (ns, Some(u))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn toks(e: &str) -> Vec<i32> {
        let s = e.as_bytes();
        let mut p = 0;
        let mut v = Vec::new();
        while p < s.len() {
            let mut len = 0;
            let t = next_token(s, &mut p, &mut len);
            v.push(t);
            if t < 0 {
                // a function with its own arguments, or a missing quote
                break;
            }
            if t == TOK_VAL as i32 {
                if len == 0 {
                    break;
                }
                p += len;
            }
        }
        v
    }

    #[test]
    fn tokens_as_filter_c() {
        assert_eq!(toks("QUAL>10"), vec![0, TOK_BT as i32, 0]);
        assert_eq!(toks("1e3+2"), vec![0, TOK_ADD as i32, 0]);
        assert_eq!(toks("FMT/DP[0:1]>=3"), vec![0, TOK_BE as i32, 0]);
        assert_eq!(toks("a&&b||!c"), vec![0, TOK_AND_VEC as i32, 0, TOK_OR_VEC as i32, 0]);
        assert_eq!(toks("MAX(DP)")[0], TOK_MAX as i32);
        assert_eq!(toks("binom(AD)")[0], -(TOK_BINOM as i32));
        assert_eq!(toks("\"abc"), vec![-1]);
    }

    #[test]
    fn idxs_as_filter_c() {
        assert_eq!(parse_idxs(b"*", b"").unwrap(), (-2, vec![-1]));
        assert_eq!(parse_idxs(b"2", b"").unwrap(), (2, vec![]));
        assert_eq!(parse_idxs(b"0,2", b"").unwrap(), (-2, vec![1, 0, 1]));
        assert_eq!(parse_idxs(b"1-2", b"").unwrap(), (-2, vec![0, 1, 1]));
        assert_eq!(parse_idxs(b"1-", b"").unwrap(), (-2, vec![0, -1]));
        assert_eq!(parse_idxs(b"3,1-", b"").unwrap(), (-2, vec![0, -1, 0, 1]));
        assert!(parse_idxs(b"x", b"").is_err());
        assert!(parse_idxs(b"-1", b"").is_err());
    }

    #[test]
    fn tag_lists_split_outside_brackets() {
        assert_eq!(tag_list(b"AD[0,1],DP"), vec![&b"AD[0,1]"[..], b"DP"]);
        assert_eq!(tag_list(b""), vec![&b""[..]]);
    }
}
