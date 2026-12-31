//! The `bcftools query -f` format language, read as bcftools 1.25's
//! `convert_init()` reads it (convert.c: `parse_tag`, `parse_sep`,
//! `register_tag`, `parse_subscript`), into a list of tokens.

use crate::header::Header;
use anyhow::{Result, bail};

/// What a token prints.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) enum Kind {
    Chrom,
    Pos,
    Pos0,
    End,
    End0,
    Id,
    Ref,
    Alt,
    FirstAlt,
    Qual,
    Filter,
    Type,
    IsTs,
    Mask,
    Line,
    ChromPosId,
    Rsx,
    Vkx,
    /// one INFO tag (`defined`: as INFO in the header)
    Info { defined: bool },
    /// the whole INFO column (`%INFO`)
    InfoAll,
    /// the FORMAT column and every sample's fields (`%FORMAT`)
    FormatAll,
    /// one FORMAT tag in `[...]` (`defined`: as FORMAT in the header)
    Format { defined: bool },
    Gt { defined: bool },
    Tgt { defined: bool },
    IupacGt { defined: bool },
    Sample,
    /// `%PBINOM(TAG)` in `[...]`
    Pbinom,
    GtToProb3,
    PlToProb3,
    GpToProb3,
    GtToHap,
    GtToHap2,
    /// `%N_PASS(EXPR)` (the key is EXPR)
    NPass,
    /// an expression function, `%SUM(FMT/DP)`... (the key is the text up
    /// to the first `)`)
    Expr,
    /// `%TBCSQ` in `[...]`: the INFO/BCSQ consequences FORMAT/BCSQ's bits
    /// pick (`defined`: FORMAT/BCSQ in the header)
    Tbcsq { defined: bool },
    /// text between tags (None: the end of a `[...]` block)
    Sep(Option<Vec<u8>>),
}

/// One token: what it prints, the name bcftools registers it under (the
/// header line prints it), whether it is inside `[...]`, and its `{N}`.
#[derive(Clone, Debug)]
pub(crate) struct Tok {
    pub kind: Kind,
    pub key: Option<Vec<u8>>,
    pub in_block: bool,
    pub subscript: i32,
}

/// A name character (`isalnum`, `_`, `.`).
fn name_char(c: u8) -> bool {
    c.is_ascii_alphanumeric() || c == b'_' || c == b'.'
}

/// The fixed columns bcftools knows by name (`_SET_NON_FORMAT_TAGS`).
fn fixed(name: &[u8]) -> Option<Kind> {
    Some(match name {
        b"CHROM" => Kind::Chrom,
        b"POS" => Kind::Pos,
        b"POS0" => Kind::Pos0,
        b"END" => Kind::End,
        b"END0" => Kind::End0,
        b"ID" => Kind::Id,
        b"REF" => Kind::Ref,
        b"FIRST_ALT" => Kind::FirstAlt,
        b"QUAL" => Kind::Qual,
        b"TYPE" => Kind::Type,
        b"FILTER" => Kind::Filter,
        b"IS_TS" => Kind::IsTs,
        b"MASK" => Kind::Mask,
        b"LINE" => Kind::Line,
        _ => return None,
    })
}

/// The `-i`/`-e` functions bcftools prints through query
/// (`_SET_FILTER_EXPR`).
fn filter_function(p: &[u8]) -> bool {
    const F: [&str; 28] = [
        "MAX(", "MIN(", "MEAN(", "MEDIAN(", "AVG(", "SUM(", "ABS(", "COUNT(", "STDEV(", "STRLEN(", "BINOM(", "PHRED(",
        "SMPL_MAX(", "SMPL_MIN(", "SMPL_MEAN(", "SMPL_MEDIAN(", "SMPL_AVG(", "SMPL_STDEV(", "SMPL_SUM(", "SMPL_COUNT(",
        "sMAX(", "sMIN(", "sMEAN(", "sMEDIAN(", "sAVG(", "sSTDEV(", "sSUM(", "sCOUNT(",
    ];
    F.iter().any(|f| p.len() >= f.len() && p[..f.len()].eq_ignore_ascii_case(f.as_bytes()))
}

/// `parse_subscript`: `{digits}` at `*q` (moving past it), else -1 (and
/// `*q` stays). `{}` is 0, as `atoi` reads it; a number too large for an
/// `int` wraps, as C converts `strtol`'s long.
fn subscript(f: &[u8], q: &mut usize) -> i32 {
    let at = |i: usize| f.get(i).copied().unwrap_or(0);
    if at(*q) != b'{' {
        return -1;
    }
    let mut e = *q + 1;
    while at(e) != b'}' && at(e).is_ascii_digit() {
        e += 1;
    }
    if at(e) != b'}' {
        return -1;
    }
    let mut v: i64 = 0;
    for &c in &f[*q + 1..e] {
        v = v.saturating_mul(10).saturating_add((c - b'0') as i64);
    }
    *q = e + 1;
    v as i32
}

/// The parser's state: the format string, the header (to tell INFO from
/// FORMAT tags) and the tokens so far.
struct Parser<'a> {
    f: &'a [u8],
    h: &'a Header,
    toks: Vec<Tok>,
}

impl Parser<'_> {
    fn err(&self) -> anyhow::Error {
        anyhow::anyhow!("could not parse the format string: {}", String::from_utf8_lossy(self.f))
    }

    fn is_format(&self, name: &[u8]) -> bool {
        std::str::from_utf8(name).is_ok_and(|n| self.h.format_key(n).is_some())
    }

    fn is_info(&self, name: &[u8]) -> bool {
        std::str::from_utf8(name).is_ok_and(|n| self.h.info_key(n).is_some())
    }

    /// `register_tag`: a FORMAT name in `[...]` that the header does not
    /// define as FORMAT becomes a fixed column, ALT, or an INFO tag if the
    /// header defines one.
    fn push(&mut self, kind: Kind, key: &[u8], in_block: bool) -> usize {
        let mut kind = kind;
        if let Kind::Format { .. } = kind {
            if self.is_format(key) {
                kind = Kind::Format { defined: true };
            } else if let Some(k) = fixed(key) {
                kind = k;
            } else {
                kind = match key {
                    b"ALT" => Kind::Alt,
                    b"_CHROM_POS_ID" => Kind::ChromPosId,
                    b"RSX" => Kind::Rsx,
                    b"VKX" => Kind::Vkx,
                    _ if self.is_info(key) => Kind::Info { defined: true },
                    _ => Kind::Format { defined: false },
                };
            }
        }
        if let Kind::Info { .. } = kind {
            kind = Kind::Info { defined: self.is_info(key) };
        }
        if matches!(kind, Kind::Gt { .. } | Kind::Tgt { .. } | Kind::IupacGt { .. }) {
            let defined = self.is_format(b"GT");
            kind = match kind {
                Kind::Gt { .. } => Kind::Gt { defined },
                Kind::Tgt { .. } => Kind::Tgt { defined },
                _ => Kind::IupacGt { defined },
            };
        }
        self.toks.push(Tok { kind, key: Some(key.to_vec()), in_block, subscript: -1 });
        self.toks.len() - 1
    }

    /// `parse_tag`: the tag at `p` (the `%`); returns where parsing goes on.
    fn tag(&mut self, p: usize, in_block: bool) -> Result<usize> {
        let f = self.f;
        let at = |i: usize| f.get(i).copied().unwrap_or(0);
        let column = at(p + 1) == b'/';
        let start = if column { p + 2 } else { p + 1 };
        let mut q = start;
        while name_char(at(q)) {
            q += 1;
        }
        if q == start {
            return Err(self.err());
        }
        let name = &f[start..q];
        if in_block && column {
            if let Some(k) = fixed(name) {
                self.push(k, name, true);
            } else if name == b"ALT" {
                let i = self.push(Kind::Alt, name, true);
                self.toks[i].subscript = subscript(f, &mut q);
            } else {
                bail!("could not parse the tag {} in the format string: {}", String::from_utf8_lossy(name), String::from_utf8_lossy(f));
            }
            return Ok(q);
        }
        if in_block {
            if filter_function(&f[start..]) {
                return self.filter_expr(start, true);
            }
            match name {
                b"SAMPLE" => {
                    self.push(Kind::Sample, b"SAMPLE", true);
                }
                b"GT" => {
                    self.push(Kind::Gt { defined: true }, b"GT", true);
                }
                b"TGT" => {
                    self.push(Kind::Tgt { defined: true }, b"GT", true);
                }
                b"IUPACGT" => {
                    self.push(Kind::IupacGt { defined: true }, b"GT", true);
                }
                b"TBCSQ" => {
                    let defined = self.is_format(b"BCSQ");
                    let i = self.push(Kind::Tbcsq { defined }, b"BCSQ", true);
                    // `{N}` haplotype N+1 (so `{0}` the first, as 1); `{*}`
                    // both together, as 0; neither, both apart (-1)
                    let mut sub = subscript(f, &mut q);
                    if sub == -1 {
                        if f[q..].starts_with(b"{*}") {
                            sub = 0;
                            q += 3;
                        }
                    } else {
                        sub = sub.wrapping_add(1);
                    }
                    self.toks[i].subscript = sub;
                }
                b"INFO" => {
                    if at(q) != b'/' {
                        if self.is_info(name) {
                            bail!("could not parse the format string \"{}\": did you mean %INFO/INFO?", String::from_utf8_lossy(f));
                        }
                        return Err(self.err());
                    }
                    let s = q + 1;
                    q = s;
                    while name_char(at(q)) {
                        q += 1;
                    }
                    if q == s {
                        return Err(self.err());
                    }
                    let i = self.push(Kind::Info { defined: false }, &f[s..q], true);
                    self.toks[i].subscript = subscript(f, &mut q);
                }
                b"PBINOM" => {
                    if at(q) != b'(' {
                        bail!("could not parse the expression: {}", String::from_utf8_lossy(f));
                    }
                    let s = q + 1;
                    q = s;
                    while at(q) != 0 && at(q) != b')' {
                        q += 1;
                    }
                    if q == s {
                        return Err(self.err());
                    }
                    let tag = &f[s..q.min(f.len())];
                    if !self.is_format(tag) {
                        bail!("no such FORMAT tag defined in the header: {}", String::from_utf8_lossy(tag));
                    }
                    self.toks.push(Tok { kind: Kind::Pbinom, key: Some(tag.to_vec()), in_block: true, subscript: -1 });
                    q += 1;
                }
                b"N_PASS" => bail!("N_PASS() must be placed outside the square brackets"),
                _ => {
                    let i = self.push(Kind::Format { defined: false }, name, true);
                    self.toks[i].subscript = subscript(f, &mut q);
                }
            }
            return Ok(q);
        }
        if let Some(k) = fixed(name) {
            self.push(k, name, false);
            return Ok(q);
        }
        if filter_function(&f[start..]) {
            return self.filter_expr(start, false);
        }
        match name {
            b"ALT" => {
                let i = self.push(Kind::Alt, name, false);
                self.toks[i].subscript = subscript(f, &mut q);
            }
            b"_CHROM_POS_ID" => {
                self.push(Kind::ChromPosId, name, false);
            }
            b"_GT_TO_PROB3" => {
                self.push(Kind::GtToProb3, name, false);
            }
            b"_PL_TO_PROB3" => {
                self.push(Kind::PlToProb3, name, false);
            }
            b"_GP_TO_PROB3" => {
                self.push(Kind::GpToProb3, name, false);
            }
            b"_GT_TO_HAP" => {
                self.push(Kind::GtToHap, name, false);
            }
            b"_GT_TO_HAP2" => {
                self.push(Kind::GtToHap2, name, false);
            }
            b"RSX" => {
                self.push(Kind::Rsx, name, false);
            }
            b"VKX" => {
                self.push(Kind::Vkx, name, false);
            }
            b"PBINOM" => bail!("PBINOM() is supported only with FORMAT tags, inside [ ] (as in bcftools)"),
            b"INFO" => {
                if at(q) == b'/' {
                    let s = q + 1;
                    q = s;
                    while name_char(at(q)) {
                        q += 1;
                    }
                    if q == s {
                        return Err(self.err());
                    }
                    let i = self.push(Kind::Info { defined: false }, &f[s..q], false);
                    self.toks[i].subscript = subscript(f, &mut q);
                } else {
                    self.toks.push(Tok { kind: Kind::InfoAll, key: None, in_block: false, subscript: -1 });
                }
            }
            b"FORMAT" => self.toks.push(Tok { kind: Kind::FormatAll, key: None, in_block: false, subscript: -1 }),
            b"N_PASS" => {
                // the text between the parentheses, which may nest
                if at(q) != b'(' {
                    bail!("could not parse the expression: {}", String::from_utf8_lossy(f));
                }
                let s = q + 1;
                q = s;
                let mut open = 1;
                while at(q) != 0 && open > 0 {
                    match at(q) {
                        b'(' => open += 1,
                        b')' => open -= 1,
                        _ => {}
                    }
                    q += 1;
                }
                if q == s || open > 0 {
                    return Err(self.err());
                }
                self.toks.push(Tok { kind: Kind::NPass, key: Some(f[s..q - 1].to_vec()), in_block: false, subscript: -1 });
            }
            _ => {
                let i = self.push(Kind::Info { defined: false }, name, false);
                self.toks[i].subscript = subscript(f, &mut q);
            }
        }
        Ok(q)
    }

    /// `set_filter_expr`: an expression function at `start` (its name),
    /// up to the first `)`.
    fn filter_expr(&mut self, start: usize, in_block: bool) -> Result<usize> {
        let Some(close) = memchr::memchr(b')', &self.f[start..]) else { return Err(self.err()) };
        let key = self.f[start..=start + close].to_vec();
        self.toks.push(Tok { kind: Kind::Expr, key: Some(key), in_block, subscript: -1 });
        Ok(start + close + 1)
    }

    /// `parse_sep`: text up to the next `[`, `]` or `%`, with `\n`, `\t` and
    /// `\X` (X itself) unescaped.
    fn sep(&mut self, p: usize, in_block: bool) -> Result<usize> {
        let f = self.f;
        let mut q = p;
        let mut s = Vec::new();
        while q < f.len() && !matches!(f[q], b'[' | b']' | b'%') {
            if f[q] == b'\\' {
                q += 1;
                match f.get(q) {
                    Some(b'n') => s.push(b'\n'),
                    Some(b't') => s.push(b'\t'),
                    Some(&c) => s.push(c),
                    // a backslash at the very end: C reads past the string
                    None => bail!("the format string ends in a backslash: {}", String::from_utf8_lossy(f)),
                }
            } else {
                s.push(f[q]);
            }
            q += 1;
        }
        if s.is_empty() {
            return Err(self.err());
        }
        self.toks.push(Tok { kind: Kind::Sep(Some(s.clone())), key: Some(s), in_block, subscript: -1 });
        Ok(q)
    }
}

/// Reads a format string into tokens, as `convert_init` does; with
/// `auto_newline` a newline is added at the end unless the format has one
/// (bcftools' default; `-N` turns it off).
pub(crate) fn parse(format: &[u8], h: &Header, auto_newline: bool) -> Result<Vec<Tok>> {
    let mut p = Parser { f: format, h, toks: Vec::new() };
    let mut in_block = false;
    let mut i = 0;
    while i < format.len() {
        match format[i] {
            b'[' => {
                in_block = true;
                i += 1;
            }
            b']' => {
                in_block = false;
                p.toks.push(Tok { kind: Kind::Sep(None), key: None, in_block: false, subscript: -1 });
                i += 1;
            }
            b'%' => i = p.tag(i, in_block)?,
            _ => i = p.sep(i, in_block)?,
        }
    }
    if in_block {
        bail!("could not parse the format string, the square bracket \"]\" is missing: {}", String::from_utf8_lossy(format));
    }
    let mut toks = p.toks;
    if auto_newline && !toks.iter().any(|t| t.key.as_deref().is_some_and(|k| k.contains(&b'\n'))) {
        toks.push(Tok { kind: Kind::Sep(Some(b"\n".to_vec())), key: Some(b"\n".to_vec()), in_block: false, subscript: -1 });
    }
    Ok(toks)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::header::{Number, Type};

    fn hdr() -> Header {
        let mut h = Header::new();
        h.info("DP", Number::Count(1), Type::Integer, "d").unwrap();
        h.format("GT", Number::Count(1), Type::String, "g").unwrap();
        h.format("AD", Number::R, Type::Integer, "a").unwrap();
        h.format("END", Number::Count(1), Type::Integer, "e").unwrap();
        h
    }

    fn kinds(f: &str) -> Vec<(Kind, bool, i32)> {
        parse(f.as_bytes(), &hdr(), false).unwrap().into_iter().map(|t| (t.kind, t.in_block, t.subscript)).collect()
    }

    #[test]
    fn tags_are_read_as_convert_init_reads_them() {
        use Kind::*;
        let sep = |s: &str| Sep(Some(s.as_bytes().to_vec()));
        assert_eq!(kinds("%POS{1}"), [(Pos, false, -1), (sep("{1}"), false, -1)]);
        assert_eq!(kinds("[%POS{1}]"), [(Pos, true, 1), (Sep(None), false, -1)]);
        assert_eq!(kinds("%DP{}"), [(Info { defined: true }, false, 0)]);
        assert_eq!(kinds("%DP{x}"), [(Info { defined: true }, false, -1), (sep("{x}"), false, -1)]);
        assert_eq!(kinds("[%END]%END"), [(Format { defined: true }, true, -1), (Sep(None), false, -1), (End, false, -1)]);
        assert_eq!(kinds("[%/END]"), [(End, true, -1), (Sep(None), false, -1)]);
        assert_eq!(kinds("[%DP]"), [(Info { defined: true }, true, -1), (Sep(None), false, -1)]);
        assert_eq!(kinds("[%XX]"), [(Format { defined: false }, true, -1), (Sep(None), false, -1)]);
        assert_eq!(kinds("%XX"), [(Info { defined: false }, false, -1)]);
        assert_eq!(kinds(r"\%\[\\\q\t"), [(sep("%[\\q\t"), false, -1)]);
        assert_eq!(kinds("x]%ALT{4294967295}"), [(sep("x"), false, -1), (Sep(None), false, -1), (Alt, false, -1)]);
        for bad in ["%%", "%", "[%SAMPLE", "[%INFO]", "[%/XX]", "%INFO/"] {
            assert!(parse(bad.as_bytes(), &hdr(), true).is_err(), "{bad}");
        }
    }

    #[test]
    fn a_newline_is_added_unless_there_is_one() {
        let t = parse(b"%POS", &hdr(), true).unwrap();
        assert_eq!(t.last().unwrap().kind, Kind::Sep(Some(b"\n".to_vec())));
        assert_eq!(parse(b"[%POS\\n]", &hdr(), true).unwrap().len(), 3);
        assert_eq!(parse(b"", &hdr(), true).unwrap().len(), 1);
    }
}
