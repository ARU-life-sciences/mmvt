//! Reading a VCF header into a [`Header`], the way htslib 1.25 reads it
//! (`bcf_hdr_parse`, `bcf_hdr_parse_line`, `bcf_hdr_add_hrec` in vcf.c), so
//! that writing it back gives what `bcftools view` writes:
//!
//! - `##fileformat=VCF...` must be the first line (htslib does not
//!   recognise the file otherwise);
//! - structured lines (`##KEY=<...>`) are rewritten as htslib rewrites
//!   them: spaces around keys and values dropped, trailing junk after `>`
//!   dropped, `IDX=` left out;
//! - lines htslib cannot parse (no `=`, an unclosed `<`) are dropped, as
//!   are INFO, FORMAT, FILTER and contig lines without an ID or with a bad
//!   IDX, and repeated lines: a second definition of the same ID (the first
//!   wins), a second identical `##key=value` line, a second structured line
//!   with the same key and ID; each is reported in [`Parsed::warnings`];
//! - the file's own `##FILTER=<ID=PASS,...>` line moves to the second line;
//! - `Type=` other than the five types is read as String, a missing `Type`
//!   as String and a missing or unreadable `Number` as `.`; a Flag always has
//!   Number=0; VCF 4.4/4.5's FORMAT `Number=P|LA|LR|LG|M` are read as `.`
//!   (the line itself is kept as it was).

use crate::header::{Def, Header, Meta, Number, Type};
use anyhow::{Result, bail};
use std::collections::HashSet;

/// A header read from a file.
pub(crate) struct Parsed {
    pub header: Header,
    /// htslib's version number for `##fileformat` (VCFv4.4 is 4_004_000)
    pub version: u32,
    /// lines dropped or read with a fallback, with their line numbers
    pub warnings: Vec<String>,
}

/// VCF 4.4's version number, from which GT may start with a phasing
/// prefix (`|0/1`).
pub(crate) const VCF44: u32 = 4_004_000;

/// One `key=value` of a structured line; the value keeps its quotes.
type Pair = (Vec<u8>, Vec<u8>);

enum Line {
    Generic(Vec<u8>, Vec<u8>),
    Structured(Vec<u8>, Vec<Pair>),
}

/// Reads the header text: `meta` is the `##` lines (each ending in a
/// newline), `columns` the `#CHROM` line.
pub(crate) fn parse(meta: &[u8], columns: &[u8]) -> Result<Parsed> {
    let mut h = Header::new();
    let mut warnings = Vec::new();
    let mut seen: HashSet<Vec<u8>> = HashSet::new();
    let mut version = 0u32;
    let mut first = true;
    let mut pass_seen = false;
    for (i, raw) in meta.split(|&c| c == b'\n').enumerate() {
        let lineno = i + 1;
        let line = raw.strip_suffix(b"\r").unwrap_or(raw);
        if raw.is_empty() {
            // after the last newline (VcfText passes only ## lines)
            continue;
        }
        if first {
            if !line.starts_with(b"##fileformat=VCF") {
                bail!("line 1: a VCF starts with ##fileformat=VCFv4.x");
            }
            first = false;
        }
        let parsed = match parse_line(line) {
            Ok(l) => l,
            Err(why) => {
                warnings.push(format!("line {lineno}: header line dropped ({why}): {}", lossy(line)));
                continue;
            }
        };
        match parsed {
            Line::Generic(key, value) => {
                let mut k = key.clone();
                k.push(b'=');
                k.extend_from_slice(&value);
                if !seen.insert(k.clone()) {
                    if lineno > 1 {
                        warnings.push(format!("line {lineno}: repeated header line dropped: {}", lossy(line)));
                    }
                    continue;
                }
                if key == b"fileformat" {
                    version = version_of(&value);
                    if lineno == 1 {
                        h.fileformat = lossy(&value);
                        continue;
                    }
                }
                h.metas.push(Meta::Line(lossy(&k)));
            }
            Line::Structured(key, pairs) => {
                let text = render(&key, &pairs);
                let id = find(&pairs, b"ID");
                let bad_idx = find(&pairs, b"IDX").is_some_and(|v| !valid_idx(v));
                match key.as_slice() {
                    b"contig" | b"INFO" | b"FILTER" | b"FORMAT" => {
                        let Some(id) = id else {
                            warnings.push(format!("line {lineno}: header line without an ID dropped: {}", lossy(line)));
                            continue;
                        };
                        if bad_idx {
                            warnings.push(format!("line {lineno}: header line with a bad IDX dropped: {}", lossy(line)));
                            continue;
                        }
                        let id = lossy(id);
                        let dup = match key.as_slice() {
                            b"contig" => h.contig_ids.contains_key(&id),
                            b"INFO" => h.infos.iter().any(|d| d.id == id),
                            b"FORMAT" => h.formats.iter().any(|d| d.id == id),
                            _ => id != "PASS" && h.filters.iter().any(|f| f.0 == id),
                        };
                        if dup {
                            warnings.push(format!("line {lineno}: second definition of {id} dropped: {}", lossy(line)));
                            continue;
                        }
                        match key.as_slice() {
                            b"contig" => {
                                let n = h.contigs.len() as u32;
                                h.contigs.push((id.clone(), find(&pairs, b"length").and_then(contig_len)));
                                h.contig_ids.insert(id, n);
                            }
                            b"FILTER" => {
                                let d = description(&pairs);
                                if id == "PASS" {
                                    // htslib puts each PASS line it reads second, so the last wins
                                    if pass_seen {
                                        warnings.push(format!("line {lineno}: a second PASS line replaces the first"));
                                    }
                                    pass_seen = true;
                                    h.filters[0].1 = d;
                                    h.pass_line = Some(lossy(&text));
                                    continue;
                                }
                                h.filters.push((id, d));
                            }
                            _ => {
                                let is_fmt = key == b"FORMAT";
                                let (def, why) = definition(id, &pairs, is_fmt);
                                if let Some(why) = why {
                                    warnings.push(format!("line {lineno}: {why}: {}", lossy(line)));
                                }
                                if is_fmt { h.formats.push(def) } else { h.infos.push(def) }
                            }
                        }
                    }
                    _ => {
                        if let Some(id) = id {
                            let mut k = key.clone();
                            k.extend_from_slice(b"=<ID=");
                            k.extend_from_slice(id);
                            k.push(b'>');
                            if !seen.insert(k) {
                                warnings.push(format!("line {lineno}: repeated header line dropped: {}", lossy(line)));
                                continue;
                            }
                        }
                    }
                }
                h.metas.push(Meta::Line(lossy(&text)));
            }
        }
    }
    if first {
        bail!("line 1: a VCF starts with ##fileformat=VCFv4.x");
    }
    h.samples = samples(columns)?;
    Ok(Parsed { header: h, version, warnings })
}

/// `bcf_hdr_parse_line`, byte for byte: Err is the reason htslib gives.
fn parse_line(line: &[u8]) -> Result<Line, &'static str> {
    // past the end reads as C's terminating NUL
    let at = |i: usize| line.get(i).copied().unwrap_or(0);
    if !line.starts_with(b"##") {
        return Err("not a ## line");
    }
    let mut p = 2;
    let mut q = p;
    while at(q) != 0 && at(q) != b'=' {
        q += 1;
    }
    if at(q) != b'=' || q == p {
        return Err("missing '='");
    }
    let key = line[p..q].to_vec();
    q += 1;
    p = q;
    if at(p) != b'<' {
        return Ok(Line::Generic(key, line[p.min(line.len())..].to_vec()));
    }
    let mut pairs: Vec<Pair> = Vec::new();
    let mut nopen = 1;
    while at(q) != 0 && nopen > 0 {
        q += 1;
        p = q;
        while at(q) == b' ' {
            p += 1;
            q += 1;
        }
        if p == q && (at(q).is_ascii_alphabetic() || at(q) == b'_') {
            q += 1;
            while at(q).is_ascii_alphanumeric() || at(q) == b'_' || at(q) == b'.' {
                q += 1;
            }
        }
        let n = q - p;
        let mut m = 0;
        while at(q) == b' ' {
            q += 1;
            m += 1;
        }
        if at(q) != b'=' || n == 0 {
            return Err("missing '='");
        }
        let k = line[p..q - m].to_vec();
        q += 1;
        p = q;
        while at(q) == b' ' {
            p += 1;
            q += 1;
        }
        let (mut quoted, ending) = match at(p) {
            b'"' => {
                p += 1;
                (true, b'"')
            }
            b'[' => (true, b']'),
            _ => (false, 0),
        };
        if quoted {
            q += 1;
        }
        while at(q) != 0 {
            if quoted {
                if at(q) == ending && !is_escaped(line, p, q) {
                    break;
                }
            } else {
                if at(q) == b'<' {
                    nopen += 1;
                }
                if at(q) == b'>' {
                    nopen -= 1;
                }
                if nopen == 0 || (at(q) == b',' && nopen == 1) {
                    break;
                }
            }
            q += 1;
        }
        let mut r = q;
        if quoted && ending == b']' {
            if at(q) == ending {
                r += 1;
                q += 1;
                quoted = false;
            } else {
                return Err("missing ']'");
            }
        }
        while r > p && at(r - 1) == b' ' {
            r -= 1;
        }
        let body = &line[p.min(line.len())..r.min(line.len()).max(p.min(line.len()))];
        let v = if quoted { [&b"\""[..], body, b"\""].concat() } else { body.to_vec() };
        pairs.push((k, v));
        if quoted && at(q) == ending {
            q += 1;
        }
        if at(q) == b'>' {
            if nopen > 0 {
                nopen -= 1;
            }
            q += 1;
        }
    }
    if nopen > 0 {
        return Err("incomplete");
    }
    Ok(Line::Structured(key, pairs))
}

/// An odd number of backslashes before `q` (back to `min`).
fn is_escaped(line: &[u8], min: usize, q: usize) -> bool {
    let mut n = 0;
    let mut i = q;
    while i > min && line.get(i - 1) == Some(&b'\\') {
        n += 1;
        i -= 1;
    }
    n % 2 == 1
}

/// `##KEY=<k=v,...>` as htslib writes it, without `##` and `IDX`.
fn render(key: &[u8], pairs: &[Pair]) -> Vec<u8> {
    let mut o = key.to_vec();
    o.extend_from_slice(b"=<");
    let mut n = 0;
    for (k, v) in pairs {
        if k == b"IDX" {
            continue;
        }
        if n > 0 {
            o.push(b',');
        }
        o.extend_from_slice(k);
        o.push(b'=');
        o.extend_from_slice(v);
        n += 1;
    }
    o.push(b'>');
    o
}

fn find<'a>(pairs: &'a [Pair], key: &[u8]) -> Option<&'a [u8]> {
    pairs.iter().find(|(k, _)| k == key).map(|(_, v)| v.as_slice())
}

fn lossy(b: &[u8]) -> String {
    String::from_utf8_lossy(b).into_owned()
}

/// htslib's IDX check: `strtol` must read all of it, 0 to INT_MAX - 2.
fn valid_idx(v: &[u8]) -> bool {
    match super::parse::strtol(v) {
        Some((n, used, overflow)) => used == v.len() && !overflow && (0..i32::MAX as i64 - 1).contains(&n),
        // no digits: C's end pointer is the start, fine only if empty
        None => v.is_empty(),
    }
}

/// `length=` as htslib reads it (`strtoll`, a leading quote skipped); None
/// when it cannot be read or is negative (htslib then uses 0).
fn contig_len(v: &[u8]) -> Option<u64> {
    let v = v.strip_prefix(b"\"").unwrap_or(v);
    let (n, _, overflow) = super::parse::strtol(v)?;
    (n >= 0).then_some(if overflow { i64::MAX as u64 } else { n as u64 })
}

/// The Description, without its quotes and escapes.
fn description(pairs: &[Pair]) -> String {
    let Some(d) = find(pairs, b"Description") else { return String::new() };
    let d = d.strip_prefix(b"\"").and_then(|d| d.strip_suffix(b"\"")).unwrap_or(d);
    let mut o = Vec::with_capacity(d.len());
    let mut i = 0;
    while i < d.len() {
        if d[i] == b'\\' && i + 1 < d.len() && matches!(d[i + 1], b'"' | b'\\') {
            i += 1;
        }
        o.push(d[i]);
        i += 1;
    }
    lossy(&o)
}

/// An INFO or FORMAT definition as htslib reads it, and a warning when it
/// had to guess.
fn definition(id: String, pairs: &[Pair], is_fmt: bool) -> (Def, Option<String>) {
    let mut why = None;
    let ty = match find(pairs, b"Type") {
        Some(b"Integer") => Type::Integer,
        Some(b"Float") => Type::Float,
        Some(b"String") => Type::String,
        Some(b"Character") => Type::Character,
        Some(b"Flag") => Type::Flag,
        Some(t) => {
            why = Some(format!("Type={} read as String", lossy(t)));
            Type::String
        }
        None => {
            why = Some("no Type, read as String".to_string());
            Type::String
        }
    };
    let mut number = match find(pairs, b"Number") {
        Some(b"A") => Number::A,
        Some(b"R") => Number::R,
        Some(b"G") => Number::G,
        Some(b".") => Number::Any,
        Some(b"P" | b"LA" | b"LR" | b"LG" | b"M") if is_fmt => Number::Any,
        Some(n) => match scan_int(n) {
            Some(k) if (0..0xfffff).contains(&k) => Number::Count(k as u32),
            _ => {
                why = Some(format!("Number={} read as .", lossy(n)));
                Number::Any
            }
        },
        None => {
            why = Some("no Number, read as .".to_string());
            Number::Any
        }
    };
    if ty == Type::Flag && number != Number::Count(0) {
        why = Some("a Flag has Number=0".to_string());
        number = Number::Count(0);
    }
    (Def { id, number, ty, description: description(pairs) }, why)
}

/// `sscanf(s, "%d")`.
fn scan_int(s: &[u8]) -> Option<i64> {
    super::parse::strtol(s).and_then(|(n, _, overflow)| (!overflow).then_some(n))
}

/// htslib's version number: VCFv4.3 is 4_003_000; 0 if unreadable.
fn version_of(v: &[u8]) -> u32 {
    let Some(i) = v.windows(4).position(|w| w == b"VCFv") else { return 0 };
    let rest = &v[i + 4..];
    let Some(dot) = rest.iter().position(|&c| c == b'.') else { return 0 };
    let (major, _, o1) = super::parse::str2int(&rest[..dot]);
    let (minor, _, o2) = super::parse::str2int(&rest[dot + 1..]);
    if o1 || o2 || !(0..1000).contains(&major) || !(0..1000).contains(&minor) {
        return 0;
    }
    (major * 1_000_000 + minor * 1000) as u32
}

/// The sample names from the `#CHROM` line (`bcf_hdr_parse_sample_line`).
fn samples(columns: &[u8]) -> Result<Vec<String>> {
    let line = columns.strip_suffix(b"\n").unwrap_or(columns);
    let line = line.strip_suffix(b"\r").unwrap_or(line);
    let fixed = b"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO";
    let Some(rest) = line.strip_prefix(&fixed[..]) else {
        bail!("the #CHROM line must have the eight columns #CHROM to INFO, separated by tabs");
    };
    if rest.is_empty() {
        return Ok(Vec::new());
    }
    let Some(rest) = rest.strip_prefix(b"\tFORMAT\t") else {
        bail!("the #CHROM line has columns after INFO but no FORMAT column and samples (or spaces for tabs)");
    };
    let mut names: Vec<String> = Vec::new();
    let mut seen = HashSet::new();
    for s in rest.split(|&c| c == b'\t') {
        if s.iter().all(|c| matches!(c, b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r')) {
            bail!("the #CHROM line has an empty sample name (a tab too many?)");
        }
        let name = lossy(s);
        if !seen.insert(name.clone()) {
            bail!("sample '{name}' is named twice in the #CHROM line");
        }
        names.push(name);
    }
    Ok(names)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn text(meta: &str, columns: &str) -> (String, Vec<String>) {
        let p = parse(meta.as_bytes(), columns.as_bytes()).unwrap();
        (String::from_utf8(p.header.to_bytes()).unwrap(), p.warnings)
    }

    #[test]
    fn written_back_as_bcftools_view_writes_it() {
        // what bcftools 1.25 view writes for this header (probed)
        let meta = "##fileformat=VCFv4.3\n##source=x\n##FILTER=<ID=q10,Description=\"low\">\n\
            ##FILTER=<ID=PASS,Description=\"My pass\">\n\
            ##INFO=< ID = DP , Number=1,Type=Integer,Description=\"a \\\"q\\\" b\",Source=\"x\",Version=3>  junk\n\
            ##INFO=<ID=DP,Number=2,Type=Integer,Description=\"dup\">\n##source=x\n##source=y\n\
            ##ALT=<ID=DEL,Description=\"Deletion\">\n##ALT=<ID=DEL,Description=\"Deletion2\">\n\
            ##contig=<ID=chr1,length=100,assembly=b37>\n##contig=<ID=chr1,length=200>\n##bad line\n\
            ##META=<ID=Assay,Type=String,Number=.,Values=[WholeGenome, Exome]>\n\
            ##INFO=<ID=FL,Number=1,Type=Flag,Description=\"f\">\n\
            ##INFO=<ID=X,Number=1,Type=Weird,Description=\"w\">\n##INFO=<ID=Y,Description=\"noty\">\n\
            ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n##IDX=<ID=Z,IDX=5>\n\
            ##INFO=<ID=W,Number=1,Type=Integer,Description=\"w\",IDX=7>\n";
        let (t, warnings) = text(meta, "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\n");
        let want = "##fileformat=VCFv4.3\n##FILTER=<ID=PASS,Description=\"My pass\">\n##source=x\n\
            ##FILTER=<ID=q10,Description=\"low\">\n\
            ##INFO=<ID=DP,Number=1,Type=Integer,Description=\"a \\\"q\\\" b\",Source=\"x\",Version=3>\n\
            ##source=y\n##ALT=<ID=DEL,Description=\"Deletion\">\n##contig=<ID=chr1,length=100,assembly=b37>\n\
            ##META=<ID=Assay,Type=String,Number=.,Values=[WholeGenome, Exome]>\n\
            ##INFO=<ID=FL,Number=1,Type=Flag,Description=\"f\">\n\
            ##INFO=<ID=X,Number=1,Type=Weird,Description=\"w\">\n##INFO=<ID=Y,Description=\"noty\">\n\
            ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n##IDX=<ID=Z>\n\
            ##INFO=<ID=W,Number=1,Type=Integer,Description=\"w\">\n\
            #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\n";
        assert_eq!(t, want);
        assert!(warnings.iter().any(|w| w.contains("##bad line")), "{warnings:?}");
        let p = parse(meta.as_bytes(), b"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n").unwrap();
        let h = &p.header;
        let dp = h.info_key("DP").unwrap();
        assert_eq!((h.info_def(dp).number, h.info_def(dp).ty), (Number::Count(1), Type::Integer));
        assert_eq!(h.info_def(dp).description, "a \"q\" b");
        let fl = h.info_key("FL").unwrap();
        assert_eq!(h.info_def(fl).number, Number::Count(0));
        assert_eq!(h.info_def(h.info_key("X").unwrap()).ty, Type::String);
        assert_eq!(h.info_def(h.info_key("Y").unwrap()).number, Number::Any);
        assert_eq!(h.contig_len(h.contig_id("chr1").unwrap()), Some(100));
        assert_eq!(h.filter_key("q10").map(|k| h.filter_name(k)), Some(Some("q10")));
        assert_eq!(p.version, 4_003_000);
    }

    #[test]
    fn what_htslib_refuses() {
        let c = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
        assert!(parse(b"##contig=<ID=chr1>\n##fileformat=VCFv4.3\n", c.as_bytes()).is_err());
        assert!(parse(b"", c.as_bytes()).is_err());
        let m = b"##fileformat=VCFv4.3\n";
        assert!(parse(m, b"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\n").is_err());
        assert!(parse(m, b"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\ta\n").is_err());
        assert!(parse(m, b"#CHROM POS ID REF ALT QUAL FILTER INFO\n").is_err());
        assert!(parse(m, b"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\t\n").is_err());
        let p = parse(m, b"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta b\tc\r\n").unwrap();
        assert_eq!(p.header.samples(), ["a b", "c"]);
    }

    #[test]
    fn versions() {
        assert_eq!(version_of(b"VCFv4.4"), VCF44);
        assert_eq!(version_of(b"VCFv4.10"), 4_010_000);
        assert_eq!(version_of(b"VCF4.3"), 0);
    }
}
