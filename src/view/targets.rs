//! Targets (`-t`, `-T`): which records the synced reader lets through
//! when streaming, as htslib 1.25's `bcf_sr_regions` does.
//!
//! htslib walks the sorted, merged target list alongside the records and
//! starts again from the top of a chromosome whenever the position goes
//! back. That comes to a plain test, which is what is done here: a record
//! is in the targets when a target on its chromosome ends at or after the
//! record's first base and starts at or before its last.

use crate::bcf::{BcfHeader, BcfRecord};
use anyhow::{Context, Result, bail};
use std::collections::HashMap;
use std::io::Read;
use std::path::Path;

/// htslib's `MAX_CSI_COOR`: the end of a target given as a whole
/// chromosome.
const MAX_CSI_COOR: i64 = (1 << (14 + 30)) - 1;

/// What overlapping a target means (`--targets-overlap`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Overlap {
    /// the record's POS is in a target (0, `pos`, the default)
    #[default]
    Pos,
    /// any base from POS to POS+rlen-1 is (1, `record`)
    Record,
    /// any base of the variant proper (REF bases shared with every ALT
    /// at the start left out) is (2, `variant`)
    Variant,
}

impl Overlap {
    /// `--targets-overlap`: pos, record, variant (any case) or 0, 1, 2,
    /// as bcftools' `parse_overlap_option` reads it.
    pub fn parse(s: &str) -> Result<Overlap> {
        Ok(match s {
            "0" => Overlap::Pos,
            "1" => Overlap::Record,
            "2" => Overlap::Variant,
            _ if s.eq_ignore_ascii_case("pos") => Overlap::Pos,
            _ if s.eq_ignore_ascii_case("record") => Overlap::Record,
            _ if s.eq_ignore_ascii_case("variant") => Overlap::Variant,
            _ => bail!("could not parse: --targets-overlap {s}"),
        })
    }
}

/// The targets of `-t`/`-T`.
#[derive(Clone, Debug, Default)]
pub struct Targets {
    /// `^`: keep the records that overlap no target
    pub exclude: bool,
    /// `--targets-overlap`
    pub overlap: Overlap,
    /// per chromosome, 0-based inclusive, sorted, merged and disjoint
    regions: Regions,
}

impl Targets {
    /// `-t [^]LIST`: chr, chr:pos, chr:beg-end, chr:beg-, `{name:with:colons}:pos`,
    /// comma-separated, as htslib's `_regions_init_string` reads them
    /// (positions as `hts_parse_decimal`: `1.5k`, `2e3`).
    pub fn parse(s: &str) -> Result<Targets> {
        let (exclude, list) = match s.strip_prefix('^') {
            Some(r) => (true, r),
            None => (false, s),
        };
        let mut raw = Raw::default();
        parse_list(list.as_bytes(), &mut raw).with_context(|| format!("Failed to read the targets: {s}"))?;
        Ok(Targets { exclude, overlap: Overlap::Pos, regions: raw.finish() })
    }

    /// `-T [^]FILE`: tab-separated CHROM, POS[, END] lines (plain or
    /// gzipped), `#` lines skipped, BED (0-based starts) when the name
    /// ends in `.bed` or `.bed.gz`, CHROM and POS of a VCF; as htslib reads
    /// a targets file that has no index. A file with a tabix or CSI index
    /// beside it is refused (bcftools reads those through the index, with
    /// the index's columns).
    pub fn read_file(arg: &str) -> Result<Targets> {
        let (exclude, name) = match arg.strip_prefix('^') {
            Some(r) => (true, r),
            None => (false, arg),
        };
        let fail = || format!("Failed to read the targets: {arg}");
        for idx in index_names(name) {
            if Path::new(&idx).exists() {
                bail!("{}: {idx} is an index of the targets file; mmvt reads targets files without one (see docs/view.md)", fail());
            }
        }
        // the error names the file
        let (mut r, is_bcf) = crate::text::open_sniffed(Path::new(name), 1).context("Failed to read the targets")?;
        if is_bcf {
            bail!("{}: a BCF file", fail());
        }
        let mut text = Vec::new();
        r.read_to_end(&mut text).with_context(fail)?;
        let raw = parse_file(name, &text).with_context(fail)?;
        Ok(Targets { exclude, overlap: Overlap::Pos, regions: raw })
    }

    /// Whether the synced reader passes `rec` (in `hdr`'s numbering).
    pub(crate) fn keeps(&self, rec: &BcfRecord, hdr: &BcfHeader) -> bool {
        let Some(name) = usize::try_from(rec.rid()).ok().and_then(|r| hdr.contig_name(r)) else {
            return self.exclude;
        };
        self.keeps_site(name, rec.pos(), rec.rlen(), rec.alleles())
    }

    /// Whether a record needs its length to be tested (`--targets-overlap`
    /// record or variant).
    pub(crate) fn needs_rlen(&self) -> bool {
        self.overlap != Overlap::Pos
    }

    /// Whether the synced reader passes a record on sequence `name` at
    /// `pos` (0-based) covering `rlen` bases, with these alleles (REF
    /// first; C strings). `rlen` is not used for `--targets-overlap pos`.
    pub(crate) fn keeps_site<'a>(&self, name: &[u8], pos: i64, rlen: i64, alleles: impl Iterator<Item = &'a [u8]>) -> bool {
        let (beg, end) = match self.overlap {
            Overlap::Pos => (pos, pos),
            Overlap::Record => (pos, pos + rlen - 1),
            Overlap::Variant => variant_bounds(pos, rlen, alleles),
        };
        self.overlaps_range(name, beg, end) != self.exclude
    }

    /// Whether a target on `name` overlaps `beg..=end` (0-based), as
    /// `bcf_sr_regions_overlap` finds it.
    pub(crate) fn overlaps_range(&self, name: &[u8], beg: i64, end: i64) -> bool {
        let Some(regs) = self.regions.get(name) else { return false };
        // BCF-73: a start before 0 (a record at POS 0) makes htslib seek
        // back to the sequence's first target and leave its cursor at
        // -1..-1, which it then counts as overlapping
        if beg < 0 {
            return end >= -1;
        }
        // the first target ending at or after beg
        let i = regs.partition_point(|&(_, e)| e < beg);
        i < regs.len() && regs[i].0 <= end
    }

    /// `^`: records overlapping no target pass.
    pub(crate) fn is_exclude(&self) -> bool {
        self.exclude
    }
}

/// `_set_variant_boundaries`: the REF bases every ALT shares at the start
/// (at most `rlen`) left out; `pos` to `pos + rlen - 1` otherwise.
pub(crate) fn variant_bounds<'a>(pos: i64, rlen: i64, mut alleles: impl Iterator<Item = &'a [u8]>) -> (i64, i64) {
    let mut off = 0;
    if let Some(r) = alleles.next() {
        let r = cstr(r);
        off = rlen;
        for a in alleles {
            let a = cstr(a);
            let j = r.iter().zip(a).take_while(|(x, y)| x == y).count() as i64;
            off = off.min(j);
            if off == 0 {
                break;
            }
        }
    }
    (pos + off, pos + rlen - 1)
}

fn cstr(b: &[u8]) -> &[u8] {
    &b[..memchr::memchr(0, b).unwrap_or(b.len())]
}

/// Where htslib looks for an index of `fn` (`hts_idx_check_local`).
fn index_names(name: &str) -> Vec<String> {
    let mut v = vec![format!("{name}.csi"), format!("{name}.tbi")];
    if let Some(dot) = name.rfind('.')
        && !name[dot..].contains('/')
    {
        v.push(format!("{}.csi", &name[..dot]));
        v.push(format!("{}.tbi", &name[..dot]));
    }
    v
}

/// Targets as added, before sorting and merging.
#[derive(Default)]
struct Raw {
    order: Vec<Vec<u8>>,
    by: HashMap<Vec<u8>, Vec<(i64, i64)>>,
}

impl Raw {
    /// `_regions_add`: 1-based inclusive in, 0-based stored; -1,-1 is the
    /// whole chromosome.
    fn add(&mut self, chr: &[u8], start: i64, end: i64) {
        let (s, e) = if start == -1 && end == -1 {
            (0, MAX_CSI_COOR - 1)
        } else {
            (start.wrapping_sub(1), end.wrapping_sub(1))
        };
        if !self.by.contains_key(chr) {
            self.order.push(chr.to_vec());
        }
        self.by.entry(chr.to_vec()).or_default().push((s, e));
    }

    fn is_empty(&self) -> bool {
        self.order.is_empty()
    }

    /// `_regions_sort_and_merge`, then the targets `advance_creg` skips
    /// (start > end) left out.
    fn finish(self) -> Regions {
        let mut out = HashMap::new();
        for (chr, mut regs) in self.by {
            regs.sort();
            let mut i = 0;
            while i < regs.len() {
                let mut j = i + 1;
                while j < regs.len() && regs[i].1 >= regs[j].0 {
                    if regs[i].1 < regs[j].1 {
                        regs[i].1 = regs[j].1;
                    }
                    regs[j] = (1, 0);
                    j += 1;
                }
                i = j;
            }
            regs.retain(|&(s, e)| s <= e);
            out.insert(chr, regs);
        }
        out
    }
}

/// `hts_parse_decimal(str, &end, 0)`: the value and where the number ends
/// (`None` when there are no digits).
fn parse_decimal(s: &[u8]) -> (i64, Option<usize>) {
    let at = |i: usize| s.get(i).copied().unwrap_or(0);
    let mut i = 0;
    while matches!(at(i), b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r') {
        i += 1;
    }
    let mut n: u64 = 0;
    let (mut digits, mut decimals, mut e) = (0u32, 0i32, 0i32);
    let mut neg = false;
    if at(i) == b'+' || at(i) == b'-' {
        neg = at(i) == b'-';
        i += 1;
    }
    while at(i).is_ascii_digit() {
        digits += 1;
        n = n.wrapping_mul(10).wrapping_add((at(i) - b'0') as u64);
        i += 1;
    }
    if at(i) == b'.' {
        i += 1;
        while at(i).is_ascii_digit() {
            decimals += 1;
            digits += 1;
            n = n.wrapping_mul(10).wrapping_add((at(i) - b'0') as u64);
            i += 1;
        }
    }
    match at(i) {
        b'e' | b'E' => {
            i += 1;
            let mut eneg = false;
            if at(i) == b'+' || at(i) == b'-' {
                eneg = at(i) == b'-';
                i += 1;
            }
            while at(i).is_ascii_digit() {
                e = ((e as i64 as u64).wrapping_mul(10).wrapping_add((at(i) - b'0') as u64)) as i32;
                i += 1;
            }
            if eneg {
                e = e.wrapping_neg();
            }
        }
        b'k' | b'K' => {
            e += 3;
            i += 1;
        }
        b'm' | b'M' => {
            e += 6;
            i += 1;
        }
        b'g' | b'G' => {
            e += 9;
            i += 1;
        }
        _ => {}
    }
    e = e.wrapping_sub(decimals);
    while e > 0 && n != 0 {
        n = n.wrapping_mul(10);
        e -= 1;
    }
    while e < 0 && n != 0 {
        n /= 10;
        e += 1;
    }
    let v = if neg { (n as i64).wrapping_neg() } else { n as i64 };
    (v, (digits > 0).then_some(i))
}

/// `_regions_init_string`.
fn parse_list(s: &[u8], raw: &mut Raw) -> Result<()> {
    let at = |i: usize| s.get(i).copied().unwrap_or(0);
    let bad = || anyhow::anyhow!("Could not parse the region(s): {}", String::from_utf8_lossy(s));
    let (mut sp, mut ep) = (0usize, 0usize);
    loop {
        let name: &[u8] = if at(ep) == b'{' {
            while at(ep) != 0 && at(ep) != b'}' {
                ep += 1;
            }
            if at(ep) == 0 {
                bail!("Could not parse the region, mismatching braces in: \"{}\"", String::from_utf8_lossy(s));
            }
            ep += 1;
            &s[sp + 1..ep - 1]
        } else {
            while at(ep) != 0 && at(ep) != b',' && at(ep) != b':' {
                ep += 1;
            }
            &s[sp..ep]
        };
        if at(ep) == b':' {
            sp = ep + 1;
            let (from, end) = parse_decimal(&s[sp.min(s.len())..]);
            let Some(len) = end else { return Err(bad()) };
            ep = sp + len;
            if at(ep) == 0 || at(ep) == b',' {
                raw.add(name, from, from);
                sp = ep;
                continue;
            }
            if at(ep) != b'-' {
                return Err(bad());
            }
            ep += 1;
            sp = ep;
            let (mut to, end) = parse_decimal(&s[sp.min(s.len())..]);
            if let Some(len) = end {
                ep = sp + len;
            }
            if at(ep) != 0 && at(ep) != b',' {
                return Err(bad());
            }
            if end.is_none() {
                to = MAX_CSI_COOR - 1;
            }
            raw.add(name, from, to);
            if at(ep) == 0 {
                break;
            }
            sp = ep;
        } else if at(ep) == 0 || at(ep) == b',' {
            if !name.is_empty() {
                raw.add(name, -1, -1);
            }
            if at(ep) == 0 {
                break;
            }
            ep += 1;
            sp = ep;
        } else {
            return Err(bad());
        }
    }
    Ok(())
}

/// A targets file line: chromosome, from, to.
type Line<'a> = (&'a [u8], i64, i64);

/// Targets per chromosome: 0-based inclusive, sorted, merged.
type Regions = HashMap<Vec<u8>, Vec<(i64, i64)>>;

/// `_regions_parse_line`: Some((chr, from, to)), None for a comment line,
/// Err for a line that does not parse.
fn parse_line(line: &[u8], ichr: usize, ifrom: usize, ito: usize) -> Result<Option<Line<'_>>, ()> {
    let at = |i: usize| line.get(i).copied().unwrap_or(0);
    if at(0) == b'#' {
        return Ok(None);
    }
    let (k, l) = if ifrom <= ito { (ifrom, ito) } else { (ito, ifrom) };
    let mut se = 0usize;
    let mut ss = 0usize;
    let mut i = 0;
    while i <= k && at(se) != 0 {
        if i == 0 {
            ss = se;
            se += 1;
        } else {
            se += 1;
            ss = se;
        }
        while at(se) != 0 && at(se) != b'\t' {
            se += 1;
        }
        i += 1;
    }
    if i <= k {
        return Err(());
    }
    let num = |p: usize| -> Result<i64, ()> {
        let (v, end) = parse_decimal(&line[p.min(line.len())..]);
        let Some(len) = end else { return Err(()) };
        let c = at(p + len);
        if c != 0 && c != b'\t' {
            return Err(());
        }
        Ok(v)
    };
    let (from, to);
    if k == l {
        from = num(ss)?;
        to = from;
    } else {
        let first = num(ss)?;
        while i <= l && at(se) != 0 {
            // `for (i=k; i<l && *se; i++)`, counted from k
            se += 1;
            ss = se;
            while at(se) != 0 && at(se) != b'\t' {
                se += 1;
            }
            i += 1;
        }
        if i <= l {
            return Err(());
        }
        let second = num(ss)?;
        if k == ifrom {
            from = first;
            to = second;
        } else {
            to = first;
            from = second;
        }
    }
    let (mut ss, mut se) = (0usize, 0usize);
    let mut i = 0;
    while i <= ichr && at(se) != 0 {
        if i > 0 {
            se += 1;
            ss = se;
        }
        while at(se) != 0 && at(se) != b'\t' {
            se += 1;
        }
        i += 1;
    }
    if i <= ichr {
        return Err(());
    }
    Ok(Some((&line[ss..se], from, to)))
}

/// `bcf_sr_regions_init(file, 1, 0, 1, -2)` without an index.
fn parse_file(name: &str, text: &[u8]) -> Result<Regions> {
    let lower = name.to_ascii_lowercase();
    let is_bed = lower.ends_with(".bed") || lower.ends_with(".bed.gz");
    let (ichr, ifrom) = (0usize, 1usize);
    // -2: three columns if the first line has them, else two
    let mut ito: i64 = -2;
    if text.starts_with(b"##fileformat=VCF") {
        ito = 1;
    }
    let mut raw = Raw::default();
    let mut rest = text;
    let mut iline = 0usize;
    while !rest.is_empty() {
        let (mut line, next) = match memchr::memchr(b'\n', rest) {
            Some(p) => (&rest[..p], &rest[p + 1..]),
            None => (rest, &rest[rest.len()..]),
        };
        rest = next;
        if line.last() == Some(&b'\r') {
            line = &line[..line.len() - 1];
        }
        // hts_getline returns the length: an empty line ends the loop
        if line.is_empty() {
            break;
        }
        // a C string: a NUL ends the line
        let line = &line[..memchr::memchr(0, line).unwrap_or(line.len())];
        iline += 1;
        let mut r = parse_line(line, ichr, ifrom, ito.unsigned_abs() as usize);
        if r.is_err() {
            if ito < 0 {
                r = parse_line(line, ichr, ifrom, ifrom);
            }
            if r.is_err() {
                bail!(
                    "Could not parse {iline}-th line of file {name}, using the columns {},{}[,{}]",
                    ichr + 1,
                    ifrom + 1,
                    ito + 1
                );
            }
            ito = ifrom as i64;
        } else if ito < 0 {
            ito = ito.abs();
        }
        let Ok(Some((chr, mut from, to))) = r else { continue };
        if is_bed {
            from = from.wrapping_add(1);
        }
        raw.add(chr, from, to);
    }
    if raw.is_empty() {
        bail!("no targets in {name}");
    }
    Ok(raw.finish())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn regs(t: &Targets, chr: &str) -> Vec<(i64, i64)> {
        t.regions.get(chr.as_bytes()).cloned().unwrap_or_default()
    }

    #[test]
    fn lists_parse_as_htslib_parses_them() {
        let t = Targets::parse("chr1:5-10,chr1:8-20,chr2,{a:b}:3,chr3:7-,,chr1:30").unwrap();
        assert!(!t.exclude);
        assert_eq!(regs(&t, "chr1"), vec![(4, 19), (29, 29)]);
        assert_eq!(regs(&t, "chr2"), vec![(0, MAX_CSI_COOR - 1)]);
        assert_eq!(regs(&t, "a:b"), vec![(2, 2)]);
        // an open end is MAX_CSI_COOR-1, stored 0-based like any other end
        assert_eq!(regs(&t, "chr3"), vec![(6, MAX_CSI_COOR - 2)]);
        let t = Targets::parse("^chr1:1.5k-2e3").unwrap();
        assert!(t.exclude);
        assert_eq!(regs(&t, "chr1"), vec![(1499, 1999)]);
        // reversed targets are skipped
        assert!(regs(&Targets::parse("chr1:10-5").unwrap(), "chr1").is_empty());
        for bad in ["chr1:", "chr1:x", "chr1:5-x", "chr1:5x", "{chr1:5", "{a}b"] {
            assert!(Targets::parse(bad).is_err(), "{bad}");
        }
        // an empty list is no targets at all
        assert!(Targets::parse("").unwrap().regions.is_empty());
    }

    #[test]
    fn files_parse_as_htslib_parses_them() {
        let r = parse_file("t.txt", b"chr1\t5\t10\nchr1\t20\t30\n").unwrap();
        assert_eq!(r[b"chr1".as_slice()], vec![(4, 9), (19, 29)]);
        // two columns when the first line has two
        let r = parse_file("t.txt", b"chr1\t5\nchr2\t7\n").unwrap();
        assert_eq!(r[b"chr2".as_slice()], vec![(6, 6)]);
        // BED starts are 0-based
        let r = parse_file("t.BED", b"chr1\t5\t10\n").unwrap();
        assert_eq!(r[b"chr1".as_slice()], vec![(5, 9)]);
        // a comment first fixes three columns, so a two-column file fails
        assert!(parse_file("t.txt", b"#CHROM\tPOS\nchr1\t5\n").is_err());
        // an empty line ends the file
        let r = parse_file("t.txt", b"chr1\t5\t6\n\nchr2\t1\t2\n").unwrap();
        assert!(!r.contains_key(b"chr2".as_slice()));
        // CRLF line ends
        let r = parse_file("t.txt", b"chr1\t5\t6\r\n").unwrap();
        assert_eq!(r[b"chr1".as_slice()], vec![(4, 5)]);
        assert!(parse_file("t.txt", b"#only\n").is_err());
        assert!(parse_file("t.txt", b"chr1\n").is_err());
        // -1 -1 is a whole chromosome
        let r = parse_file("t.txt", b"chr1\t-1\t-1\n").unwrap();
        assert_eq!(r[b"chr1".as_slice()], vec![(0, MAX_CSI_COOR - 1)]);
    }

    #[test]
    fn decimals_parse_as_hts_parse_decimal() {
        assert_eq!(parse_decimal(b"12"), (12, Some(2)));
        assert_eq!(parse_decimal(b" -3x"), (-3, Some(3)));
        assert_eq!(parse_decimal(b"1.5k"), (1500, Some(4)));
        assert_eq!(parse_decimal(b"2.75"), (2, Some(4)));
        assert_eq!(parse_decimal(b"1e3,"), (1000, Some(3)));
        assert_eq!(parse_decimal(b"5M"), (5_000_000, Some(2)));
        assert_eq!(parse_decimal(b"x").1, None);
        assert_eq!(parse_decimal(b"").1, None);
        assert_eq!(parse_decimal(b"-").1, None);
    }

    #[test]
    fn overlap_words_and_numbers() {
        assert_eq!(Overlap::parse("RECORD").unwrap(), Overlap::Record);
        assert_eq!(Overlap::parse("2").unwrap(), Overlap::Variant);
        assert!(Overlap::parse("3").is_err());
        assert!(Overlap::parse(" 0").is_err());
    }
}
