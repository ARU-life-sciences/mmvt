//! Normalising records against the reference: left-aligning and trimming
//! indels and checking REF, as `bcftools norm -f REF` does (bcftools 1.24,
//! htslib 1.24), so the output matches it byte for byte.
//!
//! The code follows bcftools' `realign()` and `realign_left()` step by step
//! (vcfnorm.c), with htslib's `faidx` clipping, its variant-type rules
//! (`bcf_set_variant_type`, for breakends) and its record length
//! (`get_rlen`, from END, SVLEN and FORMAT/LEN). Their quirks are kept, for
//! example: bases padded in from a soft-masked reference stay lowercase;
//! `<DEL>` alleles are realigned by expanding REF over the deleted bases,
//! and `<DUP>` by SVLEN; a REF-only record keeps only the first base of REF.
//! DESIGN.md lists them.
//!
//! It works on VCF text lines, so records from [`crate::Record`] and lines
//! read from a file go through the same code. Only CHROM, POS, REF, ALT
//! and INFO/END change; every other byte is copied.

use anyhow::{Context, Result, anyhow, bail};
use mmft::{Entry, Fetcher, Indexed};
use std::sync::Arc;

/// What the normaliser needs from the header: which of END, SVLEN (INFO)
/// and LEN (FORMAT) are integers, as htslib only reads them then.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Facts {
    pub end_int: bool,
    pub svlen_int: bool,
    pub len_fmt_int: bool,
}

impl Facts {
    /// The facts of a VCF header given as text (the `##` lines; the rest is
    /// ignored).
    pub fn from_header(text: &[u8]) -> Facts {
        let mut f = Facts::default();
        for line in text.split(|&b| b == b'\n') {
            let (info, rest) = if let Some(r) = line.strip_prefix(b"##INFO=<") {
                (true, r)
            } else if let Some(r) = line.strip_prefix(b"##FORMAT=<") {
                (false, r)
            } else {
                continue;
            };
            let (mut id, mut ty) = (None, None);
            for (k, v) in struct_fields(rest) {
                match k {
                    b"ID" if id.is_none() => id = Some(v),
                    b"Type" if ty.is_none() => ty = Some(v),
                    _ => {}
                }
            }
            let int = ty == Some(&b"Integer"[..]);
            match (info, id) {
                (true, Some(b"END")) => f.end_int = int,
                (true, Some(b"SVLEN")) => f.svlen_int = int,
                (false, Some(b"LEN")) => f.len_fmt_int = int,
                _ => {}
            }
        }
        f
    }
}

/// The `key=value` pairs of a structured meta line, after its `<`; quoted
/// values may hold commas and escaped quotes.
fn struct_fields(s: &[u8]) -> Vec<(&[u8], &[u8])> {
    let mut out = Vec::new();
    let mut i = 0;
    while i < s.len() && s[i] != b'>' {
        let k0 = i;
        while i < s.len() && s[i] != b'=' && s[i] != b',' && s[i] != b'>' {
            i += 1;
        }
        let key = &s[k0..i];
        if i >= s.len() || s[i] != b'=' {
            i += 1;
            continue;
        }
        i += 1;
        let v0 = i;
        if i < s.len() && s[i] == b'"' {
            i += 1;
            while i < s.len() && s[i] != b'"' {
                i += if s[i] == b'\\' { 2 } else { 1 };
            }
            i = (i + 1).min(s.len());
        } else {
            while i < s.len() && s[i] != b',' && s[i] != b'>' {
                i += 1;
            }
        }
        out.push((key, &s[v0..i]));
        if i < s.len() && s[i] == b',' {
            i += 1;
        }
    }
    out
}

/// What to do with a record whose REF does not match the reference, or
/// whose alleles hold other than ACGTN (`bcftools norm -c`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CheckRef {
    /// stop with an error (`-c e`, the default)
    Exit,
    /// warn and keep the record as it is (`-c w`), leave it out (`-c x`),
    /// or both (`-c wx`)
    Lenient { warn: bool, exclude: bool },
}

/// What happened to a line.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Outcome {
    /// write the line as it was
    Unchanged,
    /// write the new line, which is in the output buffer
    Changed,
    /// leave the line out (a bad REF under `-c x`)
    Excluded,
}

/// The outcome of one line and where it now starts (0-based).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Step {
    pub outcome: Outcome,
    pub pos0: i64,
}

/// Counts over the lines normalised.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Stats {
    /// lines seen
    pub total: u64,
    /// records realigned or trimmed (bcftools' "realigned" count)
    pub changed: u64,
    /// left out (`-c x`)
    pub excluded: u64,
    /// REF does not match the reference
    pub ref_mismatch: u64,
    /// REF or ALT with other than ACGTN
    pub non_acgtn: u64,
    /// an ALT equal to REF
    pub dup_allele: u64,
    /// breakends and symbolic alleles other than `<DEL...>`/`<DUP...>`
    /// (left as they are)
    pub symbolic: u64,
    /// records with a `*` allele (left as they are)
    pub spanning: u64,
    /// `<DEL>`/`<DUP>` records of unknown length (no END or SVLEN, or
    /// SVLEN=.), which bcftools 1.24 moves to the start of their sequence
    /// (and so does mmvt, to match it)
    pub unsized_sv: u64,
}

impl std::ops::AddAssign for Stats {
    fn add_assign(&mut self, o: Stats) {
        self.total += o.total;
        self.changed += o.changed;
        self.excluded += o.excluded;
        self.ref_mismatch += o.ref_mismatch;
        self.non_acgtn += o.non_acgtn;
        self.dup_allele += o.dup_allele;
        self.symbolic += o.symbolic;
        self.spanning += o.spanning;
        self.unsized_sv += o.unsized_sv;
    }
}

/// bcftools norm's `aln_win`: bases fetched at a time when an allele is
/// padded on the left.
const ALN_WIN: i64 = 100;

/// Normalises VCF lines against a reference; one per thread
/// ([`Normaliser::fork`]). See the [module docs](self).
pub struct Normaliser {
    idx: Arc<Indexed>,
    fetch: Fetcher,
    facts: Facts,
    check: CheckRef,
    /// the last CHROM looked up, and its entry
    last_chrom: Vec<u8>,
    last_entry: usize,
    als: Vec<Vec<u8>>,
    sym: Vec<bool>,
    refbuf: Vec<u8>,
    /// what the lines so far came to
    pub stats: Stats,
    /// warnings under `-c w`, for the caller to show (the first few)
    pub warnings: Vec<String>,
}

/// How many warnings of each run are kept in [`Normaliser::warnings`].
const KEEP_WARNINGS: usize = 20;

impl Normaliser {
    /// A normaliser over `reference` (opened with an index:
    /// [`Indexed::open_or_build`] builds one in memory if there is no
    /// `.fai`).
    pub fn new(reference: Arc<Indexed>, facts: Facts, check: CheckRef) -> Result<Normaliser> {
        let fetch = reference.fetcher()?;
        Ok(Normaliser {
            idx: reference,
            fetch,
            facts,
            check,
            last_chrom: Vec::new(),
            last_entry: usize::MAX,
            als: Vec::new(),
            sym: Vec::new(),
            refbuf: Vec::new(),
            stats: Stats::default(),
            warnings: Vec::new(),
        })
    }

    /// Another normaliser over the same reference and settings, for
    /// another thread (its stats start at zero).
    pub fn fork(&self) -> Result<Normaliser> {
        Normaliser::new(Arc::clone(&self.idx), self.facts, self.check)
    }

    /// The reference.
    pub fn reference(&self) -> &Arc<Indexed> {
        &self.idx
    }

    fn entry(&mut self, chrom: &[u8]) -> Result<usize> {
        if self.last_entry != usize::MAX && chrom == self.last_chrom.as_slice() {
            return Ok(self.last_entry);
        }
        let Some(i) = self.idx.fai.get(chrom) else {
            bail!("sequence '{}' is not in the reference", String::from_utf8_lossy(chrom));
        };
        self.last_chrom.clear();
        self.last_chrom.extend_from_slice(chrom);
        self.last_entry = i;
        Ok(i)
    }

    /// Normalises one data line (without its newline). If it changed, the
    /// new line is left in `out` (cleared first).
    pub fn line(&mut self, line: &[u8], out: &mut Vec<u8>) -> Result<Step> {
        let c = Cols::split(line)?;
        self.stats.total += 1;
        let pos1 = parse_i64(c.pos).ok_or_else(|| {
            anyhow!("{}: POS '{}' is not a number", String::from_utf8_lossy(c.chrom), String::from_utf8_lossy(c.pos))
        })?;
        let pos0 = pos1 - 1;
        let step = self.realign(&c, pos0, out).with_context(|| {
            format!("{}:{}", String::from_utf8_lossy(c.chrom), String::from_utf8_lossy(c.pos))
        })?;
        if step.outcome == Outcome::Excluded {
            self.stats.excluded += 1;
        }
        Ok(step)
    }

    /// A bad REF or ALT: an error, a warning or an exclusion, as `-c` says.
    fn bad(&mut self, c: &Cols, pos0: i64, what: String) -> Result<Step> {
        match self.check {
            CheckRef::Exit => Err(anyhow!("{what}; give -c w to warn and keep such records, or -c x to leave them out")),
            CheckRef::Lenient { warn, exclude } => {
                if warn && self.warnings.len() < KEEP_WARNINGS {
                    self.warnings.push(format!("{}:{}: {what}", String::from_utf8_lossy(c.chrom), pos0 + 1));
                }
                let outcome = if exclude { Outcome::Excluded } else { Outcome::Unchanged };
                Ok(Step { outcome, pos0 })
            }
        }
    }

    /// bcftools' `realign()`.
    fn realign(&mut self, c: &Cols, pos0: i64, out: &mut Vec<u8>) -> Result<Step> {
        let unchanged = Step { outcome: Outcome::Unchanged, pos0 };
        let ei = self.entry(c.chrom)?;
        let refa = c.refa;
        if refa.is_empty() {
            bail!("REF is empty");
        }
        // sanity check REF
        let e = &self.idx.fai.entries[ei];
        faidx(&mut self.fetch, e, pos0, pos0 + refa.len() as i64 - 1, &mut self.refbuf)?;
        seq_to_upper(&mut self.refbuf);
        replace_iupac(&mut self.refbuf);
        let mut nref = self.refbuf.len() as i64;
        if has_non_acgtn(refa) {
            self.stats.non_acgtn += 1;
            let what = format!(
                "REF {} holds other than A, C, G, T or N (the reference has {})",
                String::from_utf8_lossy(refa),
                String::from_utf8_lossy(&self.refbuf)
            );
            return self.bad(c, pos0, what);
        }
        if !self.refbuf.eq_ignore_ascii_case(refa) {
            self.stats.ref_mismatch += 1;
            let len = self.idx.fai.entries[ei].len;
            let what = if pos0 + refa.len() as i64 > len as i64 {
                format!(
                    "REF {} runs past the end of {} ({len} bp)",
                    String::from_utf8_lossy(refa),
                    String::from_utf8_lossy(c.chrom)
                )
            } else {
                format!(
                    "REF is {}, but the reference has {}",
                    String::from_utf8_lossy(refa),
                    String::from_utf8_lossy(&self.refbuf)
                )
            };
            return self.bad(c, pos0, what);
        }
        if c.alt == b"." {
            // a REF-only record: bcftools keeps the first base of REF
            if refa.len() > 1 {
                out.clear();
                c.put_line(out, pos0, &mut |o| o.extend_from_slice(&refa[..1]), None);
                return Ok(Step { outcome: Outcome::Changed, pos0 });
            }
            return Ok(unchanged);
        }
        // alleles: REF and the ALTs
        let n = 2 + memchr::memchr_iter(b',', c.alt).count();
        // breakends are left as they are
        let mut types = 0;
        for a in c.alt.split(|&b| b == b',') {
            types |= variant_type(refa, a);
        }
        if types == VCF_BND {
            self.stats.symbolic += 1;
            return Ok(unchanged);
        }
        // a copy of each allele for trimming
        while self.als.len() < n {
            self.als.push(Vec::new());
        }
        self.sym.clear();
        self.sym.resize(n, false);
        let mut symbolic_alts = true;
        let mut reflen = refa.len() as i64;
        let mut rlen: Option<i64> = None;
        for (i, a) in std::iter::once(refa).chain(c.alt.split(|&b| b == b',')).enumerate() {
            if a.is_empty() {
                bail!("an allele is empty");
            }
            if a[0] == b'<' {
                // symbolic: only <DEL...> and <DUP...> are realigned
                let sv_len: i64 = if a.starts_with(b"<DEL") {
                    -*rlen.get_or_insert_with(|| record_len(&self.facts, c, pos0))
                } else if a.starts_with(b"<DUP") {
                    svlen_one(&self.facts, c.info)
                } else {
                    0
                };
                if sv_len == 0 {
                    self.stats.symbolic += 1;
                    return Ok(unchanged);
                }
                self.als[i].clear();
                let e = &self.idx.fai.entries[ei];
                if sv_len < 0 {
                    // a deletion: REF is expanded over the deleted bases. The
                    // record's length is used, not SVLEN, as bcftools does,
                    // also for a <DUP> with a negative or missing SVLEN
                    let rl = *rlen.get_or_insert_with(|| record_len(&self.facts, c, pos0));
                    if nref < rl {
                        reflen = rl;
                        faidx(&mut self.fetch, e, pos0, pos0 + reflen - 1, &mut self.refbuf)?;
                        seq_to_upper(&mut self.refbuf);
                        replace_iupac(&mut self.refbuf);
                        nref = self.refbuf.len() as i64;
                        self.als[0].clear();
                        self.als[0].extend_from_slice(&self.refbuf);
                    }
                    let b0 = self.als[0][0];
                    self.als[i].push(b0);
                } else {
                    // a duplication: ALT is REF and the duplicated bases
                    faidx(&mut self.fetch, e, pos0, pos0 + sv_len, &mut self.refbuf)?;
                    seq_to_upper(&mut self.refbuf);
                    replace_iupac(&mut self.refbuf);
                    nref = self.refbuf.len() as i64;
                    self.als[i].extend_from_slice(&self.refbuf);
                }
                self.sym[i] = true;
                continue;
            }
            if i > 0 {
                symbolic_alts = false;
            }
            if a[0] == b'*' {
                self.stats.spanning += 1;
                return Ok(unchanged);
            }
            if has_non_acgtn(a) {
                self.stats.non_acgtn += 1;
                let what = format!("ALT {} holds other than A, C, G, T or N", String::from_utf8_lossy(a));
                return self.bad(c, pos0, what);
            }
            let al = &mut self.als[i];
            al.clear();
            al.extend_from_slice(a);
            seq_to_upper(al);
            if i > 0 && self.als[i].len() == self.als[0].len() && self.als[i].eq_ignore_ascii_case(&self.als[0]) {
                self.stats.dup_allele += 1;
                return match self.check {
                    CheckRef::Exit => Err(anyhow!("an ALT allele is the same as REF; give -c w to warn and keep such records")),
                    CheckRef::Lenient { warn, .. } => {
                        if warn && self.warnings.len() < KEEP_WARNINGS {
                            self.warnings.push(format!(
                                "{}:{}: an ALT allele is the same as REF",
                                String::from_utf8_lossy(c.chrom),
                                pos0 + 1
                            ));
                        }
                        Ok(unchanged)
                    }
                };
            }
        }
        // a symbolic allele of unknown length is now the same as REF: bcftools
        // trims both all the way to the start of the sequence (a bug, kept)
        if (1..n).any(|i| self.sym[i] && self.als[i].eq_ignore_ascii_case(&self.als[0])) {
            self.stats.unsized_sv += 1;
        }
        let e = &self.idx.fai.entries[ei];
        let new_pos = realign_left(&mut self.fetch, e, &mut self.als[..n], &mut self.refbuf, pos0)?;
        // have the alleles changed? A <DEL> expanded REF, which is trimmed
        // back, but the new REF length must cover the whole deletion
        let mut new_reflen = self.als[0].len() as i64;
        if symbolic_alts {
            self.als[0].truncate(1);
            new_reflen = *rlen.get_or_insert_with(|| record_len(&self.facts, c, pos0));
        }
        if new_pos == pos0 && refa.eq_ignore_ascii_case(&self.als[0]) {
            return Ok(unchanged);
        }
        let new_end = if (new_pos != pos0 || reflen != new_reflen) && self.facts.end_int {
            info_value(c.info, b"END")
                .filter(|v| memchr::memchr(b',', v).is_none())
                .map(|_| new_pos + new_reflen)
        } else {
            None
        };
        out.clear();
        let (als, sym) = (&self.als, &self.sym);
        let alts: Vec<&[u8]> = c.alt.split(|&b| b == b',').collect();
        c.put_line(
            out,
            new_pos,
            &mut |o| {
                for i in 0..n {
                    match i {
                        0 => {}
                        1 => o.push(b'\t'),
                        _ => o.push(b','),
                    }
                    o.extend_from_slice(if sym[i] { alts[i - 1] } else { &als[i] });
                }
            },
            new_end,
        );
        // as bcftools counts "realigned" (a REF-only record's REF trimmed
        // to one base is not)
        self.stats.changed += 1;
        Ok(Step { outcome: Outcome::Changed, pos0: new_pos })
    }
}

/// bcftools' `realign_left()`: trim identical bases from the right (padding
/// with reference bases on the left whenever an allele runs out), then from
/// the left. Returns the new 0-based position.
fn realign_left(fetch: &mut Fetcher, e: &Entry, als: &mut [Vec<u8>], refbuf: &mut Vec<u8>, pos0: i64) -> Result<i64> {
    let n = als.len();
    let mut new_pos = pos0;
    loop {
        // is the rightmost base identical in all alleles?
        let l0 = als[0].len();
        let last0 = als[0][l0 - 1].to_ascii_uppercase();
        let mut min_len = l0;
        let mut i = 1;
        while i < n {
            let a = &als[i];
            if a[a.len() - 1].to_ascii_uppercase() != last0 {
                break;
            }
            min_len = min_len.min(a.len());
            i += 1;
        }
        if i != n {
            break;
        }
        if min_len <= 1 && new_pos == 0 {
            break;
        }
        let mut pad = false;
        for a in als.iter_mut() {
            a.pop();
            pad |= a.is_empty();
        }
        if pad {
            // extend every allele to the left by ALN_WIN bases (fewer near
            // the start); the extra bases are trimmed from the left below
            let npad = new_pos.min(ALN_WIN);
            faidx(fetch, e, new_pos - npad, new_pos - 1, refbuf)?;
            replace_iupac(refbuf);
            let npad_u = npad as usize;
            if refbuf.len() < npad_u {
                bail!("the reference is shorter than its index says");
            }
            for a in als.iter_mut() {
                a.splice(0..0, refbuf[..npad_u].iter().copied());
            }
            new_pos -= npad;
        }
    }
    // trim from the left
    let mut ntrim = 0;
    loop {
        let mut min_len = als[0].len() - ntrim;
        let f0 = als[0][ntrim].to_ascii_uppercase();
        let mut i = 1;
        while i < n {
            let a = &als[i];
            if a[ntrim].to_ascii_uppercase() != f0 {
                break;
            }
            min_len = min_len.min(a.len() - ntrim);
            i += 1;
        }
        if i != n || min_len <= 1 {
            break;
        }
        ntrim += 1;
    }
    if ntrim > 0 {
        for a in als.iter_mut() {
            a.drain(..ntrim);
        }
        new_pos += ntrim as i64;
    }
    Ok(new_pos)
}

/// htslib's `faidx_fetch_seq64(fai, name, beg, end)`: bases `beg..=end`
/// (0-based), clipped to the sequence as htslib clips them.
fn faidx(fetch: &mut Fetcher, e: &Entry, mut beg: i64, mut end: i64, out: &mut Vec<u8>) -> Result<()> {
    out.clear();
    let len = e.len as i64;
    if end < beg {
        beg = end;
    }
    if beg < 0 {
        beg = 0;
    } else if len <= beg {
        beg = len;
    }
    if end < 0 {
        end = 0;
    } else if len <= end {
        end = len - 1;
    }
    if beg < end + 1 {
        fetch.fetch(e, beg as u64, (end + 1) as u64, out)?;
    }
    Ok(())
}

/// bcftools' `nt_to_upper` over a sequence (`seq_to_upper`): bytes from
/// `a` up lose 32 (C's `char` is signed, so bytes from 128 are kept).
fn seq_to_upper(s: &mut [u8]) {
    for c in s {
        if (97..128).contains(c) {
            *c -= 32;
        }
    }
}

/// bcftools 1.24's `iupac2first`: A, C, G, T and N (either case) as they
/// are, an IUPAC ambiguity code as the alphabetically first base it stands
/// for (case kept), anything else 0.
const fn iupac2first(c: u8) -> u8 {
    match c {
        b'A' | b'C' | b'G' | b'T' | b'N' | b'a' | b'c' | b'g' | b't' | b'n' => c,
        b'R' | b'W' | b'M' | b'D' | b'H' | b'V' => b'A',
        b'r' | b'w' | b'm' | b'd' | b'h' | b'v' => b'a',
        b'Y' | b'S' | b'B' => b'C',
        b'y' | b's' | b'b' => b'c',
        b'K' => b'G',
        b'k' => b'g',
        _ => 0,
    }
}

/// bcftools 1.24's `replace_iupac_codes`: ambiguity codes become their
/// first base (R is read as A); other bytes are kept. (bcftools 1.20 made
/// every byte but ACGTN an N.)
fn replace_iupac(s: &mut [u8]) {
    for c in s {
        let f = iupac2first(*c);
        if f != 0 {
            *c = f;
        }
    }
}

/// Anything but A, C, G, T and N, in either case.
fn has_non_acgtn(s: &[u8]) -> bool {
    s.iter().any(|&c| iupac2first(c) != c)
}

// htslib's variant types (vcf.h)
const VCF_REF: u32 = 0;
const VCF_SNP: u32 = 1;
const VCF_MNP: u32 = 2;
const VCF_INDEL: u32 = 4;
const VCF_OTHER: u32 = 8;
const VCF_BND: u32 = 16;
const VCF_OVERLAP: u32 = 32;
const VCF_INS: u32 = 64;
const VCF_DEL: u32 = 128;

/// htslib 1.24's `bcf_set_variant_type`: the type of ALT `a` against REF
/// `r`. Only whether every ALT is a breakend is used here.
fn variant_type(r: &[u8], a: &[u8]) -> u32 {
    let g = |s: &[u8], i: usize| s.get(i).copied().unwrap_or(0);
    let up = |c: u8| c.to_ascii_uppercase();
    if g(a, 0) == b'*' && g(a, 1) == 0 {
        return VCF_OVERLAP;
    }
    if g(r, 1) == 0 && g(a, 1) == 0 {
        if g(a, 0) == b'.' || g(r, 0) == g(a, 0) || g(a, 0) == b'X' {
            return VCF_REF;
        }
        return VCF_SNP;
    }
    if g(a, 0) == b'<' {
        if (g(a, 1) == b'X' || g(a, 1) == b'*') && g(a, 2) == b'>' {
            return VCF_REF;
        }
        if &a[1..] == b"NON_REF>" {
            return VCF_REF;
        }
        return VCF_OTHER;
    }
    if g(a, 0) == b']' || g(a, 0) == b'[' {
        return VCF_BND;
    }
    let (mut ri, mut ai) = (0, 0);
    while g(r, ri) != 0 && g(a, ai) != 0 && up(g(r, ri)) == up(g(a, ai)) {
        ri += 1;
        ai += 1;
    }
    if g(a, ai) != 0 && g(r, ri) == 0 {
        let last = a[a.len() - 1];
        return if last == b']' || last == b'[' { VCF_BND } else { VCF_INDEL | VCF_INS };
    } else if g(r, ri) != 0 && g(a, ai) == 0 {
        return VCF_INDEL | VCF_DEL;
    } else if g(r, ri) == 0 && g(a, ai) == 0 {
        return VCF_REF;
    }
    let (mut re, mut ae) = (r.len() - 1, a.len() - 1);
    if a[ae] == b']' || a[ae] == b'[' {
        return VCF_BND;
    }
    while re > ri && ae > ai && up(r[re]) == up(a[ae]) {
        re -= 1;
        ae -= 1;
    }
    if ae == ai {
        if re == ri {
            return VCF_SNP;
        }
        return if up(r[re]) == up(a[ae]) { VCF_INDEL | VCF_DEL } else { VCF_OTHER };
    } else if re == ri {
        return if up(r[re]) == up(a[ae]) { VCF_INDEL | VCF_INS } else { VCF_OTHER };
    }
    if re - ri == ae - ai { VCF_MNP } else { VCF_OTHER }
}

/// htslib's `svlen_on_ref_for_vcf_alt`: a `<DEL>`, `<DUP>`, `<CNV>` or
/// `<INV>` allele (or `<DEL:...>` and so on), whose SVLEN says how much of
/// the reference it covers.
fn svlen_on_ref(a: &[u8]) -> bool {
    a.len() >= 5
        && a[0] == b'<'
        && (a[4] == b'>' || a[4] == b':')
        && matches!(&a[..4], b"<CNV" | b"<DEL" | b"<DUP" | b"<INV")
        && a[a.len() - 1] == b'>'
}

/// htslib 1.24's `get_rlen`: how much of the reference the record covers,
/// from REF, INFO/END, INFO/SVLEN (for `<DEL>`-like alleles) and FORMAT/LEN
/// (for gVCF `<*>` alleles), whichever reaches furthest.
fn record_len(f: &Facts, c: &Cols, pos0: i64) -> i64 {
    let len_ref = c.refa.len() as i64;
    let alts: Vec<&[u8]> = if c.alt == b"." { Vec::new() } else { c.alt.split(|&b| b == b',').collect() };
    let n_allele = alts.len() + 1;
    // which alleles take SVLEN, in htslib's bit array (whose lookup below
    // is one bit off for the 8th allele and on; kept as it is)
    let mut svlenals = vec![0u8; 2 + n_allele / 8];
    let (mut use_svlen, mut gvcf) = (false, false);
    for (k, a) in alts.iter().enumerate() {
        let i = k + 1;
        if a.first() != Some(&b'<') {
            continue;
        }
        if svlen_on_ref(a) {
            svlenals[i >> 3] |= 1 << (i & 7);
            use_svlen = true;
        } else if *a == b"<*>" || *a == b"<NON_REF>" {
            gvcf = true;
        }
    }
    let end = if f.end_int {
        info_value(c.info, b"END").and_then(|v| parse_i64(v.split(|&b| b == b',').next().unwrap_or(b""))).unwrap_or(0)
    } else {
        0
    };
    let mut len = 0i64;
    if use_svlen
        && f.svlen_int
        && let Some(v) = info_value(c.info, b"SVLEN")
    {
        for (i, x) in v.split(|&b| b == b',').enumerate() {
            if i + 1 >= n_allele {
                break;
            }
            if svlenals[i >> 3] & (1 << ((i + 1) & 7)) == 0 {
                continue;
            }
            let t = parse_i64(x).unwrap_or(0).abs();
            len = len.max(t);
        }
    }
    if len == 0 && end != 0 {
        len = if end > pos0 { end - pos0 - 1 } else { 0 };
    }
    let end_svlen = pos0 + len + 1;
    let mut flen = 0i64;
    if gvcf && f.len_fmt_int {
        flen = fmt_len_max(c.rest);
    }
    if flen == 0 && end != 0 {
        flen = if end > pos0 { end - pos0 } else { 0 };
    }
    let end_fmtlen = pos0 + flen;
    let hpos = end.max(end_svlen).max(end_fmtlen);
    (hpos - pos0).max(len_ref)
}

/// `bcf_get_info_int32("SVLEN")` when it gives exactly one value: that
/// value (a missing one is htslib's `bcf_int32_missing`), else 0.
fn svlen_one(f: &Facts, info: &[u8]) -> i64 {
    if !f.svlen_int {
        return 0;
    }
    match info_value(info, b"SVLEN") {
        Some(v) if memchr::memchr(b',', v).is_none() => parse_i64(v).unwrap_or(i32::MIN as i64),
        _ => 0,
    }
}

/// The largest FORMAT/LEN value over the samples (0 if none).
fn fmt_len_max(rest: &[u8]) -> i64 {
    let Some(rest) = rest.strip_prefix(b"\t") else { return 0 };
    let mut cols = rest.split(|&b| b == b'\t');
    let Some(k) = cols.next().and_then(|f| f.split(|&b| b == b':').position(|x| x == b"LEN")) else {
        return 0;
    };
    let mut m = 0;
    for s in cols {
        if let Some(v) = s.split(|&b| b == b':').nth(k) {
            for x in v.split(|&b| b == b',') {
                if let Some(t) = parse_i64(x) {
                    m = m.max(t);
                }
            }
        }
    }
    m
}

/// The value of INFO field `key` (None if absent, or a flag).
fn info_value<'a>(info: &'a [u8], key: &[u8]) -> Option<&'a [u8]> {
    if info == b"." {
        return None;
    }
    for f in info.split(|&b| b == b';') {
        if let Some(v) = f.strip_prefix(key).and_then(|r| r.strip_prefix(b"=")) {
            return Some(v);
        }
    }
    None
}

/// An integer as htslib reads one; None for `.` or anything else.
fn parse_i64(s: &[u8]) -> Option<i64> {
    let (neg, d) = match s.first() {
        Some(b'-') => (true, &s[1..]),
        Some(b'+') => (false, &s[1..]),
        _ => (false, s),
    };
    if d.is_empty() || d.len() > 18 || !d.iter().all(u8::is_ascii_digit) {
        return None;
    }
    let v = d.iter().fold(0i64, |a, &c| a * 10 + (c - b'0') as i64);
    Some(if neg { -v } else { v })
}

/// The columns of a VCF data line.
struct Cols<'a> {
    chrom: &'a [u8],
    pos: &'a [u8],
    id: &'a [u8],
    refa: &'a [u8],
    alt: &'a [u8],
    qual: &'a [u8],
    filter: &'a [u8],
    info: &'a [u8],
    /// FORMAT and the samples, with the tab before them (or empty)
    rest: &'a [u8],
}

impl<'a> Cols<'a> {
    fn split(line: &'a [u8]) -> Result<Cols<'a>> {
        let mut t = [0usize; 8];
        let mut it = memchr::memchr_iter(b'\t', line);
        for (k, slot) in t.iter_mut().enumerate() {
            match it.next() {
                Some(p) => *slot = p,
                None if k == 7 => {
                    *slot = line.len();
                }
                None => bail!("a VCF line has at least 8 tab-separated columns, this has {}", k + 1),
            }
        }
        Ok(Cols {
            chrom: &line[..t[0]],
            pos: &line[t[0] + 1..t[1]],
            id: &line[t[1] + 1..t[2]],
            refa: &line[t[2] + 1..t[3]],
            alt: &line[t[3] + 1..t[4]],
            qual: &line[t[4] + 1..t[5]],
            filter: &line[t[5] + 1..t[6]],
            info: &line[t[6] + 1..t[7]],
            rest: &line[t[7]..],
        })
    }

    /// The line with a new POS, REF and ALT columns (from `alleles`), and a
    /// new INFO/END value if given.
    fn put_line(&self, o: &mut Vec<u8>, pos0: i64, alleles: &mut dyn FnMut(&mut Vec<u8>), end: Option<i64>) {
        o.extend_from_slice(self.chrom);
        o.push(b'\t');
        crate::num::put_int(o, pos0 + 1);
        o.push(b'\t');
        o.extend_from_slice(self.id);
        o.push(b'\t');
        let a0 = o.len();
        alleles(o);
        if !o[a0..].contains(&b'\t') {
            // a REF-only record: its ALT column
            o.extend_from_slice(b"\t");
            o.extend_from_slice(self.alt);
        }
        o.push(b'\t');
        o.extend_from_slice(self.qual);
        o.push(b'\t');
        o.extend_from_slice(self.filter);
        o.push(b'\t');
        match end {
            None => o.extend_from_slice(self.info),
            Some(v) => {
                // the END value replaced where it stands
                for (i, f) in self.info.split(|&b| b == b';').enumerate() {
                    if i > 0 {
                        o.push(b';');
                    }
                    if f.starts_with(b"END=") {
                        o.extend_from_slice(b"END=");
                        crate::num::put_int(o, v);
                    } else {
                        o.extend_from_slice(f);
                    }
                }
            }
        }
        o.extend_from_slice(self.rest);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn variant_types_as_htslib() {
        assert_eq!(variant_type(b"A", b"G"), VCF_SNP);
        assert_eq!(variant_type(b"A", b"AT"), VCF_INDEL | VCF_INS);
        assert_eq!(variant_type(b"AT", b"A"), VCF_INDEL | VCF_DEL);
        assert_eq!(variant_type(b"AC", b"GT"), VCF_MNP);
        assert_eq!(variant_type(b"A", b"<DEL>"), VCF_OTHER);
        assert_eq!(variant_type(b"A", b"<NON_REF>"), VCF_REF);
        assert_eq!(variant_type(b"G", b"G]17:198982]"), VCF_BND);
        assert_eq!(variant_type(b"G", b"]13:123456]G"), VCF_BND);
        assert_eq!(variant_type(b"A", b"*"), VCF_OVERLAP);
    }

    #[test]
    fn header_facts() {
        let h = b"##fileformat=VCFv4.3\n\
            ##INFO=<ID=END,Number=1,Type=Integer,Description=\"x, \\\"y\\\"\">\n\
            ##INFO=<ID=SVLEN,Number=.,Type=String,Description=\"z\">\n\
            ##FORMAT=<ID=LEN,Number=1,Type=Integer,Description=\"l\">\n";
        assert_eq!(Facts::from_header(h), Facts { end_int: true, svlen_int: false, len_fmt_int: true });
    }

    #[test]
    fn struct_fields_with_quotes() {
        let f = struct_fields(br#"ID=X,Description="a, \"b\"",Type=Float>"#);
        assert_eq!(f[0], (&b"ID"[..], &b"X"[..]));
        assert_eq!(f[2], (&b"Type"[..], &b"Float"[..]));
    }

    #[test]
    fn integers_as_htslib_reads_them() {
        assert_eq!(parse_i64(b"12"), Some(12));
        assert_eq!(parse_i64(b"-3"), Some(-3));
        assert_eq!(parse_i64(b"."), None);
        assert_eq!(parse_i64(b""), None);
    }
}
