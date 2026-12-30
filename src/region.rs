//! Region queries: the records of an indexed BGZF VCF or BCF that lie in
//! some regions, picked as `bcftools view -r`/`-R` 1.25 picks them
//! (htslib's synced reader), in the order it writes them.
//!
//! ```no_run
//! use mmvt::region::{Overlap, Regions};
//! use mmvt::{Reader, ReaderOpts};
//!
//! let mut r = Reader::open("calls.vcf.gz", &ReaderOpts::default())?; // with calls.vcf.gz.tbi or .csi
//! r.query("chr1:10000-20000,chr2")?;
//! while let Some(rec) = r.next()? {
//!     println!("{}", rec.pos());
//! }
//! // the same, built in code, and only records whose POS is in a region
//! let mut q = Regions::new();
//! q.push("chr1", 10_000..=20_000);
//! q.push_contig("chr2");
//! r.query_regions(&q.with_overlap(Overlap::Pos))?;
//! # Ok::<(), anyhow::Error>(())
//! ```
//!
//! What htslib does, and so what this does:
//!
//! - Regions are 1-based and inclusive (`chr1:100-200`); `chr1:100` is one
//!   base, `chr1:100-` runs to the end, `chr1` is the whole sequence and
//!   `{chr:1}:5` names a sequence with a colon. Numbers take `k`, `m`, `g`
//!   and decimals (`1.5k`); a comma ends a region (`chr1:1,000` is position
//!   1 and a sequence named `000`).
//! - Each sequence's regions are sorted, and overlapping ones merged, then
//!   the sequences are read in the order they first appear in the list; a
//!   record is written once however many regions it overlaps.
//! - A record is in a region by [`Overlap`]: by default if any base it
//!   covers is (REF, or as far as INFO/END, a `<DEL>`'s SVLEN or a gVCF
//!   FORMAT/LEN reach). For VCF text the index's own reading of each line
//!   (tabix's, which counts SVLEN one base shorter than htslib's record
//!   length does) decides which records are looked at, as it does in
//!   htslib, so a `<DEL>` whose last deleted base is a region's first is
//!   left out of a VCF.gz and kept from a BCF, as by bcftools.
//! - A sequence missing from the index or header gives nothing; a region
//!   ending past htslib's limit (2^44) on a sequence with a single region,
//!   or ending before position 0, stops the query with an error after the
//!   records found before it, as bcftools stops.
//!
//! `docs/regions.md` has the details and the checks against bcftools.

use crate::bcf::{BcfHeader, BcfReader, BcfRecord, Encoder};
use crate::index::{Index, NoChunks};
use crate::text::VcfText;
use anyhow::{Context, Result, anyhow, bail};
use mmft::io::bgzf::{RandomReader, split_virtual, virtual_offset};
use std::collections::{HashMap, VecDeque};
use std::fs::File;
use std::io::{self, Read, Seek, SeekFrom};
use std::ops::RangeInclusive;
use std::path::{Path, PathBuf};
use std::sync::mpsc::{Receiver, sync_channel};
use std::sync::{Arc, Mutex};
use std::thread::JoinHandle;

/// htslib's `MAX_CSI_COOR`: a region ending at or past it (0-based) on a
/// sequence with one region cannot be looked up.
const MAX_CSI_COOR: i64 = (1 << 44) - 1;

/// BGZF blocks read as one piece of work (at most 1 MiB of data).
const BLOCKS_PER_JOB: usize = 16;

/// When a record is in a region (bcftools' `--regions-overlap`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Overlap {
    /// its POS is in the region (`pos`, `0`)
    Pos,
    /// any base it covers is (`record`, `1`; the default): from POS to the
    /// end of REF, or as far as INFO/END, a `<DEL>`-like allele's SVLEN or
    /// a gVCF FORMAT/LEN reach
    #[default]
    Record,
    /// the variant is: the same span less the bases REF shares with every
    /// ALT at its start (`variant`, `2`), so an indel's anchor base does not
    /// count; a record with no ALT is never in by this test alone
    Variant,
}

impl Overlap {
    /// bcftools' reading of `--regions-overlap`: `pos`, `record`, `variant`
    /// (any case) or `0`, `1`, `2`.
    pub fn parse(s: &str) -> Option<Overlap> {
        if s.eq_ignore_ascii_case("pos") || s == "0" {
            Some(Overlap::Pos)
        } else if s.eq_ignore_ascii_case("record") || s == "1" {
            Some(Overlap::Record)
        } else if s.eq_ignore_ascii_case("variant") || s == "2" {
            Some(Overlap::Variant)
        } else {
            None
        }
    }
}

impl std::str::FromStr for Overlap {
    type Err = anyhow::Error;
    fn from_str(s: &str) -> Result<Overlap> {
        Overlap::parse(s).ok_or_else(|| anyhow!("could not parse --regions-overlap {s}: give pos, record, variant, 0, 1 or 2"))
    }
}

/// One sequence's regions, as added: 0-based, inclusive.
#[derive(Clone, Debug)]
struct Seq {
    name: Vec<u8>,
    regs: Vec<(i64, i64)>,
}

/// A list of regions to read (`bcftools view -r` or `-R`), and how a
/// record has to overlap them ([`Overlap`]). Coordinates are 1-based and
/// inclusive, as in `chr1:100-200`.
#[derive(Clone, Debug, Default)]
pub struct Regions {
    seqs: Vec<Seq>,
    ids: HashMap<Vec<u8>, usize>,
    overlap: Overlap,
    /// read from a tabix-indexed regions file: kept in file order, a
    /// region merged into the one before when they overlap or touch, a new
    /// block of lines a new sequence (htslib's other path)
    presorted: bool,
    /// a line of an indexed regions file htslib cannot read stops the
    /// query there: after this many sequences, with this message
    fail: Option<(usize, String)>,
    /// how much of a VCF line htslib parses (its `max_unpack`: 1 the
    /// fixed columns, 2 FILTER, 4 INFO, 8 FORMAT; 0 all), which decides
    /// whether INFO/END and FORMAT/LEN count in the record's length
    unpack: u8,
}

impl Regions {
    /// No regions yet (add them with [`Regions::push`]).
    pub fn new() -> Regions {
        Regions::default()
    }

    /// Reads a list as `bcftools view -r` does: comma-separated `CHR`,
    /// `CHR:POS`, `CHR:BEG-END` or `CHR:BEG-`, a name in braces (`{a:b}`)
    /// if it has a colon. Positions are read as htslib reads them
    /// (`1.5k` is 1500, leading spaces are passed over). An empty list is
    /// an error (bcftools 1.25 crashes on one).
    pub fn parse(list: &str) -> Result<Regions> {
        let mut r = Regions::new();
        let b = list.as_bytes();
        let b = &b[..memchr::memchr(0, b).unwrap_or(b.len())];
        let at = |i: usize| b.get(i).copied().unwrap_or(0);
        let bad = || anyhow!("could not parse the region(s): {list}");
        let mut ep = 0usize;
        loop {
            // the sequence's name
            let sp = ep;
            let name: &[u8] = if at(ep) == b'{' {
                while at(ep) != 0 && at(ep) != b'}' {
                    ep += 1;
                }
                if at(ep) == 0 {
                    bail!("could not parse the region, mismatching braces in: \"{list}\"");
                }
                ep += 1;
                &b[sp + 1..ep - 1]
            } else {
                while at(ep) != 0 && at(ep) != b',' && at(ep) != b':' {
                    ep += 1;
                }
                &b[sp..ep]
            };
            if at(ep) == b':' {
                let sp = ep + 1;
                let (from, e) = parse_decimal(b, sp);
                if e == sp {
                    return Err(bad());
                }
                ep = e;
                if at(ep) == 0 || at(ep) == b',' {
                    r.add(name, from, from);
                    continue;
                }
                if at(ep) != b'-' {
                    return Err(bad());
                }
                let sp = ep + 1;
                let (to, e) = parse_decimal(b, sp);
                ep = e;
                if at(ep) != 0 && at(ep) != b',' {
                    return Err(bad());
                }
                let to = if e == sp { MAX_CSI_COOR - 1 } else { to };
                r.add(name, from, to);
                if at(ep) == 0 {
                    break;
                }
            } else if at(ep) == 0 || at(ep) == b',' {
                if !name.is_empty() {
                    r.add(name, -1, -1);
                }
                if at(ep) == 0 {
                    break;
                }
                ep += 1;
            } else {
                return Err(bad());
            }
        }
        if r.seqs.is_empty() {
            bail!("no regions in {list:?}");
        }
        Ok(r)
    }

    /// Reads a regions file as `bcftools view -R` does: tab-separated
    /// `CHR BEG END` lines (1-based, inclusive; 0-based starts if the name
    /// ends in `.bed` or `.bed.gz`), or `CHR POS` lines, or a VCF (CHROM
    /// and POS); plain, gzip or BGZF. `#` lines are passed over and an
    /// empty line ends the list. A file with a tabix index is read through
    /// it as htslib does: its columns from the index, in file order, a
    /// region merged into the one before when they overlap or touch.
    pub fn from_file(path: impl AsRef<Path>) -> Result<Regions> {
        let path = path.as_ref();
        let what = path.display();
        let (mut src, _) = mmft::io::input::open(path, 1)
            .map_err(|e| crate::text::open_error(e, path, format!("could not open the regions file {what}")))?;
        let mut data = Vec::new();
        src.read_to_end(&mut data).with_context(|| format!("could not read the regions file {what}"))?;
        if let Some(ix) = Index::find(path, true)
            && let Ok(index) = Index::load(&ix)
            && let Some(conf) = index.tabix_conf()
        {
            return Ok(Regions::from_indexed(path, &data, &index, conf.clone()));
        }
        let name = path.as_os_str().to_string_lossy().to_ascii_lowercase();
        let is_bed = name.ends_with(".bed") || name.ends_with(".bed.gz");
        let (ichr, ifrom) = (0usize, 1i64);
        let mut ito: i64 = if data.starts_with(b"##fileformat=VCF") { 1 } else { -2 };
        let mut r = Regions::new();
        for (n, line) in getlines(&data).enumerate() {
            let mut ret = parse_line(line, ichr, ifrom, ito.abs());
            if ret.is_err() {
                if ito < 0 {
                    ret = parse_line(line, ichr, ifrom, ifrom);
                }
                if ret.is_err() {
                    bail!(
                        "could not parse line {} of the regions file {what}, using the columns {},{}[,{}]",
                        n + 1,
                        ichr + 1,
                        ifrom + 1,
                        ito + 1
                    );
                }
                ito = ifrom;
            } else if ito < 0 {
                ito = ito.abs();
            }
            if let Ok(Some((chr, from, to))) = ret {
                r.add(chr, if is_bed { from.wrapping_add(1) } else { from }, to);
            }
        }
        if r.seqs.is_empty() {
            bail!("no regions in the regions file {what}");
        }
        Ok(r)
    }

    /// htslib's reading of a regions file through its tabix index.
    fn from_indexed(path: &Path, data: &[u8], index: &Index, conf: crate::index::TabixConf) -> Regions {
        let ichr = (conf.sc - 1).max(0) as usize;
        let ifrom = (conf.bc - 1) as i64;
        let ito = if conf.ec - 1 < 0 { ifrom } else { (conf.ec - 1) as i64 };
        let is_bed = conf.preset == crate::index::TabixConf::UCSC;
        let mut r = Regions { presorted: true, ..Regions::default() };
        let lines = getlines_all(data).skip(conf.line_skip.max(0) as usize);
        let meta = conf.meta_char as u8;
        for line in lines {
            if line.is_empty() || line[0] == meta {
                continue;
            }
            let parsed = match parse_line(line, ichr, ifrom, ito) {
                Ok(None) => continue,
                Ok(Some(p)) => Some(p),
                Err(()) => None,
            };
            let Some((chr, from, to)) = parsed.filter(|p| index.tid(p.0).is_some()) else {
                let msg = match parsed {
                    None => format!(
                        "could not parse the regions file {}, using the columns {},{},{}",
                        path.display(),
                        ichr + 1,
                        ifrom + 1,
                        ito + 1
                    ),
                    Some(p) => format!(
                        "broken tabix index? The sequence \"{}\" is not in the index of {}",
                        String::from_utf8_lossy(p.0),
                        path.display()
                    ),
                };
                r.fail = Some((r.seqs.len().saturating_sub(1), msg));
                break;
            };
            let from = if is_bed { from.wrapping_add(1) } else { from };
            if r.seqs.last().is_none_or(|s| s.name != chr) {
                r.seqs.push(Seq { name: chr.to_vec(), regs: Vec::new() });
            }
            let regs = &mut r.seqs.last_mut().unwrap().regs;
            match regs.last_mut() {
                Some(last) if last.1 >= from.wrapping_sub(2) && last.0 <= from.wrapping_sub(1) => {
                    if last.1 < to.wrapping_sub(1) {
                        last.1 = to.wrapping_sub(1);
                    }
                }
                _ => regs.push((from.wrapping_sub(1), to.wrapping_sub(1))),
            }
        }
        r
    }

    /// Adds positions `range` (1-based, inclusive) of sequence `chrom`.
    pub fn push(&mut self, chrom: &str, range: RangeInclusive<u64>) {
        let c = |v: u64| v.min(i64::MAX as u64) as i64;
        let (start, end) = (c(*range.start()), c(*range.end()));
        // htslib's (-1, -1) means the whole sequence; 0..=0 stays empty
        self.add_raw(chrom.as_bytes(), start - 1, end - 1);
    }

    /// Adds the whole of sequence `chrom`.
    pub fn push_contig(&mut self, chrom: &str) {
        self.add(chrom.as_bytes(), -1, -1);
    }

    /// How a record must overlap a region to be read ([`Overlap::Record`]
    /// unless set).
    pub fn with_overlap(mut self, overlap: Overlap) -> Regions {
        self.overlap = overlap;
        self
    }

    /// Sets how a record must overlap a region to be read.
    pub fn set_overlap(&mut self, overlap: Overlap) {
        self.overlap = overlap;
    }

    /// How a record must overlap a region to be read.
    pub fn overlap(&self) -> Overlap {
        self.overlap
    }

    /// Whether there are no regions.
    pub fn is_empty(&self) -> bool {
        self.seqs.is_empty()
    }

    /// How much of a VCF line htslib parses before the record is tested
    /// (its `max_unpack`: 1 the fixed columns, 2 FILTER, 4 INFO, 8 FORMAT,
    /// 0 all): `bcftools query` reads only what its format prints, so a
    /// record's INFO/END or FORMAT/LEN may not count in its length.
    pub(crate) fn set_unpack(&mut self, unpack: u8) {
        self.unpack = unpack;
    }

    /// The sequences read, in order (one step of the synced reader each).
    pub(crate) fn step_names(&self) -> Vec<Vec<u8>> {
        self.steps().into_iter().filter(|p| p.fail.is_none()).map(|p| p.name).collect()
    }

    /// htslib's `_regions_add`: 1-based inclusive in, (-1, -1) the whole
    /// sequence.
    fn add(&mut self, chr: &[u8], start: i64, end: i64) {
        if start == -1 && end == -1 {
            self.add_raw(chr, 0, MAX_CSI_COOR - 1);
        } else {
            self.add_raw(chr, start.wrapping_sub(1), end.wrapping_sub(1));
        }
    }

    /// Adds a 0-based inclusive region.
    fn add_raw(&mut self, chr: &[u8], start: i64, end: i64) {
        let i = match self.ids.get(chr) {
            Some(&i) => i,
            None => {
                self.ids.insert(chr.to_vec(), self.seqs.len());
                self.seqs.push(Seq { name: chr.to_vec(), regs: Vec::new() });
                self.seqs.len() - 1
            }
        };
        self.seqs[i].regs.push((start, end));
    }

    /// What is read, sequence by sequence: htslib sorts and merges each
    /// sequence's regions (`_regions_sort_and_merge`), passes over those
    /// marked to skip, and reads a sequence with more than one entry left
    /// (merged-away ones included) through its multi-region iterator.
    fn steps(&self) -> Vec<Plan> {
        let mut out = Vec::new();
        for (i, s) in self.seqs.iter().enumerate() {
            if let Some((n, msg)) = &self.fail
                && i == *n
            {
                out.push(Plan { fail: Some(msg.clone()), ..Plan::default() });
                return out;
            }
            let mut regs = s.regs.clone();
            if !self.presorted {
                regs.sort_unstable();
                merge(&mut regs);
            }
            let Some(first) = regs.iter().position(|r| r.0 <= r.1) else { continue };
            let ivs: Vec<(i64, i64)> = regs[first..].iter().filter(|r| r.0 <= r.1).copied().collect();
            out.push(Plan { name: s.name.clone(), multi: regs.len() - first >= 2, ivs, tid: None, fail: None });
        }
        if let Some((_, msg)) = &self.fail {
            out.push(Plan { fail: Some(msg.clone()), ..Plan::default() });
        }
        out
    }
}

/// htslib's `regions_merge` on sorted regions: one that starts at or
/// before the end of the one being built is merged into it and marked to
/// skip (start 1, end 0).
fn merge(regs: &mut [(i64, i64)]) {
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
}

/// One sequence to read: its regions (0-based, inclusive, sorted, apart),
/// whether htslib reads it with one iterator per region or one for all,
/// and its number in the index (or BCF header), if there.
#[derive(Clone, Debug, Default)]
struct Plan {
    name: Vec<u8>,
    ivs: Vec<(i64, i64)>,
    multi: bool,
    tid: Option<usize>,
    /// stop here with this error (a bad line of an indexed regions file)
    fail: Option<String>,
}

/// Whether a record starting at `pos` and covering `beg..=end` (by the
/// [`Overlap`] in use) is kept, as htslib's synced reader decides after
/// its iterator: for a sequence read with one region (`!multi`, `ivs`
/// then that region) its own test, which rejects POS 0 (pos -1) outright;
/// for one read with the multi-region iterator `multi_check_overlap`,
/// which rejects a record whose `beg` is at or before the end of the
/// region before (-1 for the first), so POS 0 only if its variant starts
/// later.
fn keep(ivs: &[(i64, i64)], multi: bool, pos: i64, beg: i64, end: i64) -> bool {
    if !multi {
        let (s, e) = ivs[0];
        return pos > -1 && end >= s && beg <= e;
    }
    let m = ivs.partition_point(|iv| iv.1 < pos);
    if m == ivs.len() {
        return false;
    }
    let prev_end = if m > 0 { ivs[m - 1].1 } else { -1 };
    if beg <= prev_end || end < ivs[m].0 {
        return false;
    }
    if beg <= ivs[m].1 {
        return true;
    }
    // forward_check_overlap
    let k = m + 1 + ivs[m + 1..].partition_point(|iv| beg > iv.1);
    k < ivs.len() && ivs[k].0 <= end && ivs[k].1 >= beg
}

/// The first region ending at or after `pos`.
fn first_ending_from(ivs: &[(i64, i64)], pos: i64) -> Option<usize> {
    let m = ivs.partition_point(|iv| iv.1 < pos);
    (m < ivs.len()).then_some(m)
}

/// htslib's `hts_parse_decimal` (no thousands separator) on `b` from `i`:
/// the number and where it stopped (`i` itself when there are no digits).
fn parse_decimal(b: &[u8], i: usize) -> (i64, usize) {
    let at = |k: usize| b.get(k).copied().unwrap_or(0);
    let mut s = i;
    while matches!(at(s), b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r') {
        s += 1;
    }
    let mut neg = false;
    if at(s) == b'+' || at(s) == b'-' {
        neg = at(s) == b'-';
        s += 1;
    }
    let (mut n, mut digits, mut decimals, mut e) = (0u64, 0u32, 0i32, 0i32);
    while at(s).is_ascii_digit() {
        digits += 1;
        n = n.wrapping_mul(10).wrapping_add((at(s) - b'0') as u64);
        s += 1;
    }
    if at(s) == b'.' {
        s += 1;
        while at(s).is_ascii_digit() {
            decimals += 1;
            digits += 1;
            n = n.wrapping_mul(10).wrapping_add((at(s) - b'0') as u64);
            s += 1;
        }
    }
    match at(s) {
        b'e' | b'E' => {
            s += 1;
            let mut eneg = false;
            if at(s) == b'+' || at(s) == b'-' {
                eneg = at(s) == b'-';
                s += 1;
            }
            while at(s).is_ascii_digit() {
                e = (e as u64).wrapping_mul(10).wrapping_add((at(s) - b'0') as u64) as i32;
                s += 1;
            }
            if eneg {
                e = e.wrapping_neg();
            }
        }
        b'k' | b'K' => {
            e += 3;
            s += 1;
        }
        b'm' | b'M' => {
            e += 6;
            s += 1;
        }
        b'g' | b'G' => {
            e += 9;
            s += 1;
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
    let end = if digits > 0 { s } else { i };
    let v = if neg { (n as i64).wrapping_neg() } else { n as i64 };
    (v, end)
}

/// The lines of a regions file as `hts_getline` gives them to htslib's
/// loop: a `\r` before the newline dropped, ending at the first empty line.
fn getlines(data: &[u8]) -> impl Iterator<Item = &[u8]> {
    getlines_all(data).take_while(|l| !l.is_empty())
}

/// Every line (a `\r` before the newline dropped), each cut at a NUL as C
/// reads it.
fn getlines_all(data: &[u8]) -> impl Iterator<Item = &[u8]> {
    let body = data.strip_suffix(b"\n").unwrap_or(data);
    let empty = data.is_empty();
    body.split(|&b| b == b'\n').filter(move |_| !empty).map(|l| {
        let l = l.strip_suffix(b"\r").unwrap_or(l);
        &l[..memchr::memchr(0, l).unwrap_or(l.len())]
    })
}

/// htslib's `_regions_parse_line` (columns 0-based): Err for a line it
/// cannot read, None for a `#` line, else the name and the two numbers.
#[allow(clippy::type_complexity)]
fn parse_line(line: &[u8], ichr: usize, ifrom: i64, ito: i64) -> std::result::Result<Option<(&[u8], i64, i64)>, ()> {
    if ifrom < 0 || ito < 0 {
        return Err(());
    }
    if line.first() == Some(&b'#') {
        return Ok(None);
    }
    let at = |k: usize| line.get(k).copied().unwrap_or(0);
    let (k, l) = if ifrom <= ito { (ifrom as usize, ito as usize) } else { (ito as usize, ifrom as usize) };
    let (mut se, mut ss) = (0usize, 0usize);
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
    let num = |ss: usize| -> std::result::Result<i64, ()> {
        let (v, t) = parse_decimal(line, ss);
        if t == ss || (at(t) != 0 && at(t) != b'\t') { Err(()) } else { Ok(v) }
    };
    let (from, to);
    if k == l {
        from = num(ss)?;
        to = from;
    } else {
        let first = num(ss)?;
        let mut i = k;
        while i < l && at(se) != 0 {
            se += 1;
            ss = se;
            while at(se) != 0 && at(se) != b'\t' {
                se += 1;
            }
            i += 1;
        }
        if i < l {
            return Err(());
        }
        let second = num(ss)?;
        if k == ifrom as usize {
            (from, to) = (first, second);
        } else {
            (from, to) = (second, first);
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
    Ok(Some((&line[ss..se.min(line.len())], from, to)))
}

/// C's `strtoll(s, &end, 0)`: leading space, a sign, `0x` hex or `0`
/// octal; the value (saturated) and the bytes taken (0: no number). Stops
/// at a NUL as C does.
fn strtoll0(b: &[u8]) -> (i64, usize) {
    let at = |k: usize| b.get(k).copied().unwrap_or(0);
    let mut s = 0;
    while matches!(at(s), b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r') {
        s += 1;
    }
    let mut neg = false;
    if at(s) == b'+' || at(s) == b'-' {
        neg = at(s) == b'-';
        s += 1;
    }
    let base: u32 = if at(s) == b'0' && (at(s + 1) == b'x' || at(s + 1) == b'X') && at(s + 2).is_ascii_hexdigit() {
        s += 2;
        16
    } else if at(s) == b'0' {
        8
    } else {
        10
    };
    let start = s;
    let mut v: i128 = 0;
    while let Some(d) = (at(s) as char).to_digit(base) {
        v = (v * base as i128 + d as i128).min(1 << 70);
        s += 1;
    }
    if s == start {
        return (0, 0);
    }
    let v = if neg { -v } else { v };
    (v.clamp(i64::MIN as i128, i64::MAX as i128) as i64, s)
}

/// C's `atoll`: base 10, leading space and a sign; 0 when there is no
/// number.
fn atoll(b: &[u8]) -> i64 {
    let at = |k: usize| b.get(k).copied().unwrap_or(0);
    let mut s = 0;
    while matches!(at(s), b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r') {
        s += 1;
    }
    let mut neg = false;
    if at(s) == b'+' || at(s) == b'-' {
        neg = at(s) == b'-';
        s += 1;
    }
    let mut v: i128 = 0;
    while at(s).is_ascii_digit() {
        v = (v * 10 + (at(s) - b'0') as i128).min(1 << 70);
        s += 1;
    }
    let v = if neg { -v } else { v };
    v.clamp(i64::MIN as i128, i64::MAX as i128) as i64
}

/// htslib's `svlen_on_ref_for_vcf_alt`: a `<DEL>`, `<DUP>`, `<CNV>` or
/// `<INV>` allele (or `<DEL:...>` and so on).
fn svlen_on_ref(a: &[u8]) -> bool {
    a.len() >= 5
        && a[0] == b'<'
        && (a[4] == b'>' || a[4] == b':')
        && matches!(&a[..4], b"<CNV" | b"<DEL" | b"<DUP" | b"<INV")
        && a[a.len() - 1] == b'>'
}

/// tabix's reading of a VCF line (`tbx_parse1`): the 0-based start and
/// the end (exclusive) the index holds for it, None if it cannot read it.
/// The end reaches as far as REF, INFO/END, the largest SVLEN of a
/// `<DEL>`-like allele (one base short of htslib's record length) or a
/// gVCF FORMAT/LEN.
fn tabix_extent(line: &[u8]) -> Option<(i64, i64)> {
    let sep = |b: u8| b == b'\t' || b == 0;
    let (mut beg, mut end) = (-1i64, -1i64);
    let mut have_chrom = false;
    let (mut alcnt, mut reflen, mut svlen, mut fmtlen) = (0usize, 0i64, 0i64, 0i64);
    let mut svals: Vec<bool> = Vec::new();
    let (mut use_svlen, mut getlen) = (false, false);
    let mut lenpos: Option<usize> = None;
    let mut b = 0usize;
    let mut id = 1usize;
    let n = line.len();
    for i in 0..=n {
        if i < n && !sep(line[i]) {
            continue;
        }
        let field = &line[b..i];
        match id {
            1 => have_chrom = true,
            2 => {
                // strtoll reads on past the field (a space-led field)
                let (v, took) = strtoll0(&line[b..]);
                if took == 0 {
                    return None;
                }
                beg = v.saturating_sub(1).max(0);
                end = end.max(1);
            }
            4 => {
                if !field.is_empty() {
                    end = beg + field.len() as i64;
                }
                alcnt += 1;
                reflen = field.len() as i64;
            }
            5 => {
                let mut rest = field;
                loop {
                    let t = memchr::memchr(b',', rest);
                    let a = &rest[..t.unwrap_or(rest.len())];
                    alcnt += 1;
                    if svals.len() < alcnt {
                        svals.resize(alcnt, false);
                    }
                    if svlen_on_ref(a) {
                        svals[alcnt - 1] = true;
                        use_svlen = true;
                    } else if a == b"<*>" || a == b"<NON_REF>" {
                        getlen = true;
                    }
                    match t {
                        Some(t) if alcnt < 65536 => rest = &rest[t + 1..],
                        _ => break,
                    }
                }
            }
            8 => {
                let find = |pat: &[u8]| memchr::memmem::find(field, pat);
                let s = match find(b"END=") {
                    Some(0) => Some(4),
                    Some(_) => find(b";END=").map(|p| p + 5),
                    None => None,
                };
                if let Some(p) = s
                    && field.get(p) != Some(&b'.')
                {
                    let (v, _) = strtoll0(&field[p..]);
                    // an END at or before POS is passed over (with a warning)
                    if v > beg {
                        end = v;
                    }
                }
                let mut s = match find(b"SVLEN=") {
                    Some(0) => Some(6),
                    Some(_) => find(b";SVLEN=").map(|p| p + 7),
                    None => None,
                };
                let mut d = 1;
                while let Some(p) = s
                    && d < alcnt
                {
                    // the next comma anywhere in INFO, as strchr finds it
                    let t = memchr::memchr(b',', &field[p..]);
                    let tmp = if use_svlen && svals.get(d).copied().unwrap_or(false) {
                        atoll(&field[p..]).saturating_abs()
                    } else {
                        1
                    };
                    svlen = svlen.max(tmp);
                    s = t.map(|t| p + t + 1);
                    d += 1;
                }
            }
            9 if getlen => {
                lenpos = field.split(|&c| c == b':').position(|k| k == b"LEN");
                if lenpos.is_none() {
                    break;
                }
            }
            _ if id > 9 && getlen => {
                if let Some(lp) = lenpos {
                    let mut s = field;
                    let mut tmp = 0;
                    for d in 0..=lp {
                        if d == lp {
                            tmp = atoll(s);
                            break;
                        }
                        match memchr::memchr(b':', s) {
                            Some(t) => s = &s[t + 1..],
                            None => break,
                        }
                    }
                    fmtlen = fmtlen.max(tmp);
                }
            }
            _ => {}
        }
        b = i + 1;
        id += 1;
    }
    let tmp = reflen.max(svlen).max(fmtlen);
    end = end.max(beg.saturating_add(tmp));
    if !have_chrom || beg < 0 || end < 0 {
        return None;
    }
    Some((beg, end))
}

/// The size of the BGZF block at compressed offset `coff` (header
/// included), None at the end of the file.
fn block_size(f: &mut File, coff: u64) -> Result<Option<u64>> {
    f.seek(SeekFrom::Start(coff))?;
    let mut h = [0u8; 12];
    let mut got = 0;
    while got < h.len() {
        match f.read(&mut h[got..]) {
            Ok(0) => break,
            Ok(k) => got += k,
            Err(e) if e.kind() == io::ErrorKind::Interrupted => {}
            Err(e) => return Err(e.into()),
        }
    }
    if got == 0 {
        return Ok(None);
    }
    if got < h.len() || h[0] != 0x1f || h[1] != 0x8b || h[2] != 8 || h[3] & 4 == 0 {
        bail!("no BGZF block at byte {coff}");
    }
    let xlen = u16::from_le_bytes([h[10], h[11]]) as usize;
    let mut x = vec![0u8; xlen];
    f.read_exact(&mut x).with_context(|| format!("a BGZF block header at byte {coff} is cut short"))?;
    let mut p = 0;
    while p + 4 <= xlen {
        let slen = u16::from_le_bytes([x[p + 2], x[p + 3]]) as usize;
        if x[p] == b'B' && x[p + 1] == b'C' && slen == 2 && p + 6 <= xlen {
            return Ok(Some(u16::from_le_bytes([x[p + 4], x[p + 5]]) as u64 + 1));
        }
        p += 4 + slen;
    }
    bail!("no BGZF block at byte {coff}")
}

/// An indexed BGZF VCF or BCF, ready for region queries: its header as
/// stored and as a dictionary, and its index.
pub(crate) struct IndexedFile {
    path: PathBuf,
    is_bcf: bool,
    header: Vec<u8>,
    hdr: BcfHeader,
    index: Arc<Index>,
    warnings: Vec<String>,
}

impl IndexedFile {
    /// Opens `path` as `bcf_sr_add_reader` does with regions set: it must
    /// be BGZF with an index (`.csi`, or `.tbi` for VCF, found as htslib
    /// looks for it), and an index older than the file is warned about.
    pub(crate) fn open(path: &Path) -> Result<IndexedFile> {
        if path.as_os_str() == "-" {
            bail!("failed to read from standard input: could not load index (regions need a file with an index)");
        }
        let what = path.display();
        let mut f = File::open(path).with_context(|| format!("cannot open {what}"))?;
        if !matches!(block_size(&mut f, 0), Ok(Some(_))) {
            bail!("failed to read from {what}: not compressed with bgzip (regions need BGZF and an index)");
        }
        let (is_bcf, header) = read_header(&mut f, path).with_context(|| format!("cannot read the header of {what}"))?;
        let ix = Index::find(path, !is_bcf).ok_or_else(|| {
            anyhow!(
                "failed to read from {what}: could not load index (no {}.csi{})",
                path.display(),
                if is_bcf { "" } else { " or .tbi" }
            )
        })?;
        let index = Index::load(&ix).with_context(|| format!("failed to read from {what}: could not load index"))?;
        if !is_bcf && index.names().is_none() {
            bail!("failed to read from {what}: could not load index ({} has no sequence names: a CSI made for BCF?)", ix.display());
        }
        let mut warnings = Vec::new();
        let secs = |p: &Path| {
            std::fs::metadata(p)
                .and_then(|m| m.modified())
                .ok()
                .and_then(|t| t.duration_since(std::time::UNIX_EPOCH).ok())
                .map(|d| d.as_secs())
        };
        if let (Some(i), Some(d)) = (secs(&ix), secs(path))
            && i < d
        {
            warnings.push(format!("the index file is older than the data file: {}", ix.display()));
        }
        let hdr = if is_bcf {
            BcfReader::from_reader(Box::new(io::Cursor::new(header.clone())), 1 << 16)?.header().clone()
        } else {
            let t = VcfText::from_reader(Box::new(io::Cursor::new(header.clone())), 1 << 16)?;
            BcfHeader::parse(&t.header())?
        };
        Ok(IndexedFile { path: path.to_path_buf(), is_bcf, header, hdr, index: Arc::new(index), warnings })
    }

    /// Whether the file is BCF.
    pub(crate) fn is_bcf(&self) -> bool {
        self.is_bcf
    }

    /// The header as stored: VCF text, or BCF's magic, length and text.
    pub(crate) fn header_bytes(&self) -> &[u8] {
        &self.header
    }

    /// What htslib warns about on opening it.
    pub(crate) fn warnings(&self) -> &[String] {
        &self.warnings
    }

    /// The header as a dictionary.
    pub(crate) fn bcf_header(&self) -> &BcfHeader {
        &self.hdr
    }

    /// The sequences the synced reader reads when no regions are given:
    /// the index's (`tbx_seqnames`) for VCF, the header's contigs for BCF
    /// (`bcf_hdr_seqnames`), in their order.
    pub(crate) fn seq_names(&self) -> Vec<Vec<u8>> {
        if self.is_bcf {
            (0..self.hdr.n_contigs()).filter_map(|i| self.hdr.contig_name(i).map(<[u8]>::to_vec)).collect()
        } else {
            self.index.names().map(<[Vec<u8>]>::to_vec).unwrap_or_default()
        }
    }

    /// The records in `regions`, decompressed on `threads` threads, in
    /// chunks of about `chunk` bytes.
    pub(crate) fn stream(&self, regions: &Regions, threads: usize, chunk: usize) -> Result<Stream> {
        let mut plan = regions.steps();
        for p in plan.iter_mut() {
            p.tid = if self.is_bcf { self.hdr.contig_id(&p.name) } else { self.index.tid(&p.name) };
        }
        let plan = Arc::new(plan);
        let prod = Producer {
            file: File::open(&self.path).with_context(|| format!("cannot open {}", self.path.display()))?,
            index: Arc::clone(&self.index),
            plan: Arc::clone(&plan),
            at: 0,
            ranges: VecDeque::new(),
            cur: None,
            step: 0,
            done: false,
        };
        let threads = threads.max(1);
        let src = if threads == 1 {
            Jobs::Inline(Box::new(prod), Box::new(RandomReader::open_unindexed(&self.path)?))
        } else {
            let readers =
                (0..threads).map(|_| RandomReader::open_unindexed(&self.path)).collect::<io::Result<Vec<_>>>()?;
            let (tx, rx) = sync_channel::<Result<Loaded>>(2 * threads);
            let mut prod = prod;
            let handle = std::thread::spawn(move || {
                let sink_tx = tx.clone();
                let r = crate::par::ordered_map(
                    readers,
                    || prod.next_job(),
                    |rr: &mut RandomReader, job: Job| load(rr, job),
                    |l| sink_tx.send(Ok(l)).map_err(|_| anyhow!("the reader went away")),
                );
                if let Err(e) = r {
                    let _ = tx.send(Err(e));
                }
            });
            Jobs::Threaded(Some(rx), Some(handle))
        };
        let kind = if self.is_bcf {
            Kind::Bcf
        } else {
            Kind::Vcf(Box::new(Encoder::new()))
        };
        Ok(Stream {
            filter: Filter {
                plan,
                overlap: regions.overlap,
                unpack: regions.unpack,
                hdr0: None,
                hdr: self.hdr.clone(),
                index: Arc::clone(&self.index),
                kind,
                carry: Vec::new(),
                out: Vec::new(),
                scratch: Vec::new(),
                path: self.path.clone(),
            },
            src,
            spare: Vec::new(),
            chunk: chunk.max(1 << 12),
            done: false,
            failed: Arc::new(Mutex::new(None)),
        })
    }
}

/// Reads the header from the start of a BGZF file: BCF's magic, length
/// and text, or VCF's lines up to the first not starting with `##`.
fn read_header(f: &mut File, path: &Path) -> Result<(bool, Vec<u8>)> {
    let mut rr = RandomReader::open_unindexed(path)?;
    let mut data = Vec::new();
    let mut coff = 0u64;
    let mut scan = 0usize;
    let mut eof = false;
    loop {
        if data.len() >= 3 && &data[..3] == b"BCF" {
            if data.len() >= 9 {
                let l = u32::from_le_bytes([data[5], data[6], data[7], data[8]]) as usize;
                if data.len() >= 9 + l {
                    data.truncate(9 + l);
                    return Ok((true, data));
                }
            }
        } else if data.len() >= 3 || eof {
            while let Some(i) = memchr::memchr(b'\n', &data[scan..]) {
                let line = &data[scan..scan + i + 1];
                if !line.starts_with(b"##") {
                    data.truncate(scan + i + 1);
                    return Ok((false, data));
                }
                scan += i + 1;
            }
        }
        if eof {
            if data.len() >= 3 && &data[..3] == b"BCF" {
                bail!("the BCF header is cut short");
            }
            return Ok((false, data));
        }
        match block_size(f, coff)? {
            Some(n) => {
                rr.read_virtual(virtual_offset(coff, 0), virtual_offset(coff + n, 0), &mut data)?;
                coff += n;
            }
            None => eof = true,
        }
    }
}

/// A piece of work: read `vbeg..vend` (virtual offsets) for plan step
/// `step`; `last` if it ends a run of chunks. Or stop with an error, as
/// bcftools stops when it cannot seek.
#[derive(Clone, Debug)]
enum Job {
    Data { step: usize, vbeg: u64, vend: u64, last: bool },
    Fail(String),
}

/// A job with its data read.
struct Loaded {
    job: Job,
    data: Vec<u8>,
}

fn load(rr: &mut RandomReader, job: Job) -> Result<Loaded> {
    load_into(rr, job, Vec::new())
}

/// [`load`] into `data`'s room (a buffer used before).
fn load_into(rr: &mut RandomReader, job: Job, mut data: Vec<u8>) -> Result<Loaded> {
    data.clear();
    if let Job::Data { vbeg, vend, .. } = job {
        rr.read_virtual(vbeg, vend, &mut data).context("cannot read the chunk the index gives (stale index?)")?;
    }
    Ok(Loaded { job, data })
}

/// Hands out the jobs: for each sequence in turn, the index's chunks for
/// its regions (htslib's `hts_itr_query`, one per region for the
/// multi-region iterator, merged), cut at BGZF blocks into jobs.
struct Producer {
    file: File,
    index: Arc<Index>,
    plan: Arc<Vec<Plan>>,
    at: usize,
    ranges: VecDeque<(u64, u64)>,
    cur: Option<(u64, u64)>,
    step: usize,
    done: bool,
}

impl Producer {
    fn next_job(&mut self) -> Result<Option<Job>> {
        loop {
            if self.done {
                return Ok(None);
            }
            if let Some((v, vend)) = self.cur {
                let (c0, _) = split_virtual(v);
                let (ce, _) = split_virtual(vend);
                let mut c = c0;
                let mut n = 0;
                while c < ce && n < BLOCKS_PER_JOB {
                    c += block_size(&mut self.file, c)?
                        .ok_or_else(|| anyhow!("the index points past the end of the file (stale index?)"))?;
                    n += 1;
                }
                if c > ce {
                    bail!("the index points inside a BGZF block (stale index?)");
                }
                let job = if c == ce || c == c0 {
                    self.cur = None;
                    Job::Data { step: self.step, vbeg: v, vend, last: true }
                } else {
                    let mid = virtual_offset(c, 0);
                    self.cur = Some((mid, vend));
                    Job::Data { step: self.step, vbeg: v, vend: mid, last: false }
                };
                return Ok(Some(job));
            }
            if let Some(r) = self.ranges.pop_front() {
                self.cur = Some(r);
                continue;
            }
            let Some(p) = self.plan.get(self.at) else {
                self.done = true;
                return Ok(None);
            };
            self.step = self.at;
            self.at += 1;
            if let Some(msg) = &p.fail {
                self.done = true;
                return Ok(Some(Job::Fail(msg.clone())));
            }
            // _reader_seek's checks, for a sequence read with one iterator
            if !p.multi {
                let (_, e) = p.ivs[0];
                if e >= MAX_CSI_COOR {
                    self.done = true;
                    return Ok(Some(Job::Fail(format!("the coordinate is out of csi index limit: {}", e + 1))));
                }
            }
            let Some(tid) = p.tid else { continue };
            let mut all = Vec::new();
            for &(s, e) in &p.ivs {
                match self.index.chunks(tid, s, e.saturating_add(1)) {
                    Ok(c) => all.extend(c),
                    Err(NoChunks::Bad) if !p.multi => {
                        self.done = true;
                        let name = String::from_utf8_lossy(&p.name);
                        return Ok(Some(Job::Fail(format!("could not seek: {name}:{}-{}", s + 1, e + 1))));
                    }
                    Err(NoChunks::Bad) => {}
                }
            }
            all.sort_unstable();
            let mut merged: Vec<(u64, u64)> = Vec::with_capacity(all.len());
            for (u, v) in all {
                match merged.last_mut() {
                    Some(last) if u <= last.1 => last.1 = last.1.max(v),
                    _ => merged.push((u, v)),
                }
            }
            self.ranges = merged.into_iter().filter(|r| r.0 < r.1).collect();
        }
    }
}

/// Where the jobs come from: worked through on this thread, or read ahead
/// on others.
enum Jobs {
    Inline(Box<Producer>, Box<RandomReader>),
    Threaded(Option<Receiver<Result<Loaded>>>, Option<JoinHandle<()>>),
}

impl Jobs {
    /// The next job's bytes (read into `spare` on one thread).
    fn next(&mut self, spare: Vec<u8>) -> Result<Option<Loaded>> {
        match self {
            Jobs::Inline(p, rr) => match p.next_job()? {
                Some(j) => load_into(rr, j, spare).map(Some),
                None => Ok(None),
            },
            Jobs::Threaded(rx, _) => match rx.as_ref().map(|r| r.recv()) {
                Some(Ok(r)) => r.map(Some),
                _ => Ok(None),
            },
        }
    }
}

impl Drop for Jobs {
    fn drop(&mut self) {
        if let Jobs::Threaded(rx, handle) = self {
            // the read-ahead thread's sends now fail, so it stops
            drop(rx.take());
            if let Some(h) = handle.take() {
                let _ = h.join();
            }
        }
    }
}

enum Kind {
    Vcf(Box<Encoder>),
    Bcf,
}

/// Picks the records of the chunks read: htslib's iterator test (the
/// record's extent, as the index reads it, overlaps a region) and then the
/// synced reader's (by [`Overlap`]).
struct Filter {
    plan: Arc<Vec<Plan>>,
    overlap: Overlap,
    /// htslib's `max_unpack` for VCF lines ([`Regions::set_unpack`])
    unpack: u8,
    /// the header without samples, for lines read without FORMAT
    hdr0: Option<BcfHeader>,
    hdr: BcfHeader,
    index: Arc<Index>,
    kind: Kind,
    /// the start of a record cut by the end of a job
    carry: Vec<u8>,
    out: Vec<u8>,
    scratch: Vec<u8>,
    path: PathBuf,
}

impl Filter {
    fn feed(&mut self, step: usize, data: &[u8], last: bool) -> Result<()> {
        let plan = Arc::clone(&self.plan);
        let p = &plan[step];
        let tid = p.tid.expect("jobs only for sequences in the index");
        match self.kind {
            Kind::Vcf(_) => self.feed_vcf(p, data, last),
            Kind::Bcf => self.feed_bcf(p, tid, data, last),
        }
    }

    fn feed_vcf(&mut self, p: &Plan, data: &[u8], last: bool) -> Result<()> {
        let mut at = 0;
        if !self.carry.is_empty() {
            match memchr::memchr(b'\n', data) {
                Some(i) => {
                    let mut line = std::mem::take(&mut self.carry);
                    line.extend_from_slice(&data[..=i]);
                    self.vcf_line(p, &line)?;
                    at = i + 1;
                }
                None => {
                    self.carry.extend_from_slice(data);
                    if last {
                        let line = std::mem::take(&mut self.carry);
                        self.vcf_line(p, &line)?;
                    }
                    return Ok(());
                }
            }
        }
        while let Some(i) = memchr::memchr(b'\n', &data[at..]) {
            self.vcf_line(p, &data[at..at + i + 1])?;
            at += i + 1;
        }
        if at < data.len() {
            if last {
                self.vcf_line(p, &data[at..])?;
            } else {
                self.carry.extend_from_slice(&data[at..]);
            }
        }
        Ok(())
    }

    /// One line of a chunk (with its newline, unless the file's last).
    fn vcf_line(&mut self, p: &Plan, line: &[u8]) -> Result<()> {
        let body = line.strip_suffix(b"\n").unwrap_or(line);
        let body = body.strip_suffix(b"\r").unwrap_or(body);
        if body.is_empty() {
            return Ok(());
        }
        if self.keep_vcf(p, body)? {
            self.out.extend_from_slice(line);
            if !line.ends_with(b"\n") {
                self.out.push(b'\n');
            }
        }
        Ok(())
    }

    fn keep_vcf(&mut self, p: &Plan, body: &[u8]) -> Result<bool> {
        let unreadable = || {
            anyhow!(
                "{}: cannot read a line the index points to (stale index?): {}",
                self.path.display(),
                String::from_utf8_lossy(&body[..body.len().min(80)])
            )
        };
        let mut cols = memchr::memchr_iter(b'\t', body);
        let c1 = cols.next().ok_or_else(unreadable)?;
        let chrom = &body[..c1];
        if chrom != p.name.as_slice() {
            if self.index.tid(chrom).is_some() {
                return Ok(false);
            }
            return Err(unreadable());
        }
        let c2 = cols.next().unwrap_or(body.len());
        let posf = &body[c1 + 1..c2];
        let c3 = cols.next();
        let c4 = cols.next();
        let refa = match (c3, c4) {
            (Some(a), Some(b)) => &body[a + 1..b],
            (Some(a), None) => &body[a + 1..],
            _ => &b""[..],
        };
        // the index's start for the line, and htslib's POS
        let plain = plain_decimal(posf);
        let tb = match plain {
            Some(v) => v - 1,
            None => {
                let (v, took) = strtoll0(&body[c1 + 1..]);
                if took == 0 {
                    return Err(unreadable());
                }
                v.saturating_sub(1)
            }
        };
        let ib = tb.max(0);
        let ivs = &p.ivs;
        // the iterator: does the index's extent overlap a region?
        let Some(k) = first_ending_from(ivs, ib) else { return Ok(false) };
        if !(ib >= ivs[k].0 && !refa.is_empty()) {
            let (_, ie) = tabix_extent(body).ok_or_else(unreadable)?;
            if ivs[k].0 >= ie {
                return Ok(false);
            }
        }
        let pos = match plain {
            Some(v) => v - 1,
            None => match vcf_pos(posf) {
                Some(v) => v,
                // htslib refuses the line; mmvt's reader will say why
                None => return Ok(true),
            },
        };
        let Some(m) = first_ending_from(ivs, pos) else { return Ok(false) };
        // A record starting in region m, and so after the region before
        // it, is in by its record or variant whatever the region before
        // was, unless it is at POS 0 (htslib's -1): keep() decides those.
        Ok(match self.overlap {
            Overlap::Pos => keep(ivs, p.multi, pos, pos, pos),
            Overlap::Record => {
                if pos >= 0 && pos >= ivs[m].0 && !refa.is_empty() {
                    true
                } else {
                    let rlen = self.vcf_rlen(body, pos, refa.len() as i64);
                    keep(ivs, p.multi, pos, pos, pos + rlen - 1)
                }
            }
            Overlap::Variant => {
                let alt = match (c4, cols.next()) {
                    (Some(a), Some(b)) => &body[a + 1..b],
                    (Some(a), None) => &body[a + 1..],
                    _ => &b""[..],
                };
                let multi = alt != b".";
                let j = if multi {
                    alt.split(|&c| c == b',').map(|a| common_prefix(refa, a)).min().unwrap_or(0) as i64
                } else {
                    0
                };
                if multi && pos >= 0 && pos >= ivs[m].0 && pos + j <= ivs[m].1 && !refa.is_empty() {
                    true
                } else {
                    let rlen = self.vcf_rlen(body, pos, refa.len() as i64);
                    let off = if multi { rlen.min(j) } else { rlen };
                    keep(ivs, p.multi, pos, pos + off, pos + rlen - 1)
                }
            }
        })
    }

    /// htslib's record length for a VCF line, as far as it parses it
    /// ([`vcf_line_rlen`]).
    fn vcf_rlen(&mut self, body: &[u8], pos: i64, ref_len: i64) -> i64 {
        let Kind::Vcf(enc) = &mut self.kind else { unreachable!() };
        let mut w = RlenWork { enc, hdr0: &mut self.hdr0, scratch: &mut self.scratch };
        vcf_line_rlen(&mut w, &self.hdr, self.unpack, body, pos, ref_len)
    }

    fn feed_bcf(&mut self, p: &Plan, tid: usize, data: &[u8], last: bool) -> Result<()> {
        let mut buf = std::mem::take(&mut self.carry);
        let (src, owned): (&[u8], bool) = if buf.is_empty() {
            (data, false)
        } else {
            buf.extend_from_slice(data);
            (&buf[..], true)
        };
        let mut at = 0;
        while src.len() - at >= 8 {
            let ls = u32::from_le_bytes([src[at], src[at + 1], src[at + 2], src[at + 3]]) as usize;
            let li = u32::from_le_bytes([src[at + 4], src[at + 5], src[at + 6], src[at + 7]]) as usize;
            let n = 8 + ls + li;
            if src.len() - at < n {
                break;
            }
            let rec = &src[at..at + n];
            if self.keep_bcf(p, tid, rec)? {
                self.out.extend_from_slice(rec);
            }
            at += n;
        }
        if at < src.len() {
            if last {
                bail!("{}: a BCF record runs past the chunk the index gives (stale index?)", self.path.display());
            }
            self.carry.extend_from_slice(&src[at..]);
        }
        if owned {
            drop(buf);
        }
        Ok(())
    }

    fn keep_bcf(&mut self, p: &Plan, tid: usize, rec: &[u8]) -> Result<bool> {
        if rec.len() < 32 {
            bail!("{}: a BCF record is shorter than its 32 fixed bytes", self.path.display());
        }
        let rid = i32::from_le_bytes([rec[8], rec[9], rec[10], rec[11]]);
        if rid < 0 || rid as usize != tid {
            return Ok(false);
        }
        let pos = u32::from_le_bytes([rec[12], rec[13], rec[14], rec[15]]);
        let pos = if pos == u32::MAX { -1 } else { pos as i64 };
        let raw = i32::from_le_bytes([rec[16], rec[17], rec[18], rec[19]]);
        let mut parsed = None;
        let rlen = if raw >= 0 {
            raw as i64
        } else {
            let r = BcfRecord::parse(rec, &self.hdr)?;
            parsed = Some(r);
            r.rlen()
        };
        let ivs = &p.ivs;
        // the iterator: [pos, pos + rlen) overlaps a region
        let ib = pos;
        match first_ending_from(ivs, ib) {
            Some(k) if ivs[k].0 < pos + rlen => {}
            _ => return Ok(false),
        }
        Ok(match self.overlap {
            Overlap::Pos => keep(ivs, p.multi, pos, pos, pos),
            Overlap::Record => keep(ivs, p.multi, pos, pos, pos + rlen - 1),
            Overlap::Variant => {
                let r = match parsed {
                    Some(r) => r,
                    None => BcfRecord::parse(rec, &self.hdr)?,
                };
                let mut als = r.alleles();
                let off = match als.next() {
                    None => 0,
                    Some(refa) => {
                        let mut off = rlen;
                        for a in als {
                            off = off.min(common_prefix(refa, a) as i64);
                            if off == 0 {
                                break;
                            }
                        }
                        off
                    }
                };
                keep(ivs, p.multi, pos, pos + off, pos + rlen - 1)
            }
        })
    }
}

/// A VCF header with no samples (its #CHROM line cut to eight columns).
pub(crate) fn sites_header(text: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(text.len());
    for l in text.split_inclusive(|&c| c == b'\n') {
        if l.starts_with(b"#CHROM") {
            out.extend_from_slice(b"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n");
        } else {
            out.extend_from_slice(l);
        }
    }
    out
}

/// How many bytes two alleles share at the start, compared as C strings.
fn common_prefix(a: &[u8], b: &[u8]) -> usize {
    a.iter().zip(b).take_while(|(x, y)| **x != 0 && x == y).count()
}

/// The buffers [`vcf_line_rlen`] works in: an encoder, the header without
/// samples (made on first use) and a record buffer.
pub(crate) struct RlenWork<'a> {
    pub enc: &'a mut Encoder,
    pub hdr0: &'a mut Option<BcfHeader>,
    pub scratch: &'a mut Vec<u8>,
}

/// htslib's record length for a VCF line (`get_rlen` on the record
/// `vcf_parse` makes): the line encoded as BCF against `hdr`. As far as
/// htslib parses it (`unpack`, its `max_unpack`; 0 is all): without
/// FORMAT (so FORMAT/LEN) below 8, without INFO (so INFO/END and SVLEN)
/// below 4. A line mmvt can't encode gives `ref_len` (its reader refuses
/// it later).
pub(crate) fn vcf_line_rlen(w: &mut RlenWork<'_>, hdr: &BcfHeader, unpack: u8, body: &[u8], pos: i64, ref_len: i64) -> i64 {
    w.scratch.clear();
    let full = unpack == 0 || unpack >= 8;
    let info = unpack == 0 || unpack >= 4;
    let ok = if full {
        w.enc.encode(hdr, body, w.scratch).is_ok()
    } else {
        if w.hdr0.is_none() {
            let Ok(h) = BcfHeader::parse(&sites_header(&hdr.to_text(false))) else { return ref_len };
            *w.hdr0 = Some(h);
        }
        let hdr0 = w.hdr0.as_ref().expect("just made");
        // CHROM to ALT, then no QUAL or FILTER (they don't count), and
        // INFO only if htslib reads it
        let mut line = Vec::with_capacity(body.len());
        let mut cols = body.split(|&c| c == b'\t');
        for k in 0..5 {
            let Some(c) = cols.next() else { return ref_len };
            if k > 0 {
                line.push(b'\t');
            }
            line.extend_from_slice(c);
        }
        line.extend_from_slice(b"\t.\t.\t");
        match (info, cols.nth(2)) {
            (true, Some(c)) => line.extend_from_slice(c),
            _ => line.push(b'.'),
        }
        w.enc.encode(hdr0, &line, w.scratch).is_ok()
    };
    if !ok || w.scratch.len() < 32 {
        return ref_len;
    }
    let s = &w.scratch;
    let l_shared = u32::from_le_bytes([s[0], s[1], s[2], s[3]]) as usize;
    if 8 + l_shared > s.len() || l_shared < 24 {
        return ref_len;
    }
    crate::bcf::get_rlen(
        hdr,
        pos,
        u16::from_le_bytes([s[26], s[27]]) as usize,
        if info { u16::from_le_bytes([s[24], s[25]]) as usize } else { 0 },
        (u32::from_le_bytes([s[28], s[29], s[30], s[31]]) & 0xff_ffff) as usize,
        if full { s[31] as usize } else { 0 },
        &s[32..8 + l_shared],
        &s[8 + l_shared..],
    )
}

/// A POS of plain digits (no leading zero, fewer than 19), as both tabix
/// and htslib read it.
pub(crate) fn plain_decimal(s: &[u8]) -> Option<i64> {
    if s.is_empty() || s.len() > 18 || (s[0] == b'0' && s.len() > 1) || !s.iter().all(u8::is_ascii_digit) {
        return None;
    }
    Some(s.iter().fold(0i64, |a, &c| a * 10 + (c - b'0') as i64))
}

/// htslib's POS (0-based) for one that is not plain digits: leading
/// zeros are fine, anything else it refuses.
pub(crate) fn vcf_pos(s: &[u8]) -> Option<i64> {
    let s = s.strip_prefix(b"+").unwrap_or(s);
    if s.is_empty() || !s.iter().all(u8::is_ascii_digit) {
        return None;
    }
    let d = &s[s.iter().position(|&c| c != b'0').unwrap_or(s.len())..];
    if d.len() > 18 {
        return None;
    }
    Some(d.iter().fold(0i64, |a, &c| a * 10 + (c - b'0') as i64) - 1)
}

/// The records of some regions of an [`IndexedFile`], in chunks of whole
/// VCF lines or BCF records (the file's own bytes).
pub(crate) struct Stream {
    filter: Filter,
    src: Jobs,
    /// the last job's bytes, to read the next into
    spare: Vec<u8>,
    chunk: usize,
    done: bool,
    failed: Arc<Mutex<Option<String>>>,
}

impl Stream {
    /// The next chunk; None at the end, or where a seek failed (see
    /// [`Stream::failure`]).
    pub(crate) fn next_chunk(&mut self) -> Result<Option<Vec<u8>>> {
        self.next_chunk_in(Vec::new())
    }

    /// [`Stream::next_chunk`], handing back a chunk done with (`spare`)
    /// for its room.
    pub(crate) fn next_chunk_in(&mut self, mut spare: Vec<u8>) -> Result<Option<Vec<u8>>> {
        while !self.done && self.filter.out.len() < self.chunk {
            match self.src.next(std::mem::take(&mut self.spare))? {
                Some(Loaded { job: Job::Data { step, last, .. }, data }) => {
                    self.filter.feed(step, &data, last)?;
                    self.spare = data;
                }
                Some(Loaded { job: Job::Fail(msg), .. }) => {
                    *self.failed.lock().unwrap() = Some(format!("failed to seek to next location: {msg}"));
                    self.done = true;
                }
                None => self.done = true,
            }
        }
        if self.filter.out.is_empty() {
            return Ok(None);
        }
        spare.clear();
        std::mem::swap(&mut self.filter.out, &mut spare);
        Ok(Some(spare))
    }

    /// Why the records stopped early, if they did (shared, to look at
    /// after the stream has been handed on).
    pub(crate) fn failure(&self) -> Arc<Mutex<Option<String>>> {
        Arc::clone(&self.failed)
    }
}

/// A [`Stream`] as the file it was cut from: the header, then the records.
pub(crate) struct StreamRead {
    stream: Stream,
    buf: Vec<u8>,
    at: usize,
}

impl StreamRead {
    pub(crate) fn new(header: Vec<u8>, stream: Stream) -> StreamRead {
        StreamRead { stream, buf: header, at: 0 }
    }
}

impl Read for StreamRead {
    fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
        loop {
            if self.at < self.buf.len() {
                let n = out.len().min(self.buf.len() - self.at);
                out[..n].copy_from_slice(&self.buf[self.at..self.at + n]);
                self.at += n;
                return Ok(n);
            }
            match self.stream.next_chunk_in(std::mem::take(&mut self.buf)) {
                Ok(Some(c)) => {
                    self.buf = c;
                    self.at = 0;
                }
                Ok(None) => return Ok(0),
                Err(e) => return Err(io::Error::other(format!("{e:#}"))),
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    type Step = (String, Vec<(i64, i64)>, bool);

    fn steps(list: &str) -> Vec<Step> {
        Regions::parse(list)
            .unwrap()
            .steps()
            .into_iter()
            .map(|p| (String::from_utf8(p.name).unwrap(), p.ivs, p.multi))
            .collect()
    }

    #[test]
    fn region_strings_as_htslib_reads_them() {
        let whole = MAX_CSI_COOR - 1;
        assert_eq!(steps("chr1"), [("chr1".into(), vec![(0, whole)], false)]);
        assert_eq!(steps("chr1:100"), [("chr1".into(), vec![(99, 99)], false)]);
        assert_eq!(steps("chr1:100-"), [("chr1".into(), vec![(99, whole - 1)], false)]);
        assert_eq!(steps("chr1:1.5k-2k"), [("chr1".into(), vec![(1499, 1999)], false)]);
        assert_eq!(steps("{a:b}:5"), [("a:b".into(), vec![(4, 4)], false)]);
        assert_eq!(steps("chr1:-1"), [("chr1".into(), vec![(0, whole)], false)]);
        // a comma ends the region: position 1 and a sequence named 000
        assert_eq!(steps("chr1:1,000"), [("chr1".into(), vec![(0, 0)], false), ("000".into(), vec![(0, whole)], false)]);
        // merged regions leave a marker, so the sequence is read by the
        // multi-region iterator; sequences in the order first named
        assert_eq!(
            steps("chr2,chr1:300-300,chr1:290-310"),
            [("chr2".into(), vec![(0, whole)], false), ("chr1".into(), vec![(289, 309)], true)]
        );
        // a backwards region is passed over
        assert_eq!(steps("chr1:100-50"), Vec::<Step>::new());
        assert_eq!(steps("chr1:100-50,chr1:200"), [("chr1".into(), vec![(199, 199)], false)]);
        for bad in ["chr1:", "chr1:5x", "chr1:1-2-3", "{chr1", "{a}b", "", ","] {
            assert!(Regions::parse(bad).is_err(), "{bad:?}");
        }
    }

    #[test]
    fn decimal_as_htslib() {
        assert_eq!(parse_decimal(b"1.5k", 0), (1500, 4));
        assert_eq!(parse_decimal(b" 12,3", 0), (12, 3));
        assert_eq!(parse_decimal(b"x", 0), (0, 0));
        assert_eq!(parse_decimal(b"-5", 0), (-5, 2));
        assert_eq!(parse_decimal(b"2e3", 0), (2000, 3));
        assert_eq!(parse_decimal(b"1.23", 0), (1, 4));
    }

    #[test]
    fn strtoll_as_c() {
        assert_eq!(strtoll0(b"010\t"), (8, 3));
        assert_eq!(strtoll0(b"0x1f"), (31, 4));
        assert_eq!(strtoll0(b"0x"), (0, 1));
        assert_eq!(strtoll0(b" -7"), (-7, 3));
        assert_eq!(strtoll0(b"x"), (0, 0));
        assert_eq!(strtoll0(b"99999999999999999999"), (i64::MAX, 20));
        assert_eq!(atoll(b"-100;DP=5"), -100);
    }

    #[test]
    fn tabix_extents() {
        let l = |s: &str| tabix_extent(s.as_bytes());
        assert_eq!(l("c\t10\t.\tACG\tA\t.\t.\t."), Some((9, 12)));
        assert_eq!(l("c\t10\t.\tA\t<DEL>\t.\t.\tSVLEN=-100"), Some((9, 109)));
        assert_eq!(l("c\t10\t.\tA\t<DEL>\t.\t.\tEND=200"), Some((9, 200)));
        // END before POS is passed over
        assert_eq!(l("c\t10\t.\tA\t<DEL>\t.\t.\tEND=5"), Some((9, 10)));
        // the first END= must start INFO or follow a ;
        assert_eq!(l("c\t10\t.\tA\tC\t.\t.\tXEND=50;END=60"), Some((9, 60)));
        assert_eq!(l("c\t10\t.\tA\t<*>\t.\t.\t.\tGT:LEN\t0/0:30\t0/0:7"), Some((9, 39)));
        assert_eq!(l("c"), None);
        assert_eq!(l("c\tx\t."), None);
    }

    #[test]
    fn keep_as_multi_check_overlap() {
        let ivs = [(10, 20), (30, 40)];
        assert!(keep(&ivs, true, 10, 10, 10));
        assert!(!keep(&ivs, true, 21, 21, 25));
        assert!(keep(&ivs, true, 5, 5, 12));
        assert!(!keep(&ivs, true, 5, 5, 9));
        // an insertion after its anchor at a region's last base
        assert!(!keep(&ivs, true, 20, 21, 20));
        // starts in the first region's span, the variant reaches the second
        assert!(keep(&ivs, true, 18, 25, 35));
        assert!(!keep(&ivs, true, 41, 41, 50));
        // POS 0 (pos -1) whose variant starts at 0: in by the multi-region
        // test, never by the single-region one
        assert!(keep(&[(0, 5)], true, -1, 0, 3));
        assert!(!keep(&[(0, 5)], false, -1, 0, 3));
        assert!(!keep(&[(0, 5)], true, -1, -1, 3));
        // the single-region test does not look past its region
        assert!(!keep(&[(10, 20)], false, 18, 25, 35));
    }

    #[test]
    fn regions_file_lines() {
        assert_eq!(parse_line(b"chr1\t5\t10", 0, 1, 2), Ok(Some((&b"chr1"[..], 5, 10))));
        assert_eq!(parse_line(b"chr1\t5", 0, 1, 2), Err(()));
        assert_eq!(parse_line(b"chr1\t5", 0, 1, 1), Ok(Some((&b"chr1"[..], 5, 5))));
        assert_eq!(parse_line(b"#x", 0, 1, 2), Ok(None));
        // an empty column is read through to the next (leading space)
        assert_eq!(parse_line(b"chr1\t\t7", 0, 1, 1), Ok(Some((&b"chr1"[..], 7, 7))));
        let lines: Vec<&[u8]> = getlines(b"a\r\nb\n\nc\n").collect();
        assert_eq!(lines, [&b"a"[..], b"b"]);
    }
}
