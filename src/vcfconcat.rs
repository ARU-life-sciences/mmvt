//! `mmvt concat`: VCF and BCF files joined one after another, as `bcftools
//! concat` 1.25 joins them (vcfconcat.c), with the same output byte for
//! byte: files that each hold their own stretch of the genome (per
//! chromosome or per region), in order, with the same samples.
//!
//! The headers are merged as htslib's `bcf_hdr_merge` merges them: the
//! first file's header, then the lines of each later one that it lacks
//! (contigs, FILTER, INFO and FORMAT by ID, other lines by key), and the
//! highest `##fileformat`. Every file must have the first file's samples,
//! in its order. Records are checked as bcftools checks them: each contig
//! in one block. bcftools 1.25 means to refuse positions that go down
//! within a block but doesn't (BCF-42); mmvt writes them too, and counts
//! them.
//!
//! VCF to VCF, a record line is copied as it is (only CHROM and POS are
//! read). Otherwise each record is read with its own file's header, its
//! contig and tag numbers changed to the merged header's (`bcf_translate`),
//! and written as BCF or formatted as VCF.
//!
//! With `naive`, compressed files (all BGZF VCF or all BCF) are joined
//! without being decompressed: the first file's header, then each file's
//! BGZF blocks as they are, but for the one holding the end of its header,
//! which is decompressed and written again without the header.
//!
//! Where bcftools 1.25 goes wrong, mmvt doesn't: VCF input written to a
//! `.bcf` name without `-O b` or `-O u` comes out as BCF (bcftools writes
//! VCF text inside BGZF, which nothing can read, BCF-40), and a record
//! that can't be read is an error (bcftools drops the rest of that file in
//! silence when writing BCF or reading it, BCF-41).

use crate::bcf::{
    BcfHeader, BcfReader, BcfRecord, Encoder, Undeclared, bcf_sink, dec_size, dec_typed_int1, enc_int1, enc_size,
    enc_vint, format_record, htslib_level, records, shift,
};
use crate::par::ordered_map;
use crate::region::Regions;
use crate::text::{VcfText, open_sniffed};
use crate::writer::{Sink, index_target, open_output};
use anyhow::{Context, Result, anyhow, bail};
use std::fs::File;
use std::io::{BufReader, Read, Write};
use std::path::{Path, PathBuf};

/// How to join files.
#[derive(Clone, Debug)]
pub struct ConcatOpts {
    /// join BGZF blocks without decompressing them (`bcftools concat -n`)
    pub naive: bool,
    /// with `naive`, skip the check that the headers agree (`--naive-force`)
    pub naive_force: bool,
    /// threads: reading, formatting, compressing
    pub threads: usize,
    /// BGZF output: `None` decides from the output name; for BCF, `false`
    /// writes it uncompressed (as `-O u`)
    pub bgzf: Option<bool>,
    /// BGZF level (libdeflate's, 0-12)
    pub level: u32,
    /// BCF output: `None` decides from the output name (`.bcf`)
    pub bcf: Option<bool>,
    /// the output type was given (`-O`): with `naive`, it must match the
    /// input's
    pub explicit_type: bool,
    /// a line to add as the last meta line (the `##mm=` provenance record);
    /// not with `naive`, which copies the first file's header
    pub provenance: Option<String>,
    /// bytes per chunk of input handed to a thread
    pub chunk: usize,
    /// write a CSI or tabix index of the BGZF output as it is written
    /// (`-W`, [`crate::WriterOpts::write_index`]); not with `naive`
    pub write_index: Option<crate::index::IndexFormat>,
    /// the files may overlap (`-a`): each BGZF with an index, read together
    /// a sequence at a time and written position by position
    pub allow_overlaps: bool,
    /// with `allow_overlaps`, a record in several files is written once,
    /// from the first (`-d`, `-D`): how records pair up across files, as
    /// [`parse_rm_dups`] reads `-d`'s value
    pub rm_dups: Option<u32>,
    /// with `allow_overlaps`, only the records in these regions (`-r`, `-R`)
    pub regions: Option<Regions>,
    /// leave out the samples and FORMAT (`-G`)
    pub drop_genotypes: bool,
}

/// `-d`'s value as `bcftools concat` reads it: how records pair up across
/// files to count as one (htslib's `COLLAPSE_*`): `snps`, `indels`, `both`,
/// `all` (or `any`), `exact` (or `none`).
pub fn parse_rm_dups(s: &str) -> Option<u32> {
    Some(match s {
        "snps" => crate::synced::PAIR_SNPS,
        "indels" => crate::synced::PAIR_INDELS,
        "both" => crate::synced::PAIR_SNPS | crate::synced::PAIR_INDELS,
        "any" | "all" => crate::synced::PAIR_ANY,
        "none" | "exact" => 0,
        _ => return None,
    })
}

impl Default for ConcatOpts {
    fn default() -> Self {
        ConcatOpts {
            naive: false,
            naive_force: false,
            threads: 1,
            bgzf: None,
            level: mmio::bgzf::DEFAULT_LEVEL,
            bcf: None,
            explicit_type: false,
            provenance: None,
            chunk: 1 << 20,
            write_index: None,
            allow_overlaps: false,
            rm_dups: None,
            regions: None,
            drop_genotypes: false,
        }
    }
}

/// What [`concat_files`] did.
#[derive(Clone, Debug, Default)]
pub struct ConcatSummary {
    /// files joined
    pub files: usize,
    /// records written (not counted with `naive`)
    pub records: u64,
    /// htslib's warnings from merging the headers (tags defined with
    /// another Number or Type)
    pub warnings: Vec<String>,
    /// records before the one before them on their contig (bcftools 1.25
    /// writes them as they are, and so does mmvt)
    pub unsorted: u64,
    /// the first of those, as `chr:pos in FILE`
    pub first_unsorted: Option<String>,
    /// the file written, if not stdout
    pub path: Option<PathBuf>,
}

/// The file names in a list (`-f`), as htslib's `hts_readlines` reads
/// them: one a line, empty lines passed over; plain or compressed.
pub fn read_file_list(path: &Path) -> Result<Vec<PathBuf>> {
    // the error names the file
    let (mut r, _) = open_sniffed(path, 1).context("cannot read the file list")?;
    let mut text = Vec::new();
    r.read_to_end(&mut text).with_context(|| format!("cannot read the file list {}", path.display()))?;
    Ok(text
        .split(|&b| b == b'\n')
        .map(|l| l.strip_suffix(b"\r").unwrap_or(l))
        .filter(|l| !l.is_empty())
        .map(|l| PathBuf::from(String::from_utf8_lossy(l).into_owned()))
        .collect())
}

/// Joins `inputs` into `output` (`-` for stdout) as `bcftools concat`
/// does (see the [module docs](self)).
pub fn concat_files(inputs: &[PathBuf], output: &Path, opts: &ConcatOpts) -> Result<ConcatSummary> {
    if inputs.is_empty() {
        bail!("no files to join");
    }
    if let Some(p) = inputs.iter().find(|p| p.as_os_str() == "-") {
        bail!("{}: concat reads each file twice (headers first), so it can't read stdin", p.display());
    }
    if opts.naive && opts.write_index.is_some() {
        bail!("cannot --write-index in the {} mode", if opts.naive_force { "--naive-force" } else { "--naive" });
    }
    if opts.naive && (opts.allow_overlaps || opts.drop_genotypes) {
        bail!("naive joining (-n) can't be combined with -a or -G");
    }
    if !opts.allow_overlaps && (opts.rm_dups.is_some() || opts.regions.is_some()) {
        bail!("-d, -D, -r and -R need -a");
    }
    if opts.naive {
        naive(inputs, output, opts)
    } else if opts.allow_overlaps {
        overlaps(inputs, output, opts)
    } else {
        plain(inputs, output, opts)
    }
}

/// The headers merged as `bcftools concat` merges them (each file opened
/// and closed in turn; `-G` drops samples and FORMAT first), the warnings
/// merging gives, and each file's header.
fn merge_headers(inputs: &[PathBuf], opts: &ConcatOpts) -> Result<(BcfHeader, Vec<String>)> {
    let mut out_hdr: Option<BcfHeader> = None;
    let mut warnings = Vec::new();
    for p in inputs {
        let (_, h) = open(p, 1, opts.chunk)?;
        let h = if opts.drop_genotypes { h.sites_only()? } else { h };
        let o = match &mut out_hdr {
            None => out_hdr.insert(BcfHeader::merge_first(&h)?),
            Some(o) => {
                warnings.extend(o.merge(&h).with_context(|| format!("merging the header of {}", p.display()))?);
                o
            }
        };
        if h.samples().len() != o.samples().len() {
            bail!("{}: {} samples, where {} has {}; files to join need the same samples (`bcftools merge` joins files of other samples)", p.display(), h.samples().len(), inputs[0].display(), o.samples().len());
        }
        if h.samples() != o.samples() {
            bail!("{}: other sample names (or another order) than {}; files to join need the same samples (`bcftools merge` joins files of other samples)", p.display(), inputs[0].display());
        }
    }
    Ok((out_hdr.expect("one file at least"), warnings))
}

/// The output, its merged header written and its index (`-W`) begun:
/// (sink, BCF?, the path).
fn start_output(out_hdr: &BcfHeader, output: &Path, opts: &ConcatOpts) -> Result<(Sink, bool, Option<PathBuf>)> {
    let threads = opts.threads.max(1);
    let index = index_target(output, opts.write_index, opts.bcf, opts.bgzf)?;
    let (w, to_bcf, bgzf, path) = open_output(output, opts.bcf, opts.bgzf)?;
    let prov = opts.provenance.as_deref().map(|p| p.trim_end_matches('\n').as_bytes().to_vec());
    let out = if to_bcf {
        let mut h = out_hdr.clone();
        if let Some(p) = &prov {
            h.append(p)?;
        }
        let mut s = bcf_sink(w, &h, threads, if bgzf { opts.level } else { 0 })?.0;
        s.index(index.as_ref(), Some(&h))?;
        s
    } else {
        let mut s = Sink::new(w, bgzf, threads, opts.level);
        s.index(index.as_ref(), None)?;
        s.write_all(&out_hdr.meta_text(false))?;
        if let Some(p) = &prov {
            s.write_all(p)?;
            s.write_all(b"\n")?;
        }
        s.write_all(&out_hdr.columns_text())?;
        s
    };
    Ok((out, to_bcf, path))
}

/// A BCF record without its samples (`bcf_subset(hdr, rec, 0, 0)`): no
/// FORMAT, no sample count.
fn drop_samples(raw: &[u8], out: &mut Vec<u8>) {
    let ls = le_u32(raw, 0) as usize;
    out.extend_from_slice(&raw[..8 + ls]);
    let b = out.len() - (8 + ls);
    out[b + 4..b + 8].copy_from_slice(&0u32.to_le_bytes());
    out[b + 28..b + 32].copy_from_slice(&0u32.to_le_bytes());
}

/// A VCF line cut before its FORMAT column (`-G`, as bcftools cuts it: at
/// the eighth tab).
fn sites_part(line: &[u8]) -> &[u8] {
    match memchr::memchr_iter(b'\t', line).nth(7) {
        Some(t) => &line[..t],
        None => line,
    }
}

/// One file of `-a`: its header (for VCF with `-G`, the line's first
/// eight columns are read with the header's sites part), and its numbers
/// in the merged header.
struct OvFile {
    hdr: BcfHeader,
    tr: Option<Transl>,
    is_bcf: bool,
}

/// A batch of `-a` records formatted: the bytes, how many records, and
/// each VCF line's span for the index (when indexed).
type Formatted = (Vec<u8>, u64, Vec<(i64, i64)>);

/// `bcftools concat -a`: the files read together through their indexes,
/// a sequence (or region) at a time, by htslib's synced reader; at each
/// position, the records paired across the files (by their alleles) come
/// out row by row, each row's records in file order (only the first with
/// `rm_dups`).
fn overlaps(inputs: &[PathBuf], output: &Path, opts: &ConcatOpts) -> Result<ConcatSummary> {
    let threads = opts.threads.max(1);
    let (out_hdr, warnings) = merge_headers(inputs, opts)?;
    let mut idx = Vec::with_capacity(inputs.len());
    let mut files = Vec::with_capacity(inputs.len());
    for p in inputs {
        let f = crate::region::IndexedFile::open(p)?;
        let hdr = f.bcf_header().clone();
        let tr = transl(&hdr, &out_hdr);
        files.push(OvFile { hdr, tr, is_bcf: f.is_bcf() });
        idx.push(f);
    }
    // bcftools 1.25 reads -r/-R with its own default overlap, pos (BCF-71)
    let mut sync = crate::synced::Synced::start(
        idx,
        inputs,
        crate::synced::SyncOpts {
            regions: opts.regions.clone(),
            targets: None,
            unpack: 0,
            pair: opts.rm_dups.unwrap_or(0),
            threads,
            chunk: opts.chunk,
        },
    )?;
    let (mut out, to_bcf, path) = start_output(&out_hdr, output, opts)?;
    let wrote = || match &path {
        Some(p) => format!("cannot write {}", p.display()),
        None => "cannot write to stdout".to_string(),
    };
    let progress = mmio::log::progress("joining", None, mmio::log::Unit::Count("records"));
    let mut n_records = 0u64;
    let (files, out_h) = (&files, &out_hdr);
    let dedup = opts.rm_dups.is_some();
    let chunk = opts.chunk.max(1 << 16);
    // VCF indexed: each line's span from the record it is formatted from
    // (whose rlen is as read, before -G drops the samples)
    let spans = out.indexes_vcf();
    let workers = (0..threads).map(|_| Encoder::new()).collect();
    ordered_map(
        workers,
        || {
            let mut batch: Vec<(usize, Vec<u8>)> = Vec::new();
            let mut bytes = 0;
            while bytes < chunk {
                let Some(row) = sync.next_row()? else { break };
                for (i, rec) in row.into_iter().enumerate() {
                    let Some(rec) = rec else { continue };
                    bytes += rec.raw.len();
                    batch.push((i, rec.raw));
                    if dedup {
                        break;
                    }
                }
            }
            Ok((!batch.is_empty()).then_some(batch))
        },
        |enc: &mut Encoder, batch: Vec<(usize, Vec<u8>)>| -> Result<Formatted> {
            let mut out = Vec::with_capacity(batch.iter().map(|b| b.1.len()).sum::<usize>() * 3 / 2);
            let mut sp = Vec::new();
            let (mut raw, mut cut, mut rec) = (Vec::new(), Vec::new(), Vec::new());
            for (i, line) in &batch {
                let f = &files[*i];
                let name = || inputs[*i].display().to_string();
                let r: &[u8] = if f.is_bcf {
                    BcfRecord::parse(line, &f.hdr).with_context(|| format!("{}: a BCF record mmvt can't read", name()))?;
                    line
                } else {
                    raw.clear();
                    enc.encode(&f.hdr, line, &mut raw).with_context(|| {
                        let mut c = line.splitn(3, |&b| b == b'\t');
                        let (chr, pos) = (c.next().unwrap_or_default(), c.next().unwrap_or_default());
                        format!("{}, {}:{}", name(), String::from_utf8_lossy(chr), String::from_utf8_lossy(pos))
                    })?;
                    &raw
                };
                let r: &[u8] = if opts.drop_genotypes {
                    cut.clear();
                    drop_samples(r, &mut cut);
                    &cut
                } else {
                    r
                };
                let r: &[u8] = match &f.tr {
                    Some(t) => {
                        rec.clear();
                        translate(r, t, &mut rec).with_context(name)?;
                        &rec
                    }
                    None => r,
                };
                if to_bcf {
                    out.extend_from_slice(r);
                } else {
                    if spans {
                        let pos = le_u32(r, 12) as i32 as i64;
                        sp.push((pos, pos + le_u32(r, 16) as i32 as i64));
                    }
                    let br = BcfRecord::parse(r, out_h)?;
                    format_record(&br, out_h, &mut out)?;
                    out.push(b'\n');
                }
            }
            Ok((out, batch.len() as u64, sp))
        },
        |(buf, n, sp): Formatted| {
            progress.add(n);
            n_records += n;
            out.spans(&sp);
            out.write_all(&buf).with_context(wrote)
        },
    )?;
    progress.finish();
    out.finish().with_context(wrote)?;
    Ok(ConcatSummary { files: inputs.len(), records: n_records, warnings, unsorted: 0, first_unsorted: None, path })
}

enum Input {
    Vcf(VcfText),
    Bcf(Box<BcfReader>),
}

fn open(path: &Path, threads: usize, chunk: usize) -> Result<(Input, BcfHeader)> {
    let (src, is_bcf) = open_sniffed(path, threads)?;
    let what = || format!("cannot read {}", path.display());
    Ok(if is_bcf {
        let r = BcfReader::from_reader(src, chunk).with_context(what)?;
        let h = r.header().clone();
        (Input::Bcf(Box::new(r)), h)
    } else {
        let v = VcfText::from_reader(src, chunk).with_context(what)?;
        let h = BcfHeader::parse(&v.header()).with_context(|| format!("the header of {}", path.display()))?;
        (Input::Vcf(v), h)
    })
}

/// A file's contig and tag numbers in the merged header (`-1`: not there),
/// if any differ (`bcf_translate`'s tables).
struct Transl {
    ctg: Vec<i32>,
    id: Vec<i32>,
}

fn transl(src: &BcfHeader, out: &BcfHeader) -> Option<Transl> {
    let mut n = 0;
    let mut map = |len: usize, name: &dyn Fn(usize) -> Option<Vec<u8>>, find: &dyn Fn(&[u8]) -> Option<usize>| {
        (0..len)
            .map(|i| {
                let d = name(i).and_then(|nm| find(&nm)).map_or(-1, |d| d as i32);
                if d != -1 && d != i as i32 {
                    n += 1;
                }
                d
            })
            .collect::<Vec<i32>>()
    };
    let id = map(src.n_tags(), &|i| src.tag_name(i).map(<[u8]>::to_vec), &|nm| out.tag_id(nm));
    let ctg = map(src.n_contigs(), &|i| src.contig_name(i).map(<[u8]>::to_vec), &|nm| out.contig_id(nm));
    (n > 0).then_some(Transl { ctg, id })
}

#[inline]
fn le_u32(b: &[u8], i: usize) -> u32 {
    u32::from_le_bytes([b[i], b[i + 1], b[i + 2], b[i + 3]])
}

/// The width htslib gives a tag number (`bcf_translate`).
fn id_width(id: i32) -> usize {
    if id >> 7 == 0 {
        1
    } else if id >> 15 == 0 {
        2
    } else {
        4
    }
}

/// A key (typed int) in place, or encoded again when its width changes.
/// Returns true if it was encoded again.
fn put_key(field: &[u8], key: i32, n: usize, ty: u8, data: &[u8], tr: &[i32], out: &mut Vec<u8>) -> bool {
    let dst = tr.get(key as usize).copied().filter(|_| key >= 0).unwrap_or(-1);
    if dst < 0 {
        out.extend_from_slice(field);
        return false;
    }
    let w = id_width(dst);
    if id_width(key) == w {
        let at = out.len();
        out.extend_from_slice(field);
        out[at + 1..at + 1 + w].copy_from_slice(&dst.to_le_bytes()[..w]);
        false
    } else {
        enc_int1(out, dst);
        enc_size(out, n, ty);
        out.extend_from_slice(data);
        true
    }
}

/// `bcf_translate` on one checked record: its contig, FILTER, INFO and
/// FORMAT numbers changed to the merged header's, appended to `out`. As in
/// htslib, FILTER is encoded again (in the smallest type) when there is
/// one, a key is overwritten in place when its width stays, and a block
/// with a key encoded again is rebuilt from its fields.
fn translate(raw: &[u8], t: &Transl, out: &mut Vec<u8>) -> Result<()> {
    let bad = || anyhow!("a BCF record it can't read");
    let (ls, li) = (le_u32(raw, 0) as usize, le_u32(raw, 4) as usize);
    let shared = &raw[8..8 + ls];
    let indiv = &raw[8 + ls..8 + ls + li];
    let mut head = shared[..24].to_vec();
    let rid = i32::from_le_bytes(head[0..4].try_into().expect("4 bytes"));
    if let Some(&d) = t.ctg.get(rid as usize).filter(|_| rid >= 0)
        && d >= 0
    {
        head[0..4].copy_from_slice(&d.to_le_bytes());
    }
    let n_info = u16::from_le_bytes([head[16], head[17]]) as usize;
    let n_allele = u16::from_le_bytes([head[18], head[19]]) as usize;
    let n_sample = (le_u32(&head, 20) & 0xff_ffff) as usize;
    let n_fmt = head[23] as usize;
    let skip = |b: &[u8], p: usize| -> Result<usize> {
        let (n, ty, q) = dec_size(b, p).ok_or_else(bad)?;
        Ok(q + (n << shift(ty)))
    };
    let mut p = skip(shared, 24)?;
    for _ in 0..n_allele {
        p = skip(shared, p)?;
    }
    let als_end = p;
    let (nf, ft, q) = dec_size(shared, p).ok_or_else(bad)?;
    let flt_end = q + (nf << shift(ft));
    let mut flt = Vec::with_capacity(nf);
    for i in 0..nf {
        let at = q + (i << shift(ft));
        let v = match shift(ft) {
            0 => shared[at] as i8 as i32,
            1 => i16::from_le_bytes([shared[at], shared[at + 1]]) as i32,
            _ => le_u32(shared, at) as i32,
        };
        let d = t.id.get(v as usize).copied().filter(|&d| v >= 0 && d >= 0).unwrap_or(v);
        flt.push(d);
    }
    let mut infos = Vec::new();
    let mut dirty = nf > 0;
    p = flt_end;
    for _ in 0..n_info {
        let (key, after) = dec_typed_int1(shared, p).ok_or_else(bad)?;
        let (n, ty, q) = dec_size(shared, after).ok_or_else(bad)?;
        let end = q + (n << shift(ty));
        dirty |= put_key(&shared[p..end], key, n, ty, &shared[q..end], &t.id, &mut infos);
        p = end;
    }
    let info_end = p;
    let mut new_shared = head;
    if dirty {
        new_shared.extend_from_slice(&shared[24..als_end]);
        enc_vint(&mut new_shared, &flt, flt.len());
        new_shared.extend_from_slice(&infos);
    } else {
        new_shared.extend_from_slice(&shared[24..flt_end]);
        new_shared.extend_from_slice(&infos);
        new_shared.extend_from_slice(&shared[info_end..]);
    }
    let mut new_indiv = Vec::with_capacity(indiv.len());
    let mut idirty = false;
    p = 0;
    for _ in 0..n_fmt {
        let (key, after) = dec_typed_int1(indiv, p).ok_or_else(bad)?;
        let (n, ty, q) = dec_size(indiv, after).ok_or_else(bad)?;
        let end = q + n_sample * (n << shift(ty));
        idirty |= put_key(&indiv[p..end], key, n, ty, &indiv[q..end], &t.id, &mut new_indiv);
        p = end;
    }
    if !idirty {
        new_indiv.extend_from_slice(&indiv[p..]);
    }
    out.extend_from_slice(&(new_shared.len() as u32).to_le_bytes());
    out.extend_from_slice(&(new_indiv.len() as u32).to_le_bytes());
    out.extend_from_slice(&new_shared);
    out.extend_from_slice(&new_indiv);
    Ok(())
}

/// A chunk done: the output, each record's contig, position and end in
/// the output, each record's rlen (as read; for the index), and the error
/// that stopped the chunk (after those records).
struct Done {
    out: Vec<u8>,
    recs: Vec<(i32, i64, usize)>,
    rlens: Vec<i64>,
    err: Option<anyhow::Error>,
}

/// strtol's reading of POS, minus one, as an `int` (bcftools' raw path).
fn raw_pos(s: &[u8]) -> Option<i64> {
    let mut i = s.iter().take_while(|c| matches!(c, b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r')).count();
    let neg = match s.get(i) {
        Some(b'-') => {
            i += 1;
            true
        }
        Some(b'+') => {
            i += 1;
            false
        }
        _ => false,
    };
    let digits = s[i.min(s.len())..].iter().take_while(|c| c.is_ascii_digit()).count();
    if digits == 0 {
        return None;
    }
    let mut v: i64 = 0;
    for &c in &s[i..i + digits] {
        v = v.saturating_mul(10).saturating_add((c - b'0') as i64);
    }
    let v = if neg { -v } else { v };
    Some((v.wrapping_sub(1)) as i32 as i64)
}

fn plain(inputs: &[PathBuf], output: &Path, opts: &ConcatOpts) -> Result<ConcatSummary> {
    let threads = opts.threads.max(1);
    // the headers first, as bcftools reads them (each file opened and closed)
    let (out_hdr, warnings) = merge_headers(inputs, opts)?;
    let (mut out, to_bcf, path) = start_output(&out_hdr, output, opts)?;
    let wrote = || match &path {
        Some(p) => format!("cannot write {}", p.display()),
        None => "cannot write to stdout".to_string(),
    };
    let progress = mmio::log::progress("joining", None, mmio::log::Unit::Count("records"));
    let (mut prev_rid, mut prev_pos) = (-1i32, -1i64);
    let mut seen = vec![false; out_hdr.n_contigs()];
    let mut n_records = 0u64;
    let (mut unsorted, mut first_unsorted) = (0u64, None);
    for p in inputs {
        let (mut inp, src) = open(p, threads, opts.chunk)?;
        let is_bcf_in = matches!(inp, Input::Bcf(_));
        // VCF to VCF, lines are copied as they are (`vcf_write_line`, which
        // cuts blocks where they fill), unless indexed: then bcftools reads
        // and writes the records again (`bcf_write`)
        let raw_path = !is_bcf_in && !to_bcf && opts.write_index.is_none();
        out.whole_lines(!raw_path)?;
        let spans = out.indexes_vcf();
        let drop_gt = opts.drop_genotypes;
        // -G reads a VCF line's first eight columns with the header's sites
        // part (same numbers); a BCF record loses its samples after reading
        let src = if drop_gt && !is_bcf_in { src.sites_only()? } else { src };
        let tr = transl(&src, &out_hdr);
        let nsamples = src.samples().len();
        let name = p.display().to_string();
        let (src, out_h, tr) = (&src, &out_hdr, &tr);
        let workers = (0..threads).map(|_| Encoder::new()).collect();
        ordered_map(
            workers,
            || match &mut inp {
                Input::Vcf(v) => Ok(v.next_chunk()?),
                Input::Bcf(r) => r.next_chunk(),
            },
            |enc: &mut Encoder, mut chunk: Vec<u8>| -> Result<Done> {
                let mut d = Done { out: Vec::with_capacity(chunk.len() + chunk.len() / 2), recs: Vec::new(), rlens: Vec::new(), err: None };
                if raw_path {
                    let mut lines: Vec<&[u8]> = chunk.split(|&b| b == b'\n').collect();
                    if lines.last().is_some_and(|l| l.is_empty()) {
                        lines.pop();
                    }
                    for l in lines {
                        let l = l.strip_suffix(b"\r").unwrap_or(l);
                        let l = if drop_gt { sites_part(l) } else { l };
                        let tab = memchr::memchr(b'\t', l);
                        let chrom = &l[..tab.unwrap_or(l.len())];
                        let Some(rid) = out_h.contig_id(chrom) else {
                            d.err = Some(anyhow!(
                                "the sequence \"{}\" is not defined in the header of {name} (nor of the files before it)",
                                String::from_utf8_lossy(chrom)
                            ));
                            break;
                        };
                        let Some(pos) = tab.and_then(|t| raw_pos(&l[t + 1..])) else {
                            d.err = Some(anyhow!("{name}: could not parse line: {}", String::from_utf8_lossy(l)));
                            break;
                        };
                        d.out.extend_from_slice(l);
                        d.out.push(b'\n');
                        d.recs.push((rid as i32, pos, d.out.len()));
                    }
                    return Ok(d);
                }
                let (mut rec, mut cut) = (Vec::new(), Vec::new());
                let mut one = |raw: &[u8], d: &mut Done| -> Result<()> {
                    rec.clear();
                    let raw: &[u8] = if drop_gt && is_bcf_in {
                        cut.clear();
                        drop_samples(raw, &mut cut);
                        &cut
                    } else {
                        raw
                    };
                    let r: &[u8] = match tr {
                        Some(t) => {
                            translate(raw, t, &mut rec)?;
                            &rec
                        }
                        None => raw,
                    };
                    let (rid, pos) = {
                        (le_u32(r, 8) as i32, le_u32(r, 12) as i32 as i64)
                    };
                    d.rlens.push(le_u32(r, 16) as i32 as i64);
                    if to_bcf {
                        d.out.extend_from_slice(r);
                    } else {
                        let br = BcfRecord::parse(r, out_h)?;
                        format_record(&br, out_h, &mut d.out)?;
                        d.out.push(b'\n');
                    }
                    d.recs.push((rid, pos, d.out.len()));
                    Ok(())
                };
                if is_bcf_in {
                    let lens: Vec<usize> = records(&chunk).map(<[u8]>::len).collect();
                    let mut at = 0;
                    for len in lens {
                        let raw = &mut chunk[at..at + len];
                        at += len;
                        let r = BcfRecord::parse_mut(raw, src).and_then(|r| {
                            if r.n_sample() != nsamples {
                                bail!("a record with {} samples, where the header has {nsamples}", r.n_sample());
                            }
                            Ok(r)
                        });
                        let r = match r {
                            Ok(r) => r,
                            Err(e) => {
                                d.err = Some(e.context(format!("{name}: a BCF record mmvt can't read (bcftools concat drops the rest of the file)")));
                                break;
                            }
                        };
                        if let Err(e) = one(r.raw(), &mut d) {
                            d.err = Some(e.context(name.clone()));
                            break;
                        }
                    }
                } else {
                    let mut raw = Vec::new();
                    for line in crate::text::lines(&chunk) {
                        let line = if drop_gt { sites_part(line) } else { line };
                        raw.clear();
                        if let Err(e) = enc.encode(src, line, &mut raw) {
                            let at = {
                                let mut f = line.splitn(3, |&b| b == b'\t');
                                let c = f.next().unwrap_or_default();
                                let pp = f.next().unwrap_or_default();
                                format!("{}:{}", String::from_utf8_lossy(c), String::from_utf8_lossy(pp))
                            };
                            let why = if e.is::<Undeclared>() { "bcftools concat refuses it too" } else { "bcftools concat drops the rest of the file" };
                            d.err = Some(e.context(format!("{name}, {at} ({why})")));
                            break;
                        }
                        if let Err(e) = one(&raw, &mut d) {
                            d.err = Some(e.context(name.clone()));
                            break;
                        }
                    }
                }
                Ok(d)
            },
            |d: Done| {
                progress.add(d.recs.len() as u64);
                let mut ok_end = 0;
                // the index's span of each record written (its rlen as read)
                let mut sp: Vec<(i64, i64)> = Vec::new();
                let mut fail = None;
                for (i, &(rid, pos, end)) in d.recs.iter().enumerate() {
                    let chrom = || String::from_utf8_lossy(out_h.contig_name(rid.max(0) as usize).unwrap_or(b"?")).into_owned();
                    if rid != prev_rid {
                        prev_pos = -1;
                        if seen.get(rid as usize).copied().unwrap_or(false) {
                            fail = Some(anyhow!("{name}: the chromosome block {} is not contiguous (bcftools concat -a joins such files)", chrom()));
                            break;
                        }
                    }
                    // bcftools 1.25 compares with the block's start (-1),
                    // as it never keeps the last position (BCF-42): only a
                    // negative position is refused
                    if pos < -1 {
                        fail = Some(anyhow!("{name}: the chromosome block {} is not sorted (position {})", chrom(), pos + 1));
                        break;
                    }
                    if prev_pos > pos {
                        unsorted += 1;
                        if first_unsorted.is_none() {
                            first_unsorted = Some(format!("{}:{} in {name}", chrom(), pos + 1));
                        }
                    }
                    if let Some(s) = seen.get_mut(rid as usize) {
                        *s = true;
                    }
                    prev_rid = rid;
                    prev_pos = pos;
                    ok_end = end;
                    if spans && !raw_path {
                        sp.push((pos, pos + d.rlens[i]));
                    }
                    n_records += 1;
                }
                out.spans(&sp);
                out.write_all(&d.out[..ok_end]).with_context(wrote)?;
                match fail.or(d.err) {
                    Some(e) => Err(e),
                    None => Ok(()),
                }
            },
        )?;
    }
    progress.finish();
    out.finish().with_context(wrote)?;
    Ok(ConcatSummary { files: inputs.len(), records: n_records, warnings, unsorted, first_unsorted, path })
}

/// BGZF: a gzip member with the BC subfield (htslib's `check_header`).
fn is_bgzf_block(h: &[u8]) -> bool {
    h.len() >= 18 && h[0] == 31 && h[1] == 139 && h[2] == 8 && h[3] & 4 != 0 && h[10..12] == [6, 0] && h[12..14] == *b"BC" && h[14..16] == [2, 0]
}

/// Reads BGZF blocks as they are.
struct Blocks {
    r: BufReader<File>,
    name: String,
    dec: libdeflater::Decompressor,
}

impl Blocks {
    /// The next block's bytes, or None at the end of the file.
    fn next(&mut self, buf: &mut Vec<u8>) -> Result<bool> {
        buf.clear();
        buf.resize(18, 0);
        let mut got = 0;
        while got < 18 {
            let n = self.r.read(&mut buf[got..])?;
            if n == 0 {
                if got == 0 {
                    return Ok(false);
                }
                break;
            }
            got += n;
        }
        if got != 18 || !is_bgzf_block(buf) {
            bail!("could not parse the header of a BGZF block in {}", self.name);
        }
        let size = u16::from_le_bytes([buf[16], buf[17]]) as usize + 1;
        if size < 18 + 8 {
            bail!("a malformed BGZF block in {} (size {size})", self.name);
        }
        buf.resize(size, 0);
        self.r.read_exact(&mut buf[18..]).with_context(|| format!("a BGZF block cut short in {}", self.name))?;
        Ok(true)
    }

    /// Appends a block's data to `out`, checked as htslib checks it: at
    /// most 64 KiB (the size its footer gives is read only then), and its
    /// CRC32.
    fn inflate(&mut self, block: &[u8], out: &mut Vec<u8>) -> Result<()> {
        let n = block.len();
        let isize = le_u32(block, n - 4) as usize;
        if isize > 1 << 16 {
            bail!("a damaged BGZF block in {} (it claims {isize} bytes; BGZF blocks hold at most 65536)", self.name);
        }
        let at = out.len();
        out.resize(at + isize, 0);
        let got = self.dec.deflate_decompress(&block[18..n - 8], &mut out[at..]);
        if got.ok() != Some(isize) || libdeflater::crc32(&out[at..]) != le_u32(block, n - 8) {
            out.truncate(at);
            bail!("a damaged BGZF block in {}", self.name);
        }
        Ok(())
    }
}

/// The input's format and whether it is BGZF, from its first bytes.
fn sniff(path: &Path) -> Result<(bool, bool)> {
    let f = File::open(path).with_context(|| format!("cannot open {}", path.display()))?;
    let mut b = Blocks { r: BufReader::with_capacity(1 << 16, f), name: path.display().to_string(), dec: libdeflater::Decompressor::new() };
    let mut block = Vec::new();
    if let Ok(true) = b.next(&mut block) {
        let mut data = Vec::new();
        b.inflate(&block, &mut data)?;
        return Ok((data.starts_with(b"BCF"), true));
    }
    let (_, is_bcf) = open_sniffed(path, 1)?;
    Ok((is_bcf, false))
}

fn naive(inputs: &[PathBuf], output: &Path, opts: &ConcatOpts) -> Result<ConcatSummary> {
    if !opts.naive_force {
        let (_, h0) = open(&inputs[0], 1, opts.chunk)?;
        for p in &inputs[1..] {
            let (_, h) = open(p, 1, opts.chunk)?;
            if h0.samples().len() != h.samples().len() {
                bail!("cannot join, other numbers of samples: {} in {}, {} in {}", h0.samples().len(), inputs[0].display(), h.samples().len(), p.display());
            }
            if h0.samples() != h.samples() {
                bail!("cannot join, other samples in {} than in {}", p.display(), inputs[0].display());
            }
            if !sniff(p)?.1 {
                bail!("{}: --naive joins only BGZF VCF or BCF", p.display());
            }
            for (a, b, an, bn) in [(&h0, &h, &inputs[0], p), (&h, &h0, p, &inputs[0])] {
                for (what, id, idx) in a.dict_lines() {
                    let Some(other) = b.dict_idx(what, id) else {
                        bail!("cannot use --naive, incompatible headers: {what}/{} is not in {}", String::from_utf8_lossy(id), bn.display());
                    };
                    if other != idx {
                        bail!(
                            "cannot use --naive (--naive-force would), {what}/{} is numbered otherwise in {} than in {}",
                            String::from_utf8_lossy(id),
                            an.display(),
                            bn.display()
                        );
                    }
                }
            }
        }
    }
    let (mut w, ..) = open_output(output, Some(false), Some(false))?;
    let path = (output.as_os_str() != "-").then(|| output.to_path_buf());
    let level = htslib_level(6);
    let mut kinds = 0;
    let mut block = Vec::new();
    let mut data = Vec::new();
    let mut gz = Vec::new();
    for (i, p) in inputs.iter().enumerate() {
        let (is_bcf, bgzf) = sniff(p)?;
        if !bgzf {
            bail!("{}: --naive joins only BGZF VCF or BCF", p.display());
        }
        kinds |= if is_bcf { 2 } else { 1 };
        if kinds == 3 {
            bail!("{}: --naive joins files of one type, all BCF or all VCF", p.display());
        }
        if opts.explicit_type {
            if opts.bcf != Some(is_bcf) {
                bail!("--naive writes the inputs' type: -O {} for these", if is_bcf { "b" } else { "z" });
            }
            if opts.bgzf != Some(true) {
                bail!("--naive writes BGZF, as the inputs are: -O {} for these", if is_bcf { "b" } else { "z" });
            }
        }
        let f = File::open(p).with_context(|| format!("cannot open {}", p.display()))?;
        let mut b = Blocks { r: BufReader::with_capacity(1 << 20, f), name: p.display().to_string(), dec: libdeflater::Decompressor::new() };
        // decompress until the header ends; the rest of that block is
        // written again, without the header after the first file
        data.clear();
        let head_end = loop {
            if !b.next(&mut block)? {
                bail!("{}: the file ends inside its header", p.display());
            }
            b.inflate(&block, &mut data)?;
            if is_bcf {
                if data.len() >= 9 {
                    if &data[..5] != b"BCF\x02\x02" {
                        bail!("{}: not BCF 2.2", p.display());
                    }
                    let end = 9 + le_u32(&data, 5) as usize;
                    if data.len() >= end {
                        break end;
                    }
                }
            } else {
                if data.first().is_some_and(|&c| c != b'#') {
                    bail!("{}: could not parse the header, expected '#'", p.display());
                }
                // the header ends at the first line not starting with '#'
                let mut at = 0;
                let mut found = None;
                while let Some(nl) = memchr::memchr(b'\n', &data[at..]) {
                    let next = at + nl + 1;
                    if next < data.len() && data[next] != b'#' {
                        found = Some(next);
                        break;
                    }
                    if next >= data.len() {
                        break;
                    }
                    at = next;
                }
                if let Some(e) = found {
                    break e;
                }
            }
            if block.len() == 28 {
                // the EOF block: a file of a header only
                break data.len();
            }
        };
        gz.clear();
        let mut plain = Vec::new();
        if i == 0 {
            plain.extend_from_slice(&data[..head_end]);
        }
        plain.extend_from_slice(&data[head_end..]);
        if !plain.is_empty() {
            mmio::bgzf::compress(&plain, level, &mut gz);
        }
        w.write_all(&gz).with_context(|| "cannot write the output".to_string())?;
        while b.next(&mut block)? {
            if block.as_slice() == mmio::bgzf::EOF {
                continue;
            }
            w.write_all(&block).with_context(|| "cannot write the output".to_string())?;
        }
    }
    w.write_all(&mmio::bgzf::EOF)?;
    w.flush()?;
    Ok(ConcatSummary { files: inputs.len(), path, ..ConcatSummary::default() })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pos_is_read_as_strtol_reads_it() {
        assert_eq!(raw_pos(b"5\t.\tA"), Some(4));
        assert_eq!(raw_pos(b" 7x\t."), Some(6));
        assert_eq!(raw_pos(b"+8\t."), Some(7));
        assert_eq!(raw_pos(b"-3\t"), Some(-4));
        assert_eq!(raw_pos(b"abc\t"), None);
        assert_eq!(raw_pos(b"\t5"), Some(4), "strtol skips white space, tabs too");
        assert_eq!(raw_pos(b""), None);
    }

    #[test]
    fn keys_keep_their_width_or_are_encoded_again() {
        // INFO key 5 (int8) to 3: in place
        let field = [0x11, 5, 0x11, 9];
        let mut out = Vec::new();
        let tr: Vec<i32> = (0..300).map(|i| if i == 5 { 3 } else if i == 6 { 200 } else { i }).collect();
        assert!(!put_key(&field, 5, 1, 1, &field[3..], &tr, &mut out));
        assert_eq!(out, [0x11, 3, 0x11, 9]);
        // key 6 to 200: int16, encoded again
        out.clear();
        let field = [0x11, 6, 0x11, 9];
        assert!(put_key(&field, 6, 1, 1, &field[3..], &tr, &mut out));
        assert_eq!(out, [0x12, 200, 0, 0x11, 9]);
    }
}
