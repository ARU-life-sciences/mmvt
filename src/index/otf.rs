//! Indexing mmvt's own BGZF output while it is written, as
//! `bcftools --write-index` does: where the index goes, what each record
//! adds (a VCF line's span from htslib's `rlen`, a BCF record's from its
//! fixed fields), and the record's virtual offset once
//! [`crate::bgzf::BlockWriter`] knows its block's place.

use super::build::{self, IndexBuilder, IndexFormat};
use crate::bcf::{BcfHeader, Encoder, LiveHeader};
use crate::bgzf::{BlockWriter, Pos};
use anyhow::{Result, bail};
use std::collections::VecDeque;
use std::io;
use std::path::{Path, PathBuf};

/// htslib's `HTS_IDX_DELIM`: `out.vcf.gz##idx##name.csi` names the index.
pub(crate) const IDX_DELIM: &str = "##idx##";

/// The file to write before `##idx##` in an output name (all of it if none).
pub(crate) fn data_path(output: &Path) -> PathBuf {
    let s = output.to_string_lossy();
    match s.find(IDX_DELIM) {
        Some(i) => PathBuf::from(&s[..i]),
        None => output.to_path_buf(),
    }
}

/// Where an index goes, and which.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct Target {
    pub path: PathBuf,
    pub format: IndexFormat,
}

/// Where bcftools 1.25 writes the index `--write-index=FMT` asks for
/// (`init_index2`): `OUT.csi` or `OUT.tbi`, or the name after `##idx##`;
/// tabix only for BGZF VCF (and always for a name ending `.tbi`), else
/// CSI. Refuses stdout and uncompressed output, as bcftools does (with
/// "failed to initialise index"), but before anything is written.
pub(crate) fn target(output: &Path, format: IndexFormat, bcf: bool, bgzf: bool) -> Result<Target> {
    let s = output.to_string_lossy();
    if s.is_empty() || s == "-" {
        bail!("--write-index needs an output file (-o), not stdout");
    }
    if !bgzf {
        bail!("--write-index needs compressed output (-O z or -O b): {} would not be BGZF", data_path(output).display());
    }
    let mut tbi = format == IndexFormat::Tbi && !bcf;
    let path = match s.find(IDX_DELIM) {
        Some(i) => {
            let name = &s[i + IDX_DELIM.len()..];
            if name.ends_with(".tbi") {
                tbi = true;
            }
            PathBuf::from(name)
        }
        None => PathBuf::from(format!("{s}.{}", if tbi { "tbi" } else { "csi" })),
    };
    Ok(Target { path, format: if tbi && !bcf { IndexFormat::Tbi } else { IndexFormat::Csi } })
}

/// The builder bcftools makes for a BGZF VCF with this header
/// (`vcf_idx_init`).
fn vcf_builder(format: IndexFormat, hdr: &BcfHeader) -> IndexBuilder {
    let (min_shift, depth) = match format {
        IndexFormat::Tbi => (14, 5),
        IndexFormat::Csi => build::vcf_csi_settings(lengths(hdr)),
    };
    IndexBuilder::new(format, min_shift, depth, 0).tabix(build::vcf_tabix_conf())
}

/// The builder bcftools makes for a BCF with this header (`bcf_idx_init`).
fn bcf_builder(hdr: &BcfHeader) -> IndexBuilder {
    let (min_shift, depth) = build::bcf_csi_settings(lengths(hdr));
    let nids = (0..hdr.n_contigs()).filter(|&i| hdr.contig_name(i).is_some()).count();
    IndexBuilder::new(IndexFormat::Csi, min_shift, depth, 0).with_refs(nids)
}

fn lengths(hdr: &BcfHeader) -> Vec<u64> {
    (0..hdr.n_contigs()).filter_map(|i| hdr.contig_len(i)).collect()
}

/// A VCF line's sequence name and its span `[beg, end)` as htslib indexes
/// it: POS - 1, plus `rlen` (`get_rlen` on the record `vcf_parse` makes).
struct VcfKeys {
    /// the header text, until the first record
    text: Vec<u8>,
    live: Option<LiveHeader>,
    enc: Encoder,
    scratch: Vec<u8>,
}

impl VcfKeys {
    fn key<'l>(&mut self, line: &'l [u8]) -> io::Result<(&'l [u8], i64, i64)> {
        let mut f = line.splitn(9, |&c| c == b'\t');
        let chrom = f.next().unwrap_or_default();
        let pos_s = f.next().unwrap_or_default();
        let mut pos: u64 = 0;
        if pos_s.is_empty() || !pos_s.iter().all(u8::is_ascii_digit) || pos_s.len() > 18 {
            return Err(io::Error::other(format!(
                "cannot index the line at {}:{}: the position is not a number",
                String::from_utf8_lossy(chrom),
                String::from_utf8_lossy(pos_s)
            )));
        }
        for &c in pos_s {
            pos = pos * 10 + (c - b'0') as u64;
        }
        let pos = pos as i64 - 1;
        let _id = f.next();
        let refa = f.next().unwrap_or_default();
        let alt = f.next().unwrap_or_default();
        let (_qual, _filter) = (f.next(), f.next());
        let info = f.next().unwrap_or_default();
        let simple = !alt.contains(&b'<') && memchr::memmem::find(info, b"END").is_none();
        let rlen = if simple { (refa.len() as i64).max(1) } else { self.rlen(line, pos, refa.len() as i64) };
        Ok((chrom, pos, pos + rlen))
    }

    /// `get_rlen` on the line encoded as BCF against the header (with the
    /// lines htslib adds for names it lacks).
    fn rlen(&mut self, line: &[u8], pos: i64, ref_len: i64) -> i64 {
        let Some(live) = &mut self.live else { return ref_len.max(1) };
        self.scratch.clear();
        if live.encode(&mut self.enc, line, &mut self.scratch).is_err() || self.scratch.len() < 32 {
            return ref_len.max(1);
        }
        let s = &self.scratch;
        let l_shared = u32::from_le_bytes([s[0], s[1], s[2], s[3]]) as usize;
        if 8 + l_shared > s.len() || l_shared < 24 {
            return ref_len.max(1);
        }
        crate::bcf::get_rlen(
            live.header(),
            pos,
            u16::from_le_bytes([s[26], s[27]]) as usize,
            u16::from_le_bytes([s[24], s[25]]) as usize,
            (u32::from_le_bytes([s[28], s[29], s[30], s[31]]) & 0xff_ffff) as usize,
            s[31] as usize,
            &s[32..8 + l_shared],
            &s[8 + l_shared..],
        )
    }
}

/// A record waiting for its block's place: (sequence, start, end, where).
type Pending = (usize, i64, i64, Pos);

/// The index of a BGZF output being written. See the [module docs](self).
pub(crate) struct Otf {
    target: Target,
    builder: Option<IndexBuilder>,
    vcf: Option<VcfKeys>,
    /// spans of VCF lines to come, from the records they were formatted
    /// from ([`Otf::give`]), in place of reading them from the text (None:
    /// read that line's)
    given: VecDeque<Option<(i64, i64)>>,
    pending: VecDeque<Pending>,
    /// where the records start (after the header)
    first: Option<Pos>,
    started: bool,
}

impl Otf {
    /// For VCF text: the header comes through [`Otf::header_text`].
    pub(crate) fn vcf(target: Target) -> Otf {
        Otf {
            target,
            builder: None,
            vcf: Some(VcfKeys { text: Vec::new(), live: None, enc: Encoder::new(), scratch: Vec::new() }),
            given: VecDeque::new(),
            pending: VecDeque::new(),
            first: None,
            started: false,
        }
    }

    /// For BCF with header `hdr`, whose records start at `first`.
    pub(crate) fn bcf(target: Target, hdr: &BcfHeader, first: Pos) -> Otf {
        Otf {
            target,
            builder: Some(bcf_builder(hdr)),
            vcf: None,
            given: VecDeque::new(),
            pending: VecDeque::new(),
            first: Some(first),
            started: false,
        }
    }

    /// Header text of a VCF, as it is written.
    pub(crate) fn header_text(&mut self, b: &[u8]) {
        if let Some(v) = &mut self.vcf
            && v.live.is_none()
        {
            v.text.extend_from_slice(b);
        }
    }

    /// The VCF header ended; records start at `first`.
    pub(crate) fn header_end(&mut self, first: Pos) -> io::Result<()> {
        let Some(v) = &mut self.vcf else { return Ok(()) };
        if v.live.is_some() {
            return Ok(());
        }
        let hdr = BcfHeader::parse(&v.text).map_err(|e| io::Error::other(format!("cannot index: {e:#}")))?;
        self.builder = Some(vcf_builder(self.target.format, &hdr));
        v.live = Some(LiveHeader::new(hdr));
        v.text = Vec::new();
        self.first = Some(first);
        Ok(())
    }

    fn check(&mut self, tid: usize, beg: i64, end: i64, at: Pos) -> io::Result<()> {
        let b = self.builder.as_mut().expect("made at the header's end");
        b.check(tid, beg, end)
            .map_err(|e| io::Error::other(format!("cannot index {}: {e}", self.target.path.display())))?;
        self.pending.push_back((tid, beg, end, at));
        Ok(())
    }

    /// Whether this indexes VCF text (and takes [`Otf::give`]).
    pub(crate) fn is_vcf(&self) -> bool {
        self.vcf.is_some()
    }

    /// The spans `[pos, pos + rlen)` of the next VCF lines, from the records
    /// they are formatted from, as htslib's `vcf_write` indexes them: the
    /// record's `rlen` as it is in memory, which the text may not give
    /// (bcftools keeps the `rlen` of a BCF record, and of a record whose
    /// samples it subsets, as read). Every record line written after must
    /// have one.
    pub(crate) fn give(&mut self, spans: &[(i64, i64)]) {
        if self.vcf.is_some() {
            self.given.extend(spans.iter().copied().map(Some));
        }
    }

    /// [`Otf::give`] for the next VCF line alone; None reads its span from
    /// the text. Give one for each record line written after, or none.
    pub(crate) fn give_one(&mut self, span: Option<(i64, i64)>) {
        if self.vcf.is_some() {
            self.given.push_back(span);
        }
    }

    /// A VCF line (without its newline) written at `at`.
    pub(crate) fn vcf_line(&mut self, line: &[u8], at: Pos) -> io::Result<()> {
        if self.builder.is_none() {
            self.header_end(at)?;
        }
        let v = self.vcf.as_mut().expect("a VCF index");
        let (name, beg, end) = match self.given.pop_front().flatten() {
            Some((beg, end)) => (line.split(|&c| c == b'\t').next().unwrap_or_default(), beg, end),
            None => v.key(line)?,
        };
        let tid = self.builder.as_mut().expect("made at the header's end").tid_of(name);
        self.check(tid, beg, end, at)
    }

    /// A BCF record written at `at`, from its fixed fields.
    pub(crate) fn bcf_record(&mut self, rid: i32, pos: i64, rlen: i64, at: Pos) -> io::Result<()> {
        let Ok(tid) = usize::try_from(rid) else {
            return Err(io::Error::other(format!("cannot index {}: a record without a contig", self.target.path.display())));
        };
        self.check(tid, pos, pos + rlen, at)
    }

    /// Adds the records whose blocks are written by now.
    pub(crate) fn resolve(&mut self, w: &mut BlockWriter) {
        let Some(b) = self.builder.as_mut() else { return };
        while let Some(&(tid, beg, end, at)) = self.pending.front() {
            let Some(c) = w.coffset(at.block) else { break };
            if !self.started {
                let first = self.first.unwrap_or(at);
                let Some(c0) = w.coffset(first.block) else { break };
                b.set_offset0(c0 << 16 | first.within as u64);
                self.started = true;
            }
            let voff = c << 16 | at.within as u64;
            b.amend_last(voff);
            b.add(tid, beg, end, voff);
            self.pending.pop_front();
        }
        if self.started {
            let keep = self.pending.front().map_or(w.tell().block, |p| p.3.block);
            w.forget_before(keep);
        }
    }

    /// After the writer finished (`total` compressed bytes before the end
    /// block): adds what is left and gives the index to write.
    pub(crate) fn finish(mut self, w: &mut BlockWriter, total: u64) -> io::Result<Finished> {
        if self.builder.is_none() {
            // a VCF without records
            self.header_end(w.tell())?;
        }
        self.resolve(w);
        if !self.pending.is_empty() {
            return Err(io::Error::other("BGZF blocks unaccounted for while indexing"));
        }
        let mut b = self.builder.take().expect("made at the header's end");
        if !self.started {
            let first = self.first.unwrap_or(Pos { block: 0, within: 0 });
            let c0 = w.coffset(first.block).unwrap_or(total);
            b.set_offset0(c0 << 16 | first.within as u64);
        }
        let end = total << 16;
        b.amend_last(end);
        Ok(Finished { target: self.target, builder: b, end })
    }
}

/// An index whose records are all in: [`Finished::write`] writes it.
pub(crate) struct Finished {
    target: Target,
    builder: IndexBuilder,
    end: u64,
}

impl Finished {
    /// Writes the index, every offset moved by `shift` bytes (the data
    /// moved: the header was written again).
    pub(crate) fn write(self, shift: i64) -> Result<()> {
        for name in self.builder.repeated() {
            mmio::log::warn!(
                "{} comes back after other sequences: as bcftools 1.25 does, the index lists it twice, and a region query finds only its first block (BCF-85)",
                String::from_utf8_lossy(name)
            );
        }
        let bytes = self.builder.finish_shifted(self.end, shift);
        build::write_file(&self.target.path, &bytes)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn targets_are_named_as_bcftools_names_them() {
        let t = |o: &str, f, bcf, z| target(Path::new(o), f, bcf, z).map(|t| (t.path.to_string_lossy().into_owned(), t.format));
        use IndexFormat::{Csi, Tbi};
        assert_eq!(t("a.vcf.gz", Csi, false, true).unwrap(), ("a.vcf.gz.csi".into(), Csi));
        assert_eq!(t("a.vcf.gz", Tbi, false, true).unwrap(), ("a.vcf.gz.tbi".into(), Tbi));
        // tabix is for VCF only: a BCF gets a CSI
        assert_eq!(t("a.bcf", Tbi, true, true).unwrap(), ("a.bcf.csi".into(), Csi));
        assert_eq!(t("a.vcf.gz##idx##b.tbi", Csi, false, true).unwrap(), ("b.tbi".into(), Tbi));
        assert_eq!(t("a.vcf.gz##idx##b.csi", Tbi, false, true).unwrap(), ("b.csi".into(), Tbi));
        assert_eq!(t("c.bcf##idx##d.tbi", Csi, true, true).unwrap(), ("d.tbi".into(), Csi));
        assert!(t("-", Csi, false, true).is_err());
        assert!(t("a.vcf", Csi, false, false).is_err());
        assert_eq!(data_path(Path::new("a.vcf.gz##idx##b.csi")), Path::new("a.vcf.gz"));
    }
}
