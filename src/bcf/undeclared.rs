//! Names a VCF line uses that its header doesn't define, and the header
//! lines htslib assumes for them.
//!
//! When a record names a contig, FILTER, INFO or FORMAT tag its header
//! lacks, htslib 1.25's `vcf_parse` warns and adds a line to the header it
//! reads with (`fix_chromosome`, `vcf_parse_filter`, `vcf_parse_info`,
//! `vcf_parse_format_dict2`), then encodes the record against it:
//!
//! ```text
//! ##contig=<ID=X>
//! ##FILTER=<ID=X,Description="Dummy">
//! ##INFO=<ID=X,Number=1,Type=String,Description="Dummy">
//! ##FORMAT=<ID=X,Number=1,Type=String,Description="Dummy">
//! ```
//!
//! By then bcftools has written its own header, so its VCF lacks the line
//! (which htslib can read again, assuming it once more) and its BCF names a
//! number its header doesn't define, which `bcftools view -O b` refuses to
//! write and `bcftools norm -O b` writes anyway (notes/bcftools_repros.md,
//! BCF-03). [`LiveHeader`] adds the same lines, numbered in the order the
//! records first use the names, and notes which of them the records written
//! use, so that a BCF writer can put those into the header it writes
//! ([`LiveHeader::out_header`]; docs/bcf.md, "Tags missing from the
//! header"). A line no record written uses is left out, as bcftools leaves
//! all of them out, so output bcftools can write comes out as its does.

use super::{BcfHeader, BcfRecord, Encoder, header_bytes};
use crate::writer::Sink;
use anyhow::{Result, bail};
use std::fmt;
use std::fs::File;
use std::io::{self, Seek, SeekFrom, Write};
use std::path::Path;
use std::sync::{Arc, PoisonError, RwLock};

/// What kind of name a header lacks.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Missing {
    Contig,
    Filter,
    Info,
    Format,
}

impl Missing {
    /// `contig`, `FILTER`, `INFO` or `FORMAT`.
    pub fn word(self) -> &'static str {
        match self {
            Missing::Contig => "contig",
            Missing::Filter => "FILTER",
            Missing::Info => "INFO",
            Missing::Format => "FORMAT",
        }
    }
}

/// A contig, FILTER, INFO or FORMAT name a VCF line uses that the header
/// doesn't define (as htslib decides it: an INFO name defined only as a
/// FORMAT tag is missing as INFO; a FILTER name is missing only when no
/// line of any kind has it). [`Encoder::encode`] fails with this error,
/// which a caller can find with `anyhow::Error::downcast_ref`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Undeclared {
    pub what: Missing,
    pub name: Vec<u8>,
}

impl Undeclared {
    pub(crate) fn new(what: Missing, name: &[u8]) -> Undeclared {
        Undeclared { what, name: name.to_vec() }
    }

    /// The header line htslib 1.25 adds for the name (without a newline).
    pub fn header_line(&self) -> Vec<u8> {
        let (pre, post): (&[u8], &[u8]) = match self.what {
            Missing::Contig => (b"##contig=<ID=", b">"),
            Missing::Filter => (b"##FILTER=<ID=", b",Description=\"Dummy\">"),
            Missing::Info => (b"##INFO=<ID=", b",Number=1,Type=String,Description=\"Dummy\">"),
            Missing::Format => (b"##FORMAT=<ID=", b",Number=1,Type=String,Description=\"Dummy\">"),
        };
        [pre, &self.name, post].concat()
    }

    /// Whether `hdr` defines the name as htslib's lookup would find it.
    fn defined_in(&self, hdr: &BcfHeader) -> bool {
        match self.what {
            Missing::Contig => hdr.contig_id(&self.name).is_some(),
            Missing::Filter => hdr.tag_id(&self.name).is_some(),
            Missing::Info => hdr.tag_id(&self.name).and_then(|i| hdr.info(i)).is_some(),
            Missing::Format => hdr.tag_id(&self.name).and_then(|i| hdr.format(i)).is_some(),
        }
    }
}

impl fmt::Display for Undeclared {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{} {} is not in the header (add a header line for it)", self.what.word(), String::from_utf8_lossy(&self.name))
    }
}

impl std::error::Error for Undeclared {}

/// The header VCF lines are encoded against while a file is written: the
/// input's, plus the line htslib assumes for each name the header lacks,
/// added as the records first use them. Numbers once given never change,
/// so a record encoded against an earlier copy ([`LiveHeader::header`]
/// cloned) without error is encoded as it would be against this one.
#[derive(Clone, Debug)]
pub struct LiveHeader {
    hdr: BcfHeader,
    added: Vec<Undeclared>,
    /// what each added line defines (in `added`'s order)
    dummies: Vec<Dummy>,
    /// how many of `dummies` no record written has used yet
    unused: usize,
    /// a header went out that cannot be written again: a record using a
    /// line it lacks is an error
    frozen: bool,
}

/// The number an added line defines, of its kind, and whether a record
/// written has used it.
#[derive(Clone, Copy, Debug)]
struct Dummy {
    what: Missing,
    id: usize,
    used: bool,
}

impl LiveHeader {
    pub fn new(hdr: BcfHeader) -> LiveHeader {
        LiveHeader { hdr, added: Vec::new(), dummies: Vec::new(), unused: 0, frozen: false }
    }

    /// The header with the lines added so far.
    pub fn header(&self) -> &BcfHeader {
        &self.hdr
    }

    /// The names whose lines were added, in order.
    pub fn added(&self) -> &[Undeclared] {
        &self.added
    }

    /// Encodes `line` as [`Encoder::encode`] does, first adding the header
    /// line htslib assumes for each name the header lacks (in the order
    /// htslib meets them: CHROM, FILTER, INFO, FORMAT). Returns how many
    /// lines were added. A name whose line can't be added (one htslib
    /// can't add either, such as an INFO name with a comma) is an error.
    pub fn encode(&mut self, enc: &mut Encoder, line: &[u8], out: &mut Vec<u8>) -> Result<usize> {
        let start = out.len();
        let mut n = 0;
        loop {
            let e = match enc.encode(&self.hdr, line, out) {
                Ok(()) => return Ok(n),
                Err(e) => e,
            };
            out.truncate(start);
            let Some(u) = e.downcast_ref::<Undeclared>() else { return Err(e) };
            let u = u.clone();
            self.add(u)?;
            n += 1;
        }
    }

    fn add(&mut self, u: Undeclared) -> Result<()> {
        let line = u.header_line();
        self.hdr.append(&line)?;
        if !u.defined_in(&self.hdr) {
            bail!(
                "{} {} is not in the header, and the line htslib would assume for it ({}) does not define it",
                u.what.word(),
                String::from_utf8_lossy(&u.name),
                String::from_utf8_lossy(&line)
            );
        }
        let id = match u.what {
            Missing::Contig => self.hdr.contig_id(&u.name),
            _ => self.hdr.tag_id(&u.name),
        }
        .expect("just defined");
        self.dummies.push(Dummy { what: u.what, id, used: false });
        self.unused += 1;
        self.added.push(u);
        Ok(())
    }

    /// Notes the added lines that `rec` (a BCF record encoded against this
    /// header, to be written) uses: the contig, a FILTER, or an INFO or
    /// FORMAT key, each of the kind the line defines. Once the header has
    /// gone out ([`LiveHeader::freeze`]), a line it lacked that `rec` uses
    /// is an error.
    pub(crate) fn note(&mut self, rec: &[u8]) -> Result<()> {
        if self.unused == 0 {
            return Ok(());
        }
        let r = BcfRecord::parse(rec, &self.hdr)?;
        let flt = r.filters();
        for i in 0..self.dummies.len() {
            let d = self.dummies[i];
            if d.used {
                continue;
            }
            let uses = match d.what {
                Missing::Contig => usize::try_from(r.rid()).ok() == Some(d.id),
                Missing::Filter => (0..flt.len()).any(|k| flt.raw_int(k).and_then(|x| usize::try_from(x).ok()) == Some(d.id)),
                Missing::Info => r.info().any(|f| f.key == d.id),
                Missing::Format => r.format().any(|f| f.key == d.id),
            };
            if !uses {
                continue;
            }
            if self.frozen {
                bail!(
                    "{}: a record uses it after the BCF header was written to stdout without the line htslib assumes for it; \
                     write to a file (-o), whose header gets the line, or add the line to the input",
                    self.added[i]
                );
            }
            self.dummies[i].used = true;
            self.unused -= 1;
        }
        Ok(())
    }

    /// Whether some added line is not yet used by a record written.
    pub(crate) fn has_unused(&self) -> bool {
        self.unused > 0
    }

    /// Whether a record written uses an added line.
    pub(crate) fn uses_added(&self) -> bool {
        self.dummies.iter().any(|d| d.used)
    }

    /// The header is written and cannot be written again (stdout): from now
    /// on [`LiveHeader::note`] refuses a record using a line it lacks.
    pub(crate) fn freeze(&mut self) {
        self.frozen = true;
    }

    /// `base` (the header written, whose dictionary is the input's) with
    /// the added lines the records written so far use, each with its
    /// number (`IDX`), in the order they were added.
    pub(crate) fn out_header(&self, base: &BcfHeader) -> Result<BcfHeader> {
        let mut h = base.clone();
        for (u, d) in self.added.iter().zip(&self.dummies) {
            if !d.used {
                continue;
            }
            let mut line = u.header_line();
            line.pop();
            line.extend_from_slice(format!(",IDX={}>", d.id).as_bytes());
            h.append(&line)?;
            let id = match d.what {
                Missing::Contig => h.contig_id(&u.name),
                _ => h.tag_id(&u.name),
            };
            if id != Some(d.id) || !u.defined_in(&h) {
                bail!("{u}: the line htslib assumes for it cannot take number {} in the output header", d.id);
            }
        }
        Ok(h)
    }
}

/// `chr1:23` for a BCF record (its bytes), for messages.
pub(crate) fn raw_at(rec: &[u8], hdr: &BcfHeader) -> String {
    let int = |i: usize| rec.get(i..i + 4).map_or(-1, |b| i32::from_le_bytes([b[0], b[1], b[2], b[3]]));
    let chrom = usize::try_from(int(8)).ok().and_then(|r| hdr.contig_name(r)).unwrap_or(b"?");
    format!("{}:{}", String::from_utf8_lossy(chrom), i64::from(int(12)) + 1)
}

/// The header workers encode against: the sink's [`LiveHeader`] as it was
/// when a chunk started. Every number in it is final, so a record that
/// encodes against it encodes as against the sink's.
pub(crate) struct Snapshot(RwLock<Arc<BcfHeader>>);

impl Snapshot {
    pub(crate) fn new(h: &BcfHeader) -> Snapshot {
        Snapshot(RwLock::new(Arc::new(h.clone())))
    }

    pub(crate) fn get(&self) -> Arc<BcfHeader> {
        Arc::clone(&self.0.read().unwrap_or_else(PoisonError::into_inner))
    }

    pub(crate) fn set(&self, h: &BcfHeader) {
        *self.0.write().unwrap_or_else(PoisonError::into_inner) = Arc::new(h.clone());
    }
}

/// The header in BGZF blocks of its own, as htslib writes it.
fn header_blocks(hdr: &BcfHeader, level: u32) -> Vec<u8> {
    let mut blocks = Vec::new();
    mmio::bgzf::compress(&header_bytes(hdr), level, &mut blocks);
    blocks
}

/// [`super::sink`], also giving the length of the header's blocks (for
/// [`rewrite_header`]).
pub(crate) fn bcf_sink(mut w: Box<dyn Write + Send>, hdr: &BcfHeader, threads: usize, level: u32) -> io::Result<(Sink, u64)> {
    let blocks = header_blocks(hdr, level);
    w.write_all(&blocks)?;
    Ok((Sink::bgzf_records(w, threads, level, blocks.len() as u64), blocks.len() as u64))
}

/// Puts `hdr` in place of the header of the BCF file at `path`, whose first
/// `old_len` bytes are the old header's BGZF blocks: the new header and the
/// rest of the file go to a temporary file beside it (beside the file a
/// link points to), which then takes its place. Returns the new header's
/// length in blocks.
pub(crate) fn rewrite_header(path: &Path, old_len: u64, hdr: &BcfHeader, level: u32) -> Result<u64> {
    let target = std::fs::canonicalize(path)?;
    let name = target.file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default();
    let tmp = target.with_file_name(format!(".{name}.mmvt-{}.tmp", std::process::id()));
    let copy = || -> Result<u64> {
        let mut src = File::open(&target)?;
        src.seek(SeekFrom::Start(old_len))?;
        let mut dst = File::create_new(&tmp)?;
        let blocks = header_blocks(hdr, level);
        dst.write_all(&blocks)?;
        io::copy(&mut src, &mut dst)?;
        drop(dst);
        std::fs::set_permissions(&tmp, std::fs::metadata(&target)?.permissions())?;
        std::fs::rename(&tmp, &target)?;
        Ok(blocks.len() as u64)
    };
    let r = copy();
    if r.is_err() {
        let _ = std::fs::remove_file(&tmp);
    }
    r
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bcf::{BcfRecord, format_record};

    const H: &str = "##fileformat=VCFv4.3\n##contig=<ID=chr1,length=1000>\n\
                     ##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n\
                     ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
                     ##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Depths\">\n\
                     #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\n";

    #[test]
    fn lines_are_htslibs_and_numbered_in_order_of_first_use() {
        let mut live = LiveHeader::new(BcfHeader::parse(H.as_bytes()).unwrap());
        let mut enc = Encoder::new();
        let mut out = Vec::new();
        let line = b"chr2\t5\t.\tA\tG\t.\tq10;PASS\tDP=3;XX=4,5;AD=1;ZZ\tGT:YY:AD\t0/1:7,8:1,2";
        assert_eq!(live.encode(&mut enc, line, &mut out).unwrap(), 6);
        let names: Vec<_> = live.added().iter().map(|u| (u.what, String::from_utf8_lossy(&u.name).into_owned())).collect();
        let want = [
            (Missing::Contig, "chr2"),
            (Missing::Filter, "q10"),
            (Missing::Info, "XX"),
            (Missing::Info, "AD"),
            (Missing::Info, "ZZ"),
            (Missing::Format, "YY"),
        ];
        assert_eq!(names, want.map(|(w, n)| (w, n.to_string())));
        let h = live.header();
        // AD keeps its number: INFO joins the FORMAT definition
        assert_eq!(h.tag_id(b"AD"), Some(3));
        assert_eq!((h.tag_id(b"q10"), h.tag_id(b"XX"), h.tag_id(b"ZZ"), h.tag_id(b"YY")), (Some(4), Some(5), Some(6), Some(7)));
        assert_eq!(h.contig_id(b"chr2"), Some(1));
        let text = String::from_utf8(h.meta_text(true)).unwrap();
        assert!(text.ends_with(
            "##contig=<ID=chr2,IDX=1>\n##FILTER=<ID=q10,Description=\"Dummy\",IDX=4>\n\
             ##INFO=<ID=XX,Number=1,Type=String,Description=\"Dummy\",IDX=5>\n\
             ##INFO=<ID=AD,Number=1,Type=String,Description=\"Dummy\",IDX=3>\n\
             ##INFO=<ID=ZZ,Number=1,Type=String,Description=\"Dummy\",IDX=6>\n\
             ##FORMAT=<ID=YY,Number=1,Type=String,Description=\"Dummy\",IDX=7>\n"
        ));
        // the record reads back as the line
        let rec = BcfRecord::parse(&out, h).unwrap();
        let mut back = Vec::new();
        format_record(&rec, h, &mut back).unwrap();
        assert_eq!(back, line);
        // a second record adds nothing
        out.clear();
        assert_eq!(live.encode(&mut enc, line, &mut out).unwrap(), 0);
    }

    #[test]
    fn the_out_header_has_only_the_lines_records_written_use() {
        let base = BcfHeader::parse(H.as_bytes()).unwrap();
        let mut live = LiveHeader::new(base.clone());
        let mut enc = Encoder::new();
        let (mut a, mut b) = (Vec::new(), Vec::new());
        live.encode(&mut enc, b"chr2\t5\t.\tA\tG\t.\tq10\tXX=1\tGT\t0/1", &mut a).unwrap();
        live.encode(&mut enc, b"chr1\t9\t.\tA\tG\t.\t.\tZZ=2\tGT:YY\t0/1:3", &mut b).unwrap();
        assert!(live.has_unused() && !live.uses_added());
        // nothing written uses them: the header is the input's
        assert_eq!(live.out_header(&base).unwrap().meta_text(true), base.meta_text(true));
        // the second record written: its lines, with htslib's numbers
        live.note(&b).unwrap();
        assert!(live.uses_added() && live.has_unused());
        let text = String::from_utf8(live.out_header(&base).unwrap().meta_text(true)).unwrap();
        assert!(text.ends_with(
            "##INFO=<ID=ZZ,Number=1,Type=String,Description=\"Dummy\",IDX=6>\n\
             ##FORMAT=<ID=YY,Number=1,Type=String,Description=\"Dummy\",IDX=7>\n"
        ), "{text}");
        assert!(!text.contains("chr2") && !text.contains("q10") && !text.contains("XX"), "{text}");
        // once the header is out, a record that needs another line fails
        live.freeze();
        let e = live.note(&a).unwrap_err().to_string();
        assert!(e.contains("contig chr2") && e.contains("write to a file (-o)"), "{e}");
        assert_eq!(raw_at(&a, live.header()), "chr2:5");
    }

    #[test]
    fn a_name_htslib_cannot_add_is_an_error() {
        let mut live = LiveHeader::new(BcfHeader::parse(H.as_bytes()).unwrap());
        let mut out = Vec::new();
        let e = live.encode(&mut Encoder::new(), b"chr1\t5\t.\tA\tG\t.\t.\ta,b=1", &mut out).unwrap_err();
        assert!(e.to_string().contains("INFO a,b is not in the header"), "{e}");
        assert!(out.is_empty());
    }

    #[test]
    fn the_encoder_names_what_is_missing() {
        let h = BcfHeader::parse(H.as_bytes()).unwrap();
        let e = Encoder::new().encode(&h, b"chr1\t5\t.\tA\tG\t.\t.\tDP=1\tGT:QQ\t0/1:3", &mut Vec::new()).unwrap_err();
        assert_eq!(e.downcast_ref::<Undeclared>(), Some(&Undeclared::new(Missing::Format, b"QQ")));
        assert_eq!(e.to_string(), "FORMAT QQ is not in the header (add a header line for it)");
    }
}
