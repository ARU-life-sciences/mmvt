//! BCF 2.2, read and written as htslib 1.25 reads and writes it.
//!
//! - [`BcfHeader`]: the header and its dictionaries, as `bcf_hdr_parse`
//!   builds them: FILTER, INFO and FORMAT names share one numbering
//!   (`PASS` is 0), contigs have their own, both following `IDX=`
//!   attributes where the header has them; duplicate lines dropped.
//! - [`BcfReader`]: the header, then chunks of whole records (BGZF,
//!   level-0 BGZF as `-O u` writes, or raw; file or stdin).
//! - [`BcfRecord`]: a checked, typed view of one record, borrowing its
//!   bytes: CHROM as a contig number, POS, rlen, QUAL, ID, alleles,
//!   FILTER numbers, and INFO and FORMAT fields as typed arrays ([`Values`])
//!   whose missing values and vector-end padding are told apart ([`Int`],
//!   [`Float`]).
//! - [`format_record`]: a record as the VCF line htslib's `vcf_format`
//!   writes.
//! - [`Encoder`]: a VCF line as the BCF record `vcf_parse` and `bcf_write`
//!   make of it.
//!
//! Where htslib would invent a header line for a contig, FILTER, INFO or
//! FORMAT name the header lacks, [`Encoder::encode`] fails with
//! [`Undeclared`]; [`LiveHeader`] adds the line htslib assumes and encodes
//! again, so that a writer can put the lines into the header it writes
//! (`mmvt view` and `mmvt norm` do).
//!
//! To write BCF, give [`crate::Writer`] a `.bcf` name or set
//! [`crate::WriterOpts::bcf`]; `mmvt norm` and [`crate::normalise_file`]
//! read BCF and write it, and [`crate::convert_file`] converts (`mmvt view`).
//! docs/bcf.md has the details and where mmvt differs from htslib.
//!
//! ```
//! use mmvt::bcf::{BcfHeader, BcfRecord, Encoder, Int, format_record, gt_allele};
//!
//! let text = [
//!     "##fileformat=VCFv4.3",
//!     "##contig=<ID=chr1,length=1000>",
//!     "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">",
//!     "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">",
//!     "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\n",
//! ];
//! let hdr = BcfHeader::parse(text.join("\n").as_bytes())?;
//! let line = b"chr1\t5\trs1\tA\tG,T\t30\tPASS\tDP=14\tGT\t1|2";
//! let mut raw = Vec::new();
//! Encoder::new().encode(&hdr, line, &mut raw)?; // as bcf_write writes it
//!
//! let rec = BcfRecord::parse(&raw, &hdr)?;
//! assert_eq!((hdr.contig_name(rec.rid() as usize), rec.pos()), (Some(&b"chr1"[..]), 4)); // POS 0-based
//! assert_eq!(rec.alleles().collect::<Vec<_>>(), [&b"A"[..], b"G", b"T"]);
//! let dp = hdr.tag_id(b"DP");
//! let depth = rec.info().find(|f| Some(f.key) == dp).and_then(|f| f.values.int(0));
//! assert_eq!(depth, Some(Int::Value(14)));
//! // GT of sample 0: alleles 1 and 2, phased (htslib marks the first
//! // allele phased too when every other one is)
//! let gt = rec.format().next().unwrap();
//! let alleles: Vec<_> = (0..gt.n).filter_map(|i| gt.sample(0).raw_int(i)).map(gt_allele).collect();
//! assert_eq!(alleles, [(Some(1), true), (Some(2), true)]);
//!
//! let mut text = Vec::new();
//! format_record(&rec, &hdr, &mut text)?; // as vcf_format writes it
//! assert_eq!(text, line);
//! # Ok::<(), anyhow::Error>(())
//! ```

mod encode;
mod format;
mod header;
mod read;
mod record;
pub(crate) mod strnum;
mod undeclared;
mod write;

pub use encode::Encoder;
pub(crate) use encode::{Patch, enc_int1, enc_size, enc_vchar, enc_vint, nul_in_samples, patch_record, put_fixed};
pub use format::{format_record, format_sites};
pub(crate) use format::{fmt_gt, format_samples};
pub use header::{BcfHeader, TagDef, TagNumber, TagType};
pub use read::{BcfReader, MAGIC, records};
pub use undeclared::{LiveHeader, Missing, Undeclared};
pub(crate) use undeclared::{Snapshot, bcf_sink, raw_at, rewrite_header};
pub(crate) use read::{read_full, record_len};
pub use record::{
    BT_CHAR, BT_FLOAT, BT_INT8, BT_INT16, BT_INT32, BT_INT64, BT_NULL, BcfRecord, FLOAT_END, FLOAT_MISSING,
    FormatField, Float, InfoField, Int, Kind, Values, gt_allele,
};
pub(crate) use record::{
    FIXED, INT8_END, INT8_MISSING, INT16_END, INT16_MISSING, INT32_END, INT32_MISSING, RawField, dec_size, dec_typed_int1,
    get_rlen, shift, update_phasing,
};
pub use write::{header_bytes, htslib_level, is_bcf_name};
pub(crate) use write::sink;
