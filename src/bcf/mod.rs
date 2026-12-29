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
//! FORMAT name the header lacks, writing BCF is an error here: htslib's
//! BCF would refer to a line its header doesn't have.

mod encode;
mod format;
mod header;
mod read;
mod record;
pub(crate) mod strnum;
mod write;

pub use encode::Encoder;
pub(crate) use encode::{Patch, patch_record};
pub use format::format_record;
pub use header::{BcfHeader, TagDef, TagNumber, TagType};
pub use read::{BcfReader, MAGIC, records};
pub(crate) use read::read_full;
pub use record::{
    BT_CHAR, BT_FLOAT, BT_INT8, BT_INT16, BT_INT32, BT_INT64, BT_NULL, BcfRecord, FLOAT_END, FLOAT_MISSING,
    FormatField, Float, InfoField, Int, Kind, Values, gt_allele,
};
pub use write::{header_bytes, htslib_level, is_bcf_name};
pub(crate) use write::sink;
