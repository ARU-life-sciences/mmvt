//! # mmvt
//!
//! Reads and writes VCF 4.3 and BCF 2.2, and normalises variants against
//! the reference as `bcftools norm -f REF` does (left-aligned, trimmed,
//! REF checked), byte for byte. Part of the mm* family: the reference is read with
//! [mmft](https://docs.rs/mmft), BGZF is written by mm-io's parallel
//! writer, and each output carries mm-io's provenance record.
//!
//! - [`Header`] builds the header: `##contig` lines from the reference's
//!   index, INFO, FORMAT, FILTER and ALT definitions (the VCF
//!   specification's own ones by name), samples, the provenance line. It
//!   hands out keys for records to use.
//! - [`Record`] is one record, filled with typed values and formatted as
//!   htslib formats them, so `bcftools view` gives back the same bytes.
//! - [`Writer`] writes the header and records to plain text or BGZF,
//!   normalising them first when given a reference ([`WriterOpts`]).
//! - [`Normaliser`] normalises VCF lines one at a time (one per thread),
//!   and [`normalise_file`] a whole file on several threads (the `mmvt
//!   norm` command).
//! - [`Reader`] reads VCF (plain, gzip, BGZF, zstd) as bcftools reads it:
//!   records are views into its buffer with typed INFO and FORMAT values
//!   and a genotype matrix, one at a time or on several threads in order
//!   ([`reader`]).
//! - [`bcf`] reads and writes BCF 2.2 as htslib does: the header's
//!   dictionaries, a typed view of each record, VCF text from BCF and BCF
//!   from VCF text. `mmvt norm` reads BCF and writes it (`-O b`, `-O u`).
//! - [`region`] reads the records of an indexed BGZF VCF or BCF that lie
//!   in some regions, as `bcftools view -r`/`-R` picks them
//!   ([`Reader::query`], [`convert_regions`]).
//! - [`view`] subsets samples and filters records as `bcftools view` does
//!   (the `mmvt view` command's options), VCF or BCF in and out.
//!
//! ```
//! use mmvt::{Header, Record, Writer, WriterOpts};
//!
//! let mut h = Header::new();
//! let chr1 = h.contig("chr1", Some(248_956_422))?;
//! let end = h.std_info("END")?;
//! let svtype = h.std_info("SVTYPE")?;
//! h.std_alt("DEL")?;
//!
//! let mut w = Writer::to_writer(Box::new(Vec::new()), false, h, &WriterOpts::default())?;
//! let mut r = Record::new();
//! r.set_pos(chr1, 10_000);
//! r.set_alleles(b"N", &[b"<DEL>"])?;
//! r.info_int(end, 12_000);
//! r.info_str(svtype, b"DEL")?;
//! w.write(&r)?;
//! w.finish()?;
//! # Ok::<(), anyhow::Error>(())
//! ```
//!
//! - [`index`] builds a CSI or tabix index while BGZF is written, byte for
//!   byte as `bcftools --write-index` (htslib 1.25) builds it
//!   ([`WriterOpts::write_index`], [`index::IndexBuilder`]), and reads one.

pub mod bcf;
mod bgzf;
pub mod expr;
pub mod header;
pub mod index;
pub mod norm;
pub mod normops;
pub mod num;
mod par;
pub mod query;
pub mod reader;
pub mod record;
pub mod region;
pub mod run;
pub mod sort;
mod synced;
pub mod text;
pub mod view;
pub mod vcfconcat;
pub mod vcfsort;
pub mod writer;

pub use header::{Def, FilterKey, FormatKey, Header, InfoKey, Number, Type};
pub use norm::{AlleleCase, CheckRef, Facts, Normaliser, Outcome, Stats, Step};
pub use normops::{Collapse, Multiallelics, NormOps, RmDup, normalise_ops};
pub use query::{Query, QueryOpts, SampleList, query_file, query_files, query_list};
pub use reader::{Genotypes, Reader, ReaderOpts, RecordView};
pub use record::Record;
pub use run::{NormOpts, convert_file, convert_regions, normalise_file};
pub use vcfconcat::{ConcatOpts, ConcatSummary, concat_files};
pub use vcfsort::{SortOpts, SortSummary, sort_file};
pub use writer::{Summary, Writer, WriterOpts};

/// The bcftools version whose `norm -f` output mmvt reproduces.
pub const BCFTOOLS_VERSION: &str = "1.25";
