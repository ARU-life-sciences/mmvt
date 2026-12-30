//! The `sort` and `concat` commands: their options, help and runs (kept
//! out of main.rs, which has the other commands).

use super::{output_format, parse_output_type};
use anyhow::{Context, Result};
use mmio::log::{fmt, step, warn};
use std::path::{Path, PathBuf};

pub(crate) const SORT_HELP: &str = "\
Examples:
  mmvt sort calls.vcf.gz -o calls.sorted.vcf.gz
  mmvt sort -m 4G -T /lustre/scratch/me/ big.bcf -o big.sorted.bcf

The output is what `bcftools sort` 1.25 writes with the same -m, byte for byte: records in
contig order (as the header lists the contigs), then by position; records at one position are
ordered by their alleles in bcftools' two ways (within a memory block by REF and ALT as text;
between blocks letter by letter ignoring case), and otherwise keep their input order. So -m
can change the order of such records, as it does for bcftools. Input that fits in 0.9 x -m is
sorted in memory; larger input is sorted in blocks of that size, written to compressed
temporary files and merged (32 files at most per merge, as bcftools). The temporary files go in
a new directory in -T DIR if DIR exists, else at the prefix -T gives (as bcftools: -T /scratch/x.
makes /scratch/x.XXXXXX), else in $TMPDIR or /tmp; the directory is removed at the end, also
after an error. With threads, up to two blocks are in memory at once.";

#[derive(clap::Args)]
pub(crate) struct SortArgs {
    /// Input VCF (plain, gzip, BGZF or zstd) or BCF; `-` or nothing for stdin
    file: Option<PathBuf>,
    /// Memory for records (as bcftools: 1k = 1000 bytes, M = 10^6, G =
    /// 10^9); blocks hold 0.9 times this
    #[arg(short = 'm', long = "max-mem", value_name = "FLOAT[kMG]", default_value = "768M", value_parser = parse_mem)]
    max_mem: u64,
    /// Where temporary files go: a directory to make mmvt's own directory
    /// in, or a prefix [default: $TMPDIR, else /tmp]
    #[arg(short = 'T', long = "temp-dir", value_name = "DIR")]
    temp_dir: Option<PathBuf>,
    /// Write to FILE instead of stdout (`.gz`/`.bgz` writes BGZF, `.bcf` BCF)
    #[arg(short = 'o', long, value_name = "FILE")]
    pub(crate) output: Option<PathBuf>,
    /// v: plain VCF, z: BGZF VCF, b: BCF, u: uncompressed BCF; z0..z9,
    /// b0..b9 at that compression level [default: from the -o name, as
    /// bcftools: `.bcf` BCF, `.vcf` plain, `.vcf.gz` BGZF]
    #[arg(short = 'O', long = "output-type", value_name = "v|z|b|u[0-9]")]
    output_type: Option<String>,
    /// Threads [default: $LSB_DJOB_NUMPROC, else up to 8]
    #[arg(short = 'j', long)]
    threads: Option<usize>,
    /// Write an index as the output is written, as bcftools --write-index:
    /// OUT.csi, or OUT.tbi with =tbi (BGZF VCF only; BCF gets a CSI), or
    /// the name after ##idx## in -o. Needs -o and BGZF output (-O z or b);
    /// records must be sorted
    #[arg(
        short = 'W',
        long = "write-index",
        value_name = "csi|tbi",
        num_args = 0..=1,
        require_equals = true,
        default_missing_value = "csi",
        value_parser = super::parse_index_format
    )]
    write_index: Option<mmvt::index::IndexFormat>,
    /// Leave out the ##mm= provenance line (for comparing with bcftools)
    #[arg(long)]
    pub(crate) no_provenance: bool,
    /// Fingerprint whole input files in the provenance line, not their
    /// first 2 MiB
    #[arg(long)]
    pub(crate) provenance_full: bool,
    /// Bytes of input per chunk handed to a thread
    #[arg(long, hide = true, value_name = "BYTES")]
    chunk_bytes: Option<usize>,
}

impl SortArgs {
    pub(crate) fn threads(&self) -> usize {
        self.threads.filter(|&n| n > 0).unwrap_or_else(mmio::default_threads)
    }

    pub(crate) fn write_index(&self) -> Option<mmvt::index::IndexFormat> {
        self.write_index
    }

    pub(crate) fn output_type(&self) -> Option<&str> {
        self.output_type.as_deref()
    }

    pub(crate) fn input(&self) -> &Path {
        self.file.as_deref().unwrap_or(Path::new("-"))
    }
}

/// -m as bcftools reads it (a wrong one is a command-line error).
fn parse_mem(s: &str) -> std::result::Result<u64, String> {
    mmvt::vcfsort::parse_max_mem(s).map_err(|e| e.to_string())
}

pub(crate) fn sort(a: &SortArgs, prov: &mmio::Provenance) -> Result<()> {
    let (bcf, bgzf, level) = output_format(a.output_type.as_deref(), a.output.as_deref())?;
    let opts = mmvt::vcfsort::SortOpts {
        max_mem: a.max_mem,
        temp_dir: a.temp_dir.clone(),
        threads: a.threads(),
        bgzf,
        level,
        bcf,
        provenance: prov.wanted(a.output.as_deref()).then(|| prov.vcf_line()),
        chunk: a.chunk_bytes.unwrap_or(mmvt::vcfsort::SortOpts::default().chunk),
        write_index: a.write_index,
    };
    let output = a.output.as_deref().unwrap_or(Path::new("-"));
    let s = mmvt::vcfsort::sort_file(a.input(), output, &opts)?;
    step!("{} records", fmt::count(s.records));
    if let Some(dir) = &s.temp_dir {
        step!(
            "{} blocks: {} written to temporary files ({} in {}), {} partial merges, {} files merged into the output",
            fmt::count(s.blocks),
            fmt::count(s.spilled),
            fmt::bytes(s.temp_bytes),
            dir.display(),
            fmt::count(s.merges),
            fmt::count(s.merged)
        );
    }
    if let Some(p) = &s.path {
        let size = std::fs::metadata(p).map(|m| fmt::bytes(m.len())).unwrap_or_default();
        step!("wrote {} ({size})", p.display());
    }
    Ok(())
}

pub(crate) const CONCAT_HELP: &str = "\
Examples:
  mmvt concat chr1.vcf.gz chr2.vcf.gz chr3.vcf.gz -o all.vcf.gz
  mmvt concat -f parts.txt -O b -o all.bcf
  mmvt concat -n chr*.bcf -o all.bcf        # BGZF blocks copied, not decompressed
  mmvt concat -a -D -r chr2 snvs.vcf.gz indels.bcf -o chr2.vcf.gz

The output is what `bcftools concat` 1.25 writes, byte for byte (--no-provenance for
--no-version). The files are joined in the order given and must hold the same samples in the same
order; their headers are merged as htslib merges them (the first file's lines, then those of later
files it lacks). Each contig must come in one block; records out of order within one are written
as they are and counted in a warning, as bcftools 1.25 lets them through. VCF to VCF, record
lines are copied as they are; otherwise records are read and written again, with the merged
header's numbers. With -a the files may overlap: each needs an index, and they are read together
as htslib's synced reader reads them, records at one position in file order; -d/-D drop records
another file has, -r/-R pick regions (both only with -a, as in bcftools). -G drops the samples.
bcftools' --ligate (-l, -c, -q, --ligate-force, --ligate-warn) is not supported.
-n joins BGZF VCF or BCF files without decompressing them, after checking that their headers number
every contig, FILTER, INFO and FORMAT alike (--naive-force skips the check).";

#[derive(clap::Args)]
pub(crate) struct ConcatArgs {
    /// Input VCF (plain, gzip, BGZF or zstd) or BCF files, in order
    files: Vec<PathBuf>,
    /// Read the input file names from FILE, one a line
    #[arg(short = 'f', long = "file-list", value_name = "FILE", conflicts_with = "files")]
    file_list: Option<PathBuf>,
    /// Join BGZF blocks without decompressing them (BGZF VCF or BCF, all of
    /// one type), after checking the headers agree
    #[arg(short = 'n', long)]
    naive: bool,
    /// As -n, without checking the headers
    #[arg(long)]
    naive_force: bool,
    /// Write to FILE instead of stdout (`.gz`/`.bgz` writes BGZF, `.bcf` BCF)
    #[arg(short = 'o', long, value_name = "FILE")]
    pub(crate) output: Option<PathBuf>,
    /// v: plain VCF, z: BGZF VCF, b: BCF, u: uncompressed BCF; z0..z9,
    /// b0..b9 at that compression level [default: from the -o name, as
    /// bcftools: `.bcf` BCF, `.vcf` plain, `.vcf.gz` BGZF]
    #[arg(short = 'O', long = "output-type", value_name = "v|z|b|u[0-9]")]
    output_type: Option<String>,
    /// Threads [default: $LSB_DJOB_NUMPROC, else up to 8]
    #[arg(short = 'j', long)]
    threads: Option<usize>,
    /// Write an index as the output is written, as bcftools --write-index:
    /// OUT.csi, or OUT.tbi with =tbi (BGZF VCF only; BCF gets a CSI), or
    /// the name after ##idx## in -o. Needs -o and BGZF output (-O z or b);
    /// records must be sorted
    #[arg(
        short = 'W',
        long = "write-index",
        value_name = "csi|tbi",
        num_args = 0..=1,
        require_equals = true,
        default_missing_value = "csi",
        value_parser = super::parse_index_format
    )]
    write_index: Option<mmvt::index::IndexFormat>,
    /// Leave out the ##mm= provenance line (for comparing with bcftools)
    #[arg(long)]
    pub(crate) no_provenance: bool,
    /// Fingerprint whole input files in the provenance line, not their
    /// first 2 MiB
    #[arg(long)]
    pub(crate) provenance_full: bool,
    /// Accepted for bcftools command lines: mmvt adds no bcftools lines
    #[arg(long, hide = true)]
    pub(crate) no_version: bool,
    /// Bytes of input per chunk handed to a thread
    #[arg(long, hide = true, value_name = "BYTES")]
    chunk_bytes: Option<usize>,
    /// The files may overlap: read them together (each BGZF with an index)
    /// and write the records position by position
    #[arg(short = 'a', long = "allow-overlaps")]
    allow_overlaps: bool,
    /// With -a, write a record found in several files once (from the
    /// first): snps, indels, both, all, exact (which records count as one)
    #[arg(short = 'd', long = "rm-dups", value_name = "snps|indels|both|all|exact", value_parser = parse_rm_dups)]
    rm_dups: Option<u32>,
    /// As -d exact
    #[arg(short = 'D', long = "remove-duplicates")]
    remove_duplicates: bool,
    /// Leave out the samples and FORMAT (sites only)
    #[arg(short = 'G', long = "drop-genotypes")]
    drop_genotypes: bool,
    #[command(flatten)]
    regions: ConcatRegions,
}

fn parse_rm_dups(s: &str) -> Result<u32, String> {
    mmvt::vcfconcat::parse_rm_dups(s).ok_or_else(|| format!("give snps, indels, both, all, any, exact or none, not {s:?}"))
}

/// concat's -r/-R/--regions-overlap. As in bcftools, -r and -R keep one
/// value, the last given, read as a file if -R was given at all.
#[derive(Debug, Default)]
pub(crate) struct ConcatRegions {
    list: Option<(String, bool)>,
    overlap: Option<mmvt::region::Overlap>,
}

impl clap::Args for ConcatRegions {
    fn augment_args(cmd: clap::Command) -> clap::Command {
        use clap::{Arg, ArgAction};
        cmd.arg(
            Arg::new("regions")
                .short('r')
                .long("regions")
                .value_name("REG,...")
                .action(ArgAction::Append)
                .allow_hyphen_values(true)
                .help("With -a, only records in these regions: CHR, CHR:POS, CHR:BEG-END or CHR:BEG- (1-based, inclusive), comma-separated"),
        )
        .arg(
            Arg::new("regions_file")
                .short('R')
                .long("regions-file")
                .value_name("FILE")
                .action(ArgAction::Append)
                .help("With -a, only records in the regions of FILE (CHR BEG END or CHR POS lines, tab-separated, 1-based; 0-based starts for `.bed`)"),
        )
        .arg(
            Arg::new("regions_overlap")
                .long("regions-overlap")
                .value_name("pos|record|variant")
                .value_parser(crate::cli_query::parse_overlap)
                .help("When a record is in a region: its POS is (pos, 0), any base it covers is (record, 1), or any base of the variant, an indel's anchor base left out, is (variant, 2) [default: pos, as bcftools 1.25 reads it; its help says record]"),
        )
    }

    fn augment_args_for_update(cmd: clap::Command) -> clap::Command {
        Self::augment_args(cmd)
    }
}

impl clap::FromArgMatches for ConcatRegions {
    fn from_arg_matches(m: &clap::ArgMatches) -> Result<Self, clap::Error> {
        Ok(ConcatRegions {
            list: crate::cli_query::last_of(m, "regions", "regions_file"),
            overlap: m.get_one::<mmvt::region::Overlap>("regions_overlap").copied(),
        })
    }

    fn update_from_arg_matches(&mut self, m: &clap::ArgMatches) -> Result<(), clap::Error> {
        *self = Self::from_arg_matches(m)?;
        Ok(())
    }
}

impl ConcatArgs {
    /// bcftools' checks of the options that go together, as a message for
    /// a wrong command line.
    pub(crate) fn check(&self) -> Option<&'static str> {
        let naive = self.naive || self.naive_force;
        if (self.rm_dups.is_some() || self.remove_duplicates) && !self.allow_overlaps {
            return Some("-d and -D need -a (as in bcftools)");
        }
        if self.regions.list.is_some() && !self.allow_overlaps {
            return Some("-r and -R need -a (as in bcftools)");
        }
        if naive && self.allow_overlaps {
            return Some("-n can't be combined with -a");
        }
        if naive && self.drop_genotypes {
            return Some("-n can't be combined with -G");
        }
        None
    }

    pub(crate) fn threads(&self) -> usize {
        self.threads.filter(|&n| n > 0).unwrap_or_else(mmio::default_threads)
    }

    pub(crate) fn write_index(&self) -> Option<mmvt::index::IndexFormat> {
        self.write_index
    }

    pub(crate) fn output_type(&self) -> Option<&str> {
        self.output_type.as_deref()
    }

    /// `--naive` or `--naive-force`, if given (bcftools names the last).
    pub(crate) fn naive_mode(&self) -> Option<&'static str> {
        if self.naive_force {
            Some("--naive-force")
        } else if self.naive {
            Some("--naive")
        } else {
            None
        }
    }

    /// The regions of -r/-R, with bcftools concat's default overlap (pos).
    fn regions(&self) -> Option<Result<mmvt::region::Regions>> {
        let overlap = self.regions.overlap.unwrap_or(mmvt::region::Overlap::Pos);
        self.regions.list.as_ref().map(|(l, is_file)| {
            let r = if *is_file { mmvt::region::Regions::from_file(l) } else { mmvt::region::Regions::parse(l) };
            Ok(r.context("failed to read the regions")?.with_overlap(overlap))
        })
    }

    pub(crate) fn inputs(&self) -> Result<Vec<PathBuf>> {
        match &self.file_list {
            Some(f) => mmvt::vcfconcat::read_file_list(f),
            None => Ok(self.files.clone()),
        }
    }
}

pub(crate) fn concat(a: &ConcatArgs, inputs: &[PathBuf], prov: &mmio::Provenance) -> Result<()> {
    let (mut bcf, mut bgzf, level) = output_format(a.output_type.as_deref(), a.output.as_deref())?;
    let naive = a.naive || a.naive_force;
    if naive {
        // bcftools compares the inputs with -O alone, not the -o name
        let ty = a.output_type.as_deref().map(parse_output_type).transpose()?.map(|(t, _)| t.unwrap_or('v'));
        (bcf, bgzf) = match ty {
            Some(t) => (Some(matches!(t, 'b' | 'u')), Some(matches!(t, 'b' | 'z'))),
            None => (None, None),
        };
    }
    let opts = mmvt::vcfconcat::ConcatOpts {
        naive,
        naive_force: a.naive_force,
        threads: a.threads(),
        bgzf,
        level,
        bcf,
        explicit_type: a.output_type.is_some(),
        provenance: prov.wanted(a.output.as_deref()).then(|| prov.vcf_line()),
        chunk: a.chunk_bytes.unwrap_or(mmvt::vcfconcat::ConcatOpts::default().chunk),
        write_index: a.write_index,
        allow_overlaps: a.allow_overlaps,
        rm_dups: if a.remove_duplicates { Some(0) } else { a.rm_dups },
        regions: a.regions().transpose()?,
        drop_genotypes: a.drop_genotypes,
    };
    let output = a.output.as_deref().unwrap_or(Path::new("-"));
    let s = mmvt::vcfconcat::concat_files(inputs, output, &opts)?;
    for w in &s.warnings {
        warn!("{w} (as htslib warns; the first definition stays)");
    }
    if let Some(at) = &s.first_unsorted {
        warn!(
            "records out of order within a contig: {} (the first at {at}); written as they are, as bcftools 1.25 \
             writes them (mmvt sort puts them in order)",
            fmt::count(s.unsorted)
        );
    }
    if naive {
        step!("{} files joined block by block", s.files);
    } else {
        step!("{} records from {} files", fmt::count(s.records), s.files);
    }
    if let Some(p) = &s.path {
        let size = std::fs::metadata(p).map(|m| fmt::bytes(m.len())).unwrap_or_default();
        step!("wrote {} ({size})", p.display());
    }
    Ok(())
}
