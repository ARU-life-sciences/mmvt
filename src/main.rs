//! The mmvt command.

use anyhow::{Context, Result, bail};
use clap::{Parser, Subcommand};
use mmio::log::{detail, fmt, step, warn};
use mmvt::{AlleleCase, CheckRef, Collapse, Multiallelics, NormOps, NormOpts, RmDup};
use std::path::{Path, PathBuf};
use std::sync::Arc;

mod view_regions;
mod cli_query;
mod cli_view;
mod cli_sort;
use cli_sort::{ConcatArgs, SortArgs};

/// What `mmvt --help` adds below the commands.
const AFTER_HELP: &str = "\
Input is VCF text (plain, gzip, BGZF or zstd) or BCF (compressed or not); `-` or nothing reads
stdin. Output goes to stdout, or to -o FILE (`.gz` or `.bgz` writes BGZF, `.bcf` BCF, on all
threads). The reference is FASTA, plain or BGZF, with or without a .fai (one is built in memory if
there is none). Exit status: 0 done, 1 an error (part of the output may already be out: use it
only after a 0), 2 a wrong command line.

mmvt norm writes what bcftools 1.25 writes, byte for byte, given input that htslib writes
unchanged (as mmvt's own writer does, or as `bcftools view` leaves it), and given any BCF. These
two are the same:
  bcftools norm -f REF --no-version [-c e|w|x|wx][c|C] [-w N] [-O v|z|b|u] [-o OUT] F
  mmvt norm -f REF --no-provenance [-c e|w|x|wx][c|C] [-w N] [-O v|z|b|u] [-o OUT] F
On VCF input, mmvt changes only POS, REF, ALT and INFO/END of the records it realigns and copies
every other byte. bcftools reformats every line through htslib, so on other VCF the two can
differ in formatting (float digits, header lines).

stderr says what mmvt is doing: a start line, progress on runs of more than 2 s, and a summary
(time, CPU, peak memory). Errors come last, as `mmvt: error: ...`. --quiet keeps stderr to
warnings and errors, --verbose adds details (-q and -v too for norm; for view they are bcftools'
--min-af and --types), --log FILE writes everything to FILE. stdout carries only the data.

Each file written carries a provenance line, `##mm={json}` (tool, version, command, input
fingerprints), last among the ## lines; --no-provenance or MM_NO_PROVENANCE=1 leaves it out.
Index the output with `mmbt index` or `tabix -p vcf` (`bcftools index` for BCF).";

#[derive(Parser)]
#[command(
    name = "mmvt",
    version,
    long_version = concat!(env!("CARGO_PKG_VERSION"), " (normalisation matches bcftools 1.25)"),
    about = "Writes VCF and BCF and normalises variants against the reference, as bcftools norm -f does, byte for byte",
    long_about = "mmvt: writes VCF 4.3 and BCF, and normalises variants against the reference (left-aligned,\ntrimmed, REF checked), as bcftools norm -f does, byte for byte.",
    after_help = AFTER_HELP,
    propagate_version = true,
    arg_required_else_help = true,
    max_term_width = 100
)]
struct Cli {
    #[command(subcommand)]
    cmd: Cmd,
    #[command(flatten)]
    log: mmio::log::LongLogArgs,
}

#[derive(Subcommand)]
#[allow(clippy::large_enum_variant)] // parsed once
enum Cmd {
    /// Left-align and trim indels, and check REF, against the reference
    /// (bcftools norm -f REF)
    #[command(after_help = NORM_HELP, args_override_self = true)]
    Norm(NormArgs),
    /// Convert between VCF and BCF, pick records by region, subset samples and
    /// filter records, as bcftools view does
    #[command(after_help = VIEW_HELP, disable_version_flag = true)]
    View(ViewArgs),
    /// Sort by contig and position, as bcftools sort does (same order,
    /// ties included)
    #[command(after_help = cli_sort::SORT_HELP)]
    Sort(SortArgs),
    /// Join files of the same samples one after another, as bcftools
    /// concat does
    #[command(after_help = cli_sort::CONCAT_HELP)]
    Concat(ConcatArgs),
    /// Print fields of each record in a format of your own (bcftools query)
    #[command(after_help = QUERY_HELP)]
    Query(QueryArgs),
}

const QUERY_HELP: &str = "\
Examples:
  mmvt query -f '%CHROM\\t%POS\\t%REF\\t%ALT[\\t%GT]\\n' calls.vcf.gz
  mmvt query -H -f '%CHROM:%POS %INFO/DP{0}[ %SAMPLE=%AD]\\n' -s a,b calls.bcf
  mmvt query -l calls.vcf.gz
  mmvt query -r chr1:10000-20000 -f '%POS\t%MASK\n' a.vcf.gz b.bcf

The format is bcftools query's: %CHROM %POS %POS0 %END %END0 %ID %REF %ALT %ALT{N} %FIRST_ALT
%QUAL %FILTER %TYPE %IS_TS %MASK %LINE %_CHROM_POS_ID %RSX %VKX, INFO tags as %TAG or %INFO/TAG
(with {N} for one value), %INFO for the whole column, %FORMAT for FORMAT and the samples; in [...],
once per sample: %SAMPLE, FORMAT tags (%AD{1}), %GT %TGT %IUPACGT %TBCSQ %PBINOM(TAG); and %_GT_TO_PROB3,
%_PL_TO_PROB3, %_GP_TO_PROB3, %_GT_TO_HAP, %_GT_TO_HAP2. \\n and \\t are newline and tab. Output
is what bcftools 1.25 prints, byte for byte, but for the cases docs/query.md lists (a GT keeps
VCFv4.4's leading phase, an empty FORMAT string prints `.`). With several files (each indexed),
or -v, the records come from htslib's synced reader, as in bcftools. -i/-e take bcftools'
filter expressions; %N_PASS(EXPR) and the functions (%SUM(TAG), %sMAX(FMT/AD), ...) print their
values (docs/expressions.md).";

#[derive(clap::Args)]
struct QueryArgs {
    /// Input VCF (plain, gzip, BGZF or zstd) or BCF; `-` or nothing for
    /// stdin. Several are read together (each BGZF with an index) and the
    /// first one's records printed
    files: Vec<PathBuf>,
    /// The format, as bcftools query -f (see below)
    #[arg(short = 'f', long, value_name = "FORMAT", allow_hyphen_values = true)]
    format: Option<String>,
    /// Print a header line naming the fields (-HH: without the [N] numbers)
    #[arg(short = 'H', long = "print-header", action = clap::ArgAction::Count)]
    print_header: u8,
    /// List the samples (those of -s/-S if given) and stop
    #[arg(short = 'l', long = "list-samples")]
    list_samples: bool,
    /// Samples to print in [...], comma-separated, in this order; ^ before
    /// the list prints all but these
    #[arg(short = 's', long, value_name = "LIST", conflicts_with = "samples_file", allow_hyphen_values = true)]
    samples: Option<String>,
    /// As -s, from a file of one name a line (^FILE: all but these)
    #[arg(short = 'S', long = "samples-file", value_name = "FILE", allow_hyphen_values = true)]
    samples_file: Option<String>,
    /// Pass over -s/-S samples the header lacks instead of failing
    #[arg(long)]
    force_samples: bool,
    /// Print `.` for a tag the header does not define instead of failing
    #[arg(short = 'u', long = "allow-undef-tags")]
    allow_undef_tags: bool,
    /// Only records for which the expression is true, and with FORMAT
    /// fields only the samples for which it is, e.g. 'FMT/DP>10' (bcftools'
    /// filter expressions: docs/expressions.md)
    #[arg(short = 'i', long = "include", value_name = "EXPR", allow_hyphen_values = true, conflicts_with = "exclude")]
    include: Option<String>,
    /// Only records (and samples) for which the expression is false
    #[arg(short = 'e', long = "exclude", value_name = "EXPR", allow_hyphen_values = true)]
    exclude: Option<String>,
    /// Print STR for each field of a sample -i/-e leaves out, instead of
    /// leaving the sample out
    #[arg(short = 'F', long = "print-filtered", value_name = "STR", allow_hyphen_values = true)]
    print_filtered: Option<String>,
    /// Add no newline to a format that has none
    #[arg(short = 'N', long = "disable-automatic-newline")]
    no_newline: bool,
    /// Write to FILE instead of stdout (plain text, whatever the name)
    #[arg(short = 'o', long, alias = "output-file", value_name = "FILE")]
    output: Option<PathBuf>,
    /// Threads [default: $LSB_DJOB_NUMPROC, else up to 8]
    #[arg(short = 'j', long)]
    threads: Option<usize>,
    /// Bytes of input per chunk handed to a thread
    #[arg(long, hide = true, value_name = "BYTES")]
    chunk_bytes: Option<usize>,
    #[command(flatten)]
    sel: cli_query::QuerySel,
}

impl QueryArgs {
    fn threads(&self) -> usize {
        self.threads.filter(|&n| n > 0).unwrap_or_else(mmio::default_threads)
    }

    fn input(&self) -> &Path {
        self.files.first().map_or(Path::new("-"), |p| p.as_path())
    }

    fn output(&self) -> &Path {
        self.output.as_deref().unwrap_or(Path::new("-"))
    }
}

fn query(a: &QueryArgs) -> Result<()> {
    use std::io::Write;
    let samples = match (&a.samples, &a.samples_file) {
        (Some(s), _) => Some(mmvt::SampleList { list: s.clone(), is_file: false }),
        (None, Some(f)) => Some(mmvt::SampleList { list: f.clone(), is_file: true }),
        (None, None) => None,
    };
    if a.list_samples {
        let names = mmvt::query::list_file_samples(a.input(), samples.as_ref(), a.force_samples)?;
        let mut out = std::io::BufWriter::new(std::io::stdout().lock());
        for n in names {
            writeln!(out, "{n}")?;
        }
        out.flush()?;
        return Ok(());
    }
    let Some(format) = a.sel.annots_format().or(a.format.as_deref()) else {
        bail!("give the format with -f, as for bcftools query (e.g. -f '%CHROM\\t%POS[\\t%GT]\\n')");
    };
    let opts = mmvt::QueryOpts {
        format: format.to_string(),
        header: a.print_header,
        samples,
        force_samples: a.force_samples,
        allow_undef_tags: a.allow_undef_tags,
        auto_newline: !a.no_newline,
        threads: a.threads(),
        chunk: a.chunk_bytes.unwrap_or(mmvt::QueryOpts::default().chunk),
        include: a.include.clone(),
        exclude: a.exclude.clone(),
        print_filtered: a.print_filtered.clone(),
        regions: a.sel.regions()?,
        targets: a.sel.targets()?,
    };
    let s = match &a.sel.vcf_list {
        Some(list) => mmvt::query::query_list(list, &a.files, a.output(), &opts)?,
        None if a.files.len() > 1 => mmvt::query::query_files(&a.files, a.output(), &opts)?,
        None => mmvt::query_file(a.input(), a.output(), &opts)?,
    };
    for w in &s.warnings {
        warn!("{w}");
    }
    step!("{} records", fmt::count(s.records));
    Ok(())
}

const VIEW_HELP: &str = "\
Examples:
  mmvt view calls.vcf.gz -o calls.bcf
  mmvt view -O u calls.bcf | some-tool
  mmvt view -r chr1:1-100000,chr2 calls.vcf.gz -o part.vcf.gz
  mmvt view -s NA1,NA2 -v snps -m2 -M2 -c 1 calls.vcf.gz -Ob -o out.bcf

Every record is read and written again as htslib does (`bcftools view --no-version`), so VCF
text comes out as htslib formats it (floats, header lines). Records are not checked against a
reference or reordered. A contig, FILTER, INFO or FORMAT name missing from the header is read
as htslib reads it (`##INFO=<ID=X,Number=1,Type=String,Description=\"Dummy\">` and the like) and
named in a warning. BCF output gets those lines in its header (written again at the end for a
file; to stdout, only for names used in the first 32 MiB of input), where bcftools refuses to
write the record; VCF output keeps the header as it is, as bcftools'.

Regions (-r, -R, or regions after the file) need BGZF VCF with a .tbi or .csi index, or BCF with
a .csi. Records come out as bcftools view -r/-R writes them: each sequence's regions sorted and
merged, sequences in the order first named, each record once (docs/regions.md).

The subsetting and filtering options are bcftools view's, with its letters and its output:
-s/-S/-G recount INFO/AC and AN unless -I; -v/-q here are --types/--min-af, not --verbose and
--quiet. See docs/view.md.";

#[derive(clap::Args)]
struct ViewArgs {
    /// Input VCF (plain, gzip, BGZF or zstd) or BCF; `-` or nothing for stdin
    file: Option<PathBuf>,
    /// Write to FILE instead of stdout (`.gz`/`.bgz` writes BGZF, `.bcf` BCF)
    #[arg(short = 'o', long, value_name = "FILE")]
    output: Option<PathBuf>,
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
        value_parser = parse_index_format
    )]
    write_index: Option<mmvt::index::IndexFormat>,
    /// Leave out the ##mm= provenance line (for comparing with bcftools)
    #[arg(long)]
    no_provenance: bool,
    /// Fingerprint whole input files in the provenance line, not their
    /// first 2 MiB
    #[arg(long)]
    provenance_full: bool,
    /// Accepted for bcftools command lines: mmvt adds no bcftools lines
    #[arg(long, hide = true)]
    no_version: bool,
    /// Bytes of input per chunk handed to a thread
    #[arg(long, hide = true, value_name = "BYTES")]
    chunk_bytes: Option<usize>,
    #[command(flatten)]
    regions: view_regions::RegionArgs,
    #[command(flatten)]
    filter: cli_view::FilterArgs,
}

const NORM_HELP: &str = "\
Examples:
  mmvt norm -f hap1.fa calls.vcf.gz -o calls.norm.vcf.gz
  some-caller | mmvt norm -f ref.fa -c w > out.vcf
  mmvt norm -m -any -f ref.fa calls.bcf -o split.bcf
  mmvt norm -m +both -d exact calls.vcf.gz -o joined.vcf.gz

What changes, as bcftools norm -f: indels are shifted left through repeats and trimmed to one
anchor base; MNPs and complex alleles lose bases shared by all alleles at either end; <DEL>
alleles are realigned using the bases they delete, <DUP> ones using the bases they duplicate
(from END or SVLEN); INFO/END follows a moved record. Breakends (single ones too), '*', other
symbolic alleles and a symbolic ALT among several ALTs are left as they are. Alleles keep their
letter case unless -c c or -c C asks otherwise. Records that move are put back in order within
--site-win bases; one moved further is written out of order (as by bcftools), and mmvt warns.

-m - splits multiallelic records into one record per ALT (Number=A, R and G fields split, GT
renumbered), before realigning; -m + joins the records at one position into one (AC and AN
counted again from GT). -d drops duplicate records at a position. Without -f, only -m, -d and
-c C change records. docs/norm_ops.md has the details.";

#[derive(clap::Args)]
struct NormArgs {
    /// Input VCF (plain, gzip, BGZF or zstd) or BCF; `-` or nothing for stdin
    file: Option<PathBuf>,
    /// Reference FASTA (plain or BGZF; a .fai is used if fresh, else built
    /// in memory); needed to realign and to check REF
    #[arg(short = 'f', long = "fasta-ref", value_name = "FASTA")]
    fasta_ref: Option<PathBuf>,
    /// Write to FILE instead of stdout (`.gz`/`.bgz` writes BGZF, `.bcf` BCF)
    #[arg(short = 'o', long, value_name = "FILE")]
    output: Option<PathBuf>,
    /// v: plain VCF, z: BGZF VCF, b: BCF, u: uncompressed BCF; z0..z9,
    /// b0..b9 at that compression level [default: from the -o name, as
    /// bcftools: `.bcf` BCF, `.vcf` plain, `.vcf.gz` BGZF]
    #[arg(short = 'O', long = "output-type", value_name = "v|z|b|u[0-9]")]
    output_type: Option<String>,
    /// A REF that does not match the reference, or alleles with other than
    /// ACGTN: e stops with an error; w warns and keeps the record as it is;
    /// x leaves the record out (wx: both); s sets REF from the reference
    /// (swapping it with an ALT that is the reference) and drops ALTs equal
    /// to REF. Add c to write REF in the reference's case (ALTs in the case
    /// of its first base), or C for uppercase (as bcftools 1.25) [default
    /// with -f: e; e wins over w, x and s]. Given more than once, the
    /// letters add up
    #[arg(short = 'c', long = "check-ref", value_name = "e|w|x|s|c|C", action = clap::ArgAction::Append)]
    check_ref: Vec<String>,
    /// Decompose complex variants: MNPs into SNVs, and an SNV and an indel
    /// in one allele into two records (only records whose alleles are all
    /// A, C, G, T and N)
    #[arg(short = 'a', long)]
    atomize: bool,
    /// With -a: an ALT that has another variant over a new record's bases
    /// becomes '*' there (*) or missing (.) [default: *]
    #[arg(long = "atom-overlaps", value_name = ".|*", allow_hyphen_values = true)]
    atom_overlaps: Option<String>,
    /// Split multiallelic records (-) or join biallelic records at one
    /// position (+): of SNPs, indels, both (SNPs with SNPs, MNPs with MNPs,
    /// indels with indels) or any [default type: both]
    #[arg(
        short = 'm',
        long = "multiallelics",
        value_name = "-|+[snps|indels|both|any]",
        allow_hyphen_values = true,
        action = clap::ArgAction::Append
    )]
    multiallelics: Vec<String>,
    /// Drop duplicate records at a position: snps, indels or both of the
    /// same type; all (any) whatever their type; exact (none) with the same
    /// REF and ALTs
    #[arg(short = 'd', long = "rm-dup", value_name = "snps|indels|both|all|exact", overrides_with = "remove_duplicates")]
    rm_dup: Option<String>,
    /// Deprecated: -d exact (with -d, the last given wins)
    #[arg(short = 'D', long = "remove-duplicates", overrides_with = "rm_dup")]
    remove_duplicates: bool,
    /// With -m -: the other ALTs of a sample become REF (0) or missing (.)
    #[arg(long = "multi-overlaps", value_name = "0|.")]
    multi_overlaps: Option<String>,
    /// With -m -: AD's REF value is the sum of REF and the other ALTs
    #[arg(long = "keep-sum", value_name = "AD")]
    keep_sum: Option<String>,
    /// With -m -: drop a Number=A, R or G field with the wrong number of
    /// values (with a warning) instead of stopping
    #[arg(long)]
    force: bool,
    /// With -m +: a joined record is PASS only if all its records are
    #[arg(short = 's', long = "strict-filter")]
    strict_filter: bool,
    /// With -m +: leave these INFO tags as they are (AC, AN or AC,AN)
    /// rather than counting them again from GT
    #[arg(long = "no-update", value_name = "AC,AN")]
    no_update: Option<String>,
    /// Record the original record of each split or realigned record in this
    /// INFO tag (CHROM|POS|REF|ALT, with |N for the Nth ALT of a split)
    #[arg(long = "old-rec-tag", value_name = "TAG")]
    old_rec_tag: Option<String>,
    /// Normalise only the records for which the expression is true (the
    /// others are written as they are), e.g. 'TYPE="indel"'
    /// (docs/expressions.md)
    #[arg(short = 'i', long = "include", value_name = "EXPR", allow_hyphen_values = true, conflicts_with = "exclude")]
    include: Option<String>,
    /// Normalise only the records for which the expression is false
    #[arg(short = 'e', long = "exclude", value_name = "EXPR", allow_hyphen_values = true)]
    exclude: Option<String>,
    /// How far (bp) a record may move left and still be put back in order
    #[arg(short = 'w', long = "site-win", value_name = "INT", default_value_t = 1000)]
    site_win: i64,
    /// Do not realign; or, given a number (-N10, --no-realign=10), realign
    /// only records shorter than that on the reference
    #[arg(short = 'N', long = "no-realign", value_name = "NUM", num_args = 0..=1, require_equals = true, default_missing_value = "0")]
    no_realign: Option<String>,
    /// As -N (bcftools' old name)
    #[arg(long = "do-not-normalize", hide = true)]
    do_not_normalize: bool,
    /// How records at one position are ordered: pos keeps the order they
    /// come in, lex sorts them by their alleles [default: pos]
    #[arg(short = 'S', long = "sort", value_name = "pos|lex")]
    sort: Option<String>,
    #[command(flatten)]
    regions: view_regions::NormRegionArgs,
    /// Only records in these targets (chr, chr:pos, chr:beg-end, chr:beg-,
    /// comma-separated); ^ first leaves them out. Read as a stream: no index
    #[arg(short = 't', long = "targets", value_name = "[^]LIST", allow_hyphen_values = true, overrides_with = "targets_file")]
    targets: Option<String>,
    /// Only records in the targets in FILE (CHROM POS or CHROM BEG END
    /// columns; BED if named .bed); ^FILE leaves them out
    #[arg(short = 'T', long = "targets-file", value_name = "[^]FILE", overrides_with = "targets")]
    targets_file: Option<String>,
    /// What overlapping a target means: pos (0, POS in it), record (1, any
    /// base of REF), variant (2, any base that differs) [default: pos]
    #[arg(long = "targets-overlap", value_name = "pos|record|variant|0|1|2")]
    targets_overlap: Option<String>,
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
        value_parser = parse_index_format
    )]
    write_index: Option<mmvt::index::IndexFormat>,
    /// Leave out the ##mm= provenance line (for comparing with bcftools)
    #[arg(long)]
    no_provenance: bool,
    /// Fingerprint whole input files in the provenance line, not their
    /// first 2 MiB
    #[arg(long)]
    provenance_full: bool,
    /// Accepted for bcftools command lines: mmvt adds no bcftools lines
    #[arg(long, hide = true)]
    no_version: bool,
    /// Bytes of input per chunk handed to a thread (for tests: small
    /// chunks run the threaded path on small files)
    #[arg(long, hide = true, value_name = "BYTES")]
    chunk_bytes: Option<usize>,
    /// Only warnings and errors on stderr (as --quiet)
    #[arg(short = 'q', hide = true)]
    quiet_short: bool,
    /// More on stderr (as --verbose)
    #[arg(short = 'v', action = clap::ArgAction::Count, hide = true)]
    verbose_short: u8,
    /// Accepted for bcftools command lines (htslib's verbosity); unused
    #[arg(long = "verbosity", hide = true, value_name = "INT")]
    verbosity: Option<i32>,
    /// Accepted for bcftools command lines: mmvt shows its own progress
    #[arg(long = "progress", hide = true, value_name = "INT", num_args = 0..=1, require_equals = true, default_missing_value = "0")]
    progress: Option<String>,
    /// bcftools' -g/--gff-annot and --right-align, refused with a clear
    /// error
    #[arg(short = 'g', long = "gff-annot", hide = true, value_name = "FILE")]
    gff_annot: Option<String>,
    #[arg(long = "right-align", hide = true)]
    right_align: bool,
}

impl NormArgs {
    fn threads(&self) -> usize {
        self.threads.filter(|&n| n > 0).unwrap_or_else(mmio::default_threads)
    }

    fn input(&self) -> &Path {
        self.file.as_deref().unwrap_or(Path::new("-"))
    }

    fn output(&self) -> &Path {
        self.output.as_deref().unwrap_or(Path::new("-"))
    }

    /// BCF or not, BGZF or not, and the level (libdeflate's), from -O and
    /// the -o name, as bcftools 1.25 works them out.
    fn output_type(&self) -> Result<(Option<bool>, Option<bool>, u32)> {
        output_format(self.output_type.as_deref(), self.output.as_deref())
    }
}

/// BCF or not, BGZF or not, and the level (libdeflate's), from -O and the
/// -o name, as bcftools 1.25 works them out.
fn output_format(output_type: Option<&str>, output: Option<&Path>) -> Result<(Option<bool>, Option<bool>, u32)> {
    let (ty, level) = match output_type {
        None => (None, None),
        Some(t) => parse_output_type(t)?,
    };
    let name = output.map(|p| p.to_string_lossy().to_ascii_lowercase()).unwrap_or_default();
    let ty = if name.ends_with(".bcf") {
        Some(if ty == Some('u') { 'u' } else { 'b' })
    } else if name.ends_with(".vcf") {
        Some('v')
    } else if name.ends_with(".vcf.gz") || name.ends_with(".vcf.bgz") {
        Some('z')
    } else {
        // a digit alone means plain VCF at that level, as for bcftools
        ty.or(level.map(|_| 'v'))
    };
    // htslib's levels (`bgzf_compress`: 6 by default, through its table to
    // libdeflate's), for VCF as for BCF: blocks as bcftools compresses them
    let vcf_level = mmvt::bcf::htslib_level(level.unwrap_or(6));
    Ok(match ty {
        None => (None, None, vcf_level),
        Some('v') => (Some(false), Some(false), vcf_level),
        Some('z') => (Some(false), Some(true), vcf_level),
        Some('u') => {
            if let Some(l) = level {
                bail!("-O {}: a compression level ({l}) cannot be set on uncompressed BCF", output_type.unwrap_or_default());
            }
            (Some(true), Some(false), 0)
        }
        _ => (Some(true), Some(true), mmvt::bcf::htslib_level(level.unwrap_or(6))),
    })
}

impl ViewArgs {
    fn threads(&self) -> usize {
        self.threads.filter(|&n| n > 0).unwrap_or_else(mmio::default_threads)
    }

    fn input(&self) -> &Path {
        self.file.as_deref().unwrap_or(Path::new("-"))
    }

    fn output(&self) -> &Path {
        self.output.as_deref().unwrap_or(Path::new("-"))
    }
}

fn view(a: &ViewArgs, prov: &mmio::Provenance) -> Result<()> {
    let (bcf, bgzf, level) = output_format(a.output_type.as_deref(), a.output.as_deref())?;
    if let Some(v) = a.filter.opts()? {
        let opts = mmvt::view::ViewOpts {
            threads: a.threads(),
            bgzf,
            level,
            bcf,
            write_index: a.write_index,
            provenance: prov.wanted(a.output.as_deref()).then(|| prov.vcf_line()),
            chunk: a.chunk_bytes.unwrap_or(NormOpts::default().chunk),
            ..v
        };
        // regions pick the records (through the index), then the options
        // subset and filter them, as in bcftools view
        let s = match a.regions.regions()? {
            Some(r) => mmvt::view::view_regions(a.input(), &r, a.output(), &opts)?,
            None => mmvt::view::view_file(a.input(), a.output(), &opts)?,
        };
        step!("{} records written", fmt::count(s.records));
        warn_undeclared(&s, bcf);
        if let Some(p) = &s.path {
            let size = std::fs::metadata(p).map(|m| fmt::bytes(m.len())).unwrap_or_default();
            step!("wrote {} ({size})", p.display());
        }
        return Ok(());
    }
    let opts = NormOpts {
        threads: a.threads(),
        bgzf,
        level,
        bcf,
        write_index: a.write_index,
        provenance: prov.wanted(a.output.as_deref()).then(|| prov.vcf_line()),
        chunk: a.chunk_bytes.unwrap_or(NormOpts::default().chunk),
        ..NormOpts::default()
    };
    let s = match view_regions::convert(&a.regions, a.input(), a.output(), &opts)? {
        Some(s) => s,
        None => mmvt::convert_file(a.input(), a.output(), &opts)?,
    };
    step!("{} records", fmt::count(s.records));
    warn_undeclared(&s, bcf);
    if let Some(p) = &s.path {
        let size = std::fs::metadata(p).map(|m| fmt::bytes(m.len())).unwrap_or_default();
        step!("wrote {} ({size})", p.display());
    }
    Ok(())
}

/// Names the input header lacked, and what became of them.
fn warn_undeclared(s: &mmvt::Summary, bcf: Option<bool>) {
    // -O, else the output's name
    let bcf = bcf.unwrap_or_else(|| s.path.as_deref().is_some_and(mmvt::bcf::is_bcf_name));
    for (u, at) in &s.undeclared {
        let line = String::from_utf8_lossy(&u.header_line()).into_owned();
        let name = format!("{} {}", u.what.word(), String::from_utf8_lossy(&u.name));
        if bcf {
            warn!(
                "{name} is not in the header (first used at {at}): read as htslib reads it, with {line}, which the BCF \
                 header has if a record written uses the name"
            );
        } else {
            warn!(
                "{name} is not in the header (first used at {at}): read as htslib reads it, as if the header had {line} \
                 (the VCF's header is left as it was, as bcftools leaves it)"
            );
        }
    }
}

/// `-W`/`--write-index=FMT` as bcftools 1.25 reads it
/// (`write_index_parse`): csi or tbi, also as `=csi` or `=tbi`.
pub(crate) fn parse_index_format(s: &str) -> std::result::Result<mmvt::index::IndexFormat, String> {
    match s {
        "csi" | "=csi" => Ok(mmvt::index::IndexFormat::Csi),
        "tbi" | "=tbi" => Ok(mmvt::index::IndexFormat::Tbi),
        _ => Err(format!("unsupported index format '{s}': csi or tbi")),
    }
}

/// The command line with `-WFMT` as `--write-index=FMT`: getopt reads the
/// rest of `-Wtbi` as -W's optional argument (bcftools' `W::`), where clap
/// would read `-W -t bi`.
fn getopt_w(args: impl IntoIterator<Item = std::ffi::OsString>) -> Vec<std::ffi::OsString> {
    let mut past = false;
    args.into_iter()
        .map(|a| {
            if past || a == "--" {
                past = true;
                return a;
            }
            match a.to_str() {
                Some(s) if s.len() > 2 && s.starts_with("-W") && !s.starts_with("-W=") => format!("--write-index={}", &s[2..]).into(),
                _ => a,
            }
        })
        .collect()
}

/// What makes `--write-index` impossible for this command line, checked
/// before anything runs (bcftools finds out once the output is open).
fn write_index_problem(cmd: &Cmd) -> Option<String> {
    let (fmt, output, output_type, naive) = match cmd {
        Cmd::View(a) => (a.write_index, a.output.as_deref(), a.output_type.as_deref(), None),
        Cmd::Norm(a) => (a.write_index, a.output.as_deref(), a.output_type.as_deref(), None),
        Cmd::Sort(a) => (a.write_index(), a.output.as_deref(), a.output_type(), None),
        Cmd::Concat(a) => (a.write_index(), a.output.as_deref(), a.output_type(), Some(a.naive_mode())),
        Cmd::Query(_) => (None, None, None, None),
    };
    let fmt = fmt?;
    if let Some(Some(mode)) = naive {
        return Some(format!("cannot --write-index in the {mode} mode"));
    }
    let output = output.unwrap_or(Path::new("-"));
    let (bcf, bgzf, _) = output_format(output_type, Some(output)).ok()?;
    mmvt::writer::index_path(output, fmt, bcf, bgzf).err().map(|e| format!("{e:#}"))
}

/// bcftools' reading of -O: a type letter (v, z, u, b) and an optional
/// level digit, or a level digit alone.
fn parse_output_type(t: &str) -> Result<(Option<char>, Option<u32>)> {
    let b = t.as_bytes();
    let (ty, rest) = match b.first() {
        Some(c @ (b'v' | b'z' | b'u' | b'b')) => (Some(*c as char), &b[1..]),
        _ => (None, b),
    };
    let level = match rest {
        [] if ty.is_some() => None,
        [d @ b'0'..=b'9'] => Some((d - b'0') as u32),
        _ => bail!("-O {t}: give v (plain VCF), z (BGZF VCF), b (BCF) or u (uncompressed BCF), with a level 0-9 after z or b"),
    };
    Ok((ty, level))
}

/// `-c` as bcftools 1.25 reads it: what to do about a bad REF, and whether
/// to set REF from the reference (s).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct CheckArg {
    check: Option<CheckRef>,
    case: AlleleCase,
    fix: bool,
}

/// bcftools 1.25's reading of `-c`: the letters e, w, x and s, and c or C
/// for the allele case; e wins over w, x and s. None of e, w, x and s: e
/// with a reference, else no checking. s alone neither stops, warns nor
/// leaves a record out.
fn parse_check_ref(s: &str) -> Result<CheckArg> {
    if s.is_empty() {
        bail!("-c needs one or more of e, w, x, s, c and C");
    }
    let (mut exit, mut warn, mut exclude, mut fix, mut case) = (false, false, false, false, AlleleCase::Keep);
    for ch in s.chars() {
        match ch {
            'e' => exit = true,
            'w' => warn = true,
            'x' => exclude = true,
            's' => fix = true,
            'c' | 'C' => {
                let mode = if ch == 'c' { AlleleCase::Fasta } else { AlleleCase::Upper };
                if case != AlleleCase::Keep && case != mode {
                    bail!("-c {s}: c and C cannot be combined");
                }
                case = mode;
            }
            _ => bail!("-c {s}: '{ch}' is not one of e, w, x, s, c and C"),
        }
    }
    let check = if exit {
        Some(CheckRef::Exit)
    } else if warn || exclude || fix {
        Some(CheckRef::Lenient { warn, exclude })
    } else {
        None
    };
    Ok(CheckArg { check, case, fix: fix && !exit })
}

/// bcftools 1.25's reading of `-m`.
fn parse_multiallelics(s: &str) -> Result<Multiallelics> {
    let (op, rest) = s.split_at(s.chars().next().map_or(0, char::len_utf8));
    let c = match rest {
        "" | "both" => Collapse::Both,
        "snps" => Collapse::Snps,
        "indels" => Collapse::Indels,
        "any" => Collapse::Any,
        _ if op != "-" && op != "+" => bail!("-m {s}: give - (split) or + (join), then snps, indels, both or any"),
        _ => bail!("-m {s}: the type is one of snps, indels, both and any"),
    };
    match op {
        "-" => Ok(Multiallelics::Split(c)),
        "+" => Ok(Multiallelics::Join(c)),
        _ => bail!("-m {s}: give - (split) or + (join), then snps, indels, both or any"),
    }
}

/// bcftools 1.25's reading of `-d`.
fn parse_rm_dup(s: &str) -> Result<RmDup> {
    Ok(match s {
        "snps" => RmDup::Snps,
        "indels" => RmDup::Indels,
        "both" => RmDup::Both,
        "all" | "any" => RmDup::All,
        "exact" | "none" => RmDup::Exact,
        _ => bail!("-d {s}: give snps, indels, both, all (any) or exact (none)"),
    })
}

/// `-m` given one or more times, as bcftools 1.25 reads it: the last + or -
/// wins, with the last type given.
fn parse_multiallelics_all(v: &[String]) -> Result<Option<Multiallelics>> {
    let mut out = None;
    let mut collapse = Collapse::Both;
    for s in v {
        let m = parse_multiallelics(s)?;
        let (Multiallelics::Split(c) | Multiallelics::Join(c)) = m;
        if s.len() > 1 {
            collapse = c;
        }
        out = Some(m);
    }
    Ok(out.map(|m| match m {
        Multiallelics::Split(_) => Multiallelics::Split(collapse),
        Multiallelics::Join(_) => Multiallelics::Join(collapse),
    }))
}

/// `-c` given one or more times: the letters add up, as in bcftools 1.25.
fn parse_check_ref_all(v: &[String]) -> Result<CheckArg> {
    if v.is_empty() {
        return Ok(CheckArg { check: None, case: AlleleCase::Keep, fix: false });
    }
    if v.iter().any(String::is_empty) {
        bail!("-c needs one or more of e, w, x, s, c and C");
    }
    parse_check_ref(&v.concat())
}

/// bcftools 1.25's reading of `-N NUM`: a number from 0 to 2^32-1 (strtod,
/// then cut to an integer).
fn parse_no_realign(s: &str) -> Result<u32> {
    let bad = || anyhow::anyhow!("could not parse argument: -N, --no-realign {s}");
    let v: f64 = s.trim_start().parse().map_err(|_| bad())?;
    if !(0.0..=u32::MAX as f64).contains(&v) {
        return Err(bad());
    }
    Ok(v as u32)
}

impl NormArgs {
    /// bcftools norm options mmvt does not have.
    fn refuse_unsupported(&self) -> Result<()> {
        let no = |what: &str, why: &str| bail!("{what} is not supported by mmvt norm{why}");
        if self.gff_annot.is_some() {
            return no("-g/--gff-annot (right-aligning indels in transcripts on the - strand)", "");
        }
        if self.right_align {
            return no("--right-align (a bcftools debugging option)", "");
        }
        Ok(())
    }

    /// The options that make, join or drop records.
    fn ops(&self) -> Result<NormOps> {
        let mut ops = NormOps {
            multiallelics: parse_multiallelics_all(&self.multiallelics)?,
            rm_dup: self.rm_dup.as_deref().map(parse_rm_dup).transpose()?,
            force: self.force,
            strict_filter: self.strict_filter,
            old_rec_tag: self.old_rec_tag.clone(),
            atomize: self.atomize,
            ..NormOps::default()
        };
        if let Some(o) = &self.atom_overlaps {
            ops.atom_overlaps_missing = match o.as_bytes().first() {
                Some(b'*') => false,
                Some(b'.') => true,
                _ => bail!("--atom-overlaps {o}: give '*' or . (perhaps you wanted --atom-overlaps '*')"),
            };
        }
        if let Some(n) = &self.no_realign {
            ops.realign_below = Some(parse_no_realign(n)?);
        }
        if self.do_not_normalize {
            ops.realign_below = Some(0);
        }
        if let Some(o) = &self.sort {
            ops.sort_lex = if o.eq_ignore_ascii_case("lex") {
                true
            } else if o.eq_ignore_ascii_case("pos") {
                false
            } else {
                bail!("--sort {o}: give pos or lex");
            };
        }
        ops.regions = self.regions.0.regions()?;
        let targets = match (&self.targets, &self.targets_file) {
            (Some(t), _) => Some(mmvt::view::Targets::parse(t)?),
            (_, Some(f)) => Some(mmvt::view::Targets::read_file(f)?),
            _ => None,
        };
        let overlap = self.targets_overlap.as_deref().map(mmvt::view::Overlap::parse).transpose()?;
        ops.targets = targets.map(|mut t| {
            if let Some(o) = overlap {
                t.overlap = o;
            }
            t
        });
        if self.remove_duplicates && ops.rm_dup.is_none() {
            warn!("-D is deprecated: it is -d exact");
            ops.rm_dup = Some(RmDup::Exact);
        }
        if let Some(m) = &self.multi_overlaps {
            ops.multi_overlaps_missing = match m.as_bytes().first() {
                Some(b'0') => false,
                Some(b'.') => true,
                _ => bail!("--multi-overlaps {m}: give 0 or ."),
            };
        }
        if let Some(k) = &self.keep_sum {
            if !k.eq_ignore_ascii_case("ad") {
                bail!("--keep-sum {k}: only AD is supported (as by bcftools 1.25)");
            }
            ops.keep_sum_ad = true;
        }
        if let Some(u) = &self.no_update {
            for t in u.split(',') {
                match t {
                    "AC" => ops.no_update_ac = true,
                    "AN" => ops.no_update_an = true,
                    _ => bail!("--no-update {u}: give AC, AN or AC,AN"),
                }
            }
        }
        Ok(ops)
    }
}

fn open_reference(path: &Path, threads: usize) -> Result<mmft::Indexed> {
    mmft::Indexed::open_or_build(path, threads)
        .map_err(|e| {
            let what = format!("cannot read the reference {}", path.display());
            // mmft's "cannot open PATH: ..." names the file already
            if e.to_string() == format!("cannot open {}", path.display()) {
                match e.downcast::<std::io::Error>() {
                    Ok(io) => anyhow::Error::new(io).context(what),
                    Err(e) => e,
                }
            } else {
                e.context(what)
            }
        })?
        .with_context(|| {
            format!(
                "the reference {} cannot be read at random: it must be plain FASTA or BGZF \
                 (`mmft seq {0} -o ref.fa.gz` writes BGZF), with lines of even length",
                path.display()
            )
        })
}

fn norm(a: &NormArgs, prov: &mmio::Provenance) -> Result<()> {
    let threads = a.threads();
    let (bcf, bgzf, level) = a.output_type()?;
    let CheckArg { check, case: allele_case, fix } = parse_check_ref_all(&a.check_ref)?;
    if a.site_win < 0 {
        bail!("--site-win {} must be 0 or more", a.site_win);
    }
    a.refuse_unsupported()?;
    let mut ops = a.ops()?;
    ops.fix_ref = fix;
    if a.fasta_ref.is_none() {
        if check.is_some() || allele_case == AlleleCase::Fasta {
            bail!("-c {}: checking REF, -c s and -c c need the reference (-f)", a.check_ref.concat());
        }
        if ops.multiallelics.is_none() && ops.rm_dup.is_none() && !ops.atomize && allele_case == AlleleCase::Keep {
            bail!("give the reference (-f), or -a, -m, -d or -c C");
        }
    }
    let reference = match &a.fasta_ref {
        Some(f) => {
            let r = Arc::new(open_reference(f, threads)?);
            detail!("reference {}: {} sequences", f.display(), fmt::count(r.fai.entries.len() as u64));
            Some(r)
        }
        None => None,
    };
    let out = a.output();
    let opts = NormOpts {
        check_ref: check.unwrap_or(CheckRef::Exit),
        allele_case,
        site_window: a.site_win,
        threads,
        bgzf,
        level,
        bcf,
        provenance: prov.wanted(a.output.as_deref()).then(|| prov.vcf_line()),
        chunk: a.chunk_bytes.unwrap_or(NormOpts::default().chunk),
        include: a.include.clone(),
        exclude: a.exclude.clone(),
        write_index: a.write_index,
    };
    let s = match reference {
        Some(r) if ops.is_empty() => mmvt::normalise_file(a.input(), r, out, &opts)?,
        r => mmvt::normalise_ops(a.input(), r, out, &opts, &ops)?,
    };
    warn_undeclared(&s, bcf);
    let n = &s.norm;
    let some = |n: u64, what: &str| if n > 0 { format!(", {} {what}", fmt::count(n)) } else { String::new() };
    step!(
        "{} records, {} realigned{}{}{}{}{}{}{}{}{}{}",
        fmt::count(n.total),
        fmt::count(n.changed),
        some(n.filtered, "left as they are by -i/-e"),
        some(n.split, "split"),
        if n.atomized > 0 {
            format!(", {} decomposed into {}", fmt::count(n.atomized), fmt::count(n.atoms))
        } else {
            String::new()
        },
        if fix {
            format!(
                ", {} REF checked ({} swapped with an ALT, {} set from the reference)",
                fmt::count(n.ref_checked),
                fmt::count(n.ref_swapped),
                fmt::count(n.ref_set)
            )
        } else {
            String::new()
        },
        some(n.dup_fixed, "with ALTs equal to REF dropped (-c s)"),
        some(n.joined, "joined"),
        some(n.dup_removed, "duplicates removed"),
        some(n.case_changed, "with letter case changed"),
        some(n.excluded, "left out (-c x)"),
        some(n.symbolic + n.spanning, "breakend, symbolic or '*' left as they are"),
    );
    if s.records != n.total {
        detail!("{} records written", fmt::count(s.records));
    }
    let bad = n.ref_mismatch + n.non_acgtn + n.dup_allele;
    if bad > 0 {
        warn!(
            "{} records with a bad REF or ALT ({} REF mismatches, {} with other than ACGTN, {} ALT equal to REF){}",
            fmt::count(bad),
            fmt::count(n.ref_mismatch),
            fmt::count(n.non_acgtn),
            fmt::count(n.dup_allele),
            if n.excluded == 0 {
                "; kept as they were".to_string()
            } else if n.excluded == bad {
                "; left out".to_string()
            } else {
                // bcftools never leaves out a record whose ALT is REF
                format!("; {} left out, {} kept as they were", fmt::count(n.excluded), fmt::count(bad - n.excluded))
            }
        );
    }
    for w in s.warnings.iter().take(10) {
        warn!("{w}");
    }
    if n.unsized_sv > 0 {
        warn!(
            "{} <DEL> records of unknown length (no END or SVLEN) were moved to the start of their sequence, \
             as bcftools 1.25 moves them; give them END or SVLEN",
            fmt::count(n.unsized_sv)
        );
    }
    if s.out_of_order > 0 {
        warn!(
            "{} records moved further left than --site-win {} bp and are out of order (bcftools leaves them so too); \
             sort the output, or rerun with a larger -w",
            fmt::count(s.out_of_order),
            a.site_win
        );
    }
    if let Some(p) = &s.path {
        let size = std::fs::metadata(p).map(|m| fmt::bytes(m.len())).unwrap_or_default();
        step!("wrote {} ({size})", p.display());
    }
    Ok(())
}

/// The command line with `norm -N10` written `--no-realign=10`: getopt
/// takes an optional value joined to a short option, which clap cannot
/// (`-N 10` stays a bare -N followed by the file 10, as in bcftools).
fn joined_optional_values(args: impl IntoIterator<Item = std::ffi::OsString>) -> Vec<std::ffi::OsString> {
    let mut norm = false;
    let mut out = Vec::new();
    for (i, a) in args.into_iter().enumerate() {
        if i > 0 && !norm && a == "norm" {
            norm = true;
        } else if norm
            && let Some(s) = a.to_str()
            && let Some(v) = s.strip_prefix("-N")
            && !v.is_empty()
            && !v.starts_with('=')
        {
            out.push(format!("--no-realign={v}").into());
            continue;
        }
        out.push(a);
    }
    out
}

fn main() {
    let cli = Cli::parse_from(getopt_w(joined_optional_values(std::env::args_os())));
    if let Cmd::Norm(a) = &cli.cmd
        && a.fasta_ref.is_none()
        && a.multiallelics.is_empty()
        && a.rm_dup.is_none()
        && !a.remove_duplicates
        && !a.atomize
        && !a.check_ref.iter().any(|c| c.contains('C'))
    {
        eprintln!("mmvt: error: norm needs the reference (-f), or -a, -m, -d or -c C");
        std::process::exit(2);
    }
    if let Some(msg) = write_index_problem(&cli.cmd) {
        eprintln!("mmvt: error: {msg}");
        std::process::exit(2);
    }
    let (name, threads, inputs, output, no_prov, prov_full) = match &cli.cmd {
        Cmd::Norm(a) => (
            "norm",
            a.threads(),
            std::iter::once(a.input().to_path_buf()).chain(a.fasta_ref.clone()).collect(),
            a.output.clone(),
            a.no_provenance,
            a.provenance_full,
        ),
        Cmd::View(a) => ("view", a.threads(), vec![a.input().to_path_buf()], a.output.clone(), a.no_provenance, a.provenance_full),
        Cmd::Sort(a) => ("sort", a.threads(), vec![a.input().to_path_buf()], a.output.clone(), a.no_provenance, a.provenance_full),
        Cmd::Concat(a) => {
            if let Some(msg) = a.check() {
                eprintln!("mmvt: error: {msg}");
                std::process::exit(2);
            }
            let inputs = match a.inputs() {
                Ok(v) if !v.is_empty() => v,
                Ok(_) => {
                    eprintln!("mmvt: error: concat needs files to join (or -f FILE)");
                    std::process::exit(2);
                }
                Err(e) => {
                    eprintln!("mmvt: error: {e:#}");
                    std::process::exit(1);
                }
            };
            ("concat", a.threads(), inputs, a.output.clone(), a.no_provenance, a.provenance_full)
        }
        // text output: no header to carry provenance
        Cmd::Query(a) => ("query", a.threads(), vec![a.input().to_path_buf()], a.output.clone(), true, false),
    };
    if let Some(log) = cli.log.file() {
        let clash = inputs.iter().chain(output.iter()).any(|f| same_file(log, f));
        if clash {
            eprintln!("mmvt: error: --log {} is an input or the output: give the run log a file of its own", log.display());
            std::process::exit(2);
        }
    }
    let prov = mmio::provenance!()
        .args(std::env::args_os().skip(1))
        .off(no_prov)
        .full(prov_full)
        .inputs(inputs.iter().filter(|p| p.as_os_str() != "-"));
    let level = match &cli.cmd {
        Cmd::Norm(a) => mmio::log::Level::from_flags(cli.log.verbose + a.verbose_short, cli.log.quiet || a.quiet_short),
        Cmd::View(_) | Cmd::Sort(_) | Cmd::Concat(_) | Cmd::Query(_) => cli.log.level(),
    };
    let run_log = mmio::log::init(
        mmio::log::config!()
            .command(name)
            .level(level)
            .log_file(cli.log.file())
            .threads(threads)
            .data_to_stdout(output.as_deref().is_none_or(|o| o.as_os_str() == "-"))
            .inputs(&inputs)
            .provenance(&prov),
    );
    let run_log = match run_log {
        Ok(r) => r,
        Err(e) => {
            let file = cli.log.file().map(|p| p.display().to_string()).unwrap_or_default();
            // mm-io's error names the file when it could not create it
            if !file.is_empty() && e.to_string().contains(&file) {
                eprintln!("mmvt: error: cannot write the run log: {e}");
            } else {
                eprintln!("mmvt: error: cannot write the run log {file}: {e}");
            }
            std::process::exit(1);
        }
    };
    let r = match &cli.cmd {
        Cmd::Norm(a) => norm(a, &prov),
        Cmd::View(a) => view(a, &prov),
        Cmd::Sort(a) => cli_sort::sort(a, &prov),
        Cmd::Concat(a) => cli_sort::concat(a, &inputs, &prov),
        Cmd::Query(a) => query(a),
    };
    match r {
        Ok(()) => drop(run_log),
        // a closed pipe (`| head`) ends the output quietly
        Err(e)
            if e.chain().any(|c| {
                c.downcast_ref::<std::io::Error>().is_some_and(|io| io.kind() == std::io::ErrorKind::BrokenPipe)
            }) =>
        {
            run_log.exit(0)
        }
        Err(e) => run_log.fail(format!("{e:#}")),
    }
}

/// Whether two paths name the same file (also through links); paths that
/// don't exist yet are compared as given.
fn same_file(a: &Path, b: &Path) -> bool {
    match (std::fs::canonicalize(a), std::fs::canonicalize(b)) {
        (Ok(x), Ok(y)) => x == y,
        (Err(_), Err(_)) => a == b,
        _ => false,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use clap::CommandFactory;

    #[test]
    fn the_command_line_is_consistent() {
        Cli::command().debug_assert();
    }

    #[test]
    fn check_ref_is_read_as_bcftools_reads_it() {
        let p = |s| {
            let c = parse_check_ref(s).unwrap();
            (c.check, c.case)
        };
        let keep = AlleleCase::Keep;
        let exit = Some(CheckRef::Exit);
        assert_eq!(p("e"), (exit, keep));
        assert_eq!(p("we"), (exit, keep));
        assert_eq!(p("w"), (Some(CheckRef::Lenient { warn: true, exclude: false }), keep));
        assert_eq!(p("x"), (Some(CheckRef::Lenient { warn: false, exclude: true }), keep));
        assert_eq!(p("wx"), (Some(CheckRef::Lenient { warn: true, exclude: true }), keep));
        assert_eq!(p("c"), (None, AlleleCase::Fasta));
        assert_eq!(p("wC"), (Some(CheckRef::Lenient { warn: true, exclude: false }), AlleleCase::Upper));
        assert_eq!(p("cc"), (None, AlleleCase::Fasta));
        assert!(parse_check_ref("cC").is_err());
        assert!(parse_check_ref("q").is_err());
        assert!(parse_check_ref("").is_err());
        // s: REF set from the reference; alone it neither stops, warns nor
        // leaves a record out; e wins over it
        let fix = |s| parse_check_ref(s).unwrap().fix;
        assert_eq!(p("s"), (Some(CheckRef::Lenient { warn: false, exclude: false }), keep));
        assert!(fix("s") && fix("ws") && fix("xsC"));
        assert!(!fix("es") && !fix("w"));
        assert_eq!(p("es"), (exit, keep));
        assert_eq!(p("ws"), (Some(CheckRef::Lenient { warn: true, exclude: false }), keep));
    }

    #[test]
    fn atomize_and_other_bcftools_options_are_read_as_bcftools_reads_them() {
        let ops = |args: &[&str]| {
            let mut v = vec!["mmvt", "norm"];
            v.extend_from_slice(args);
            let v = joined_optional_values(v.into_iter().map(std::ffi::OsString::from));
            let Cmd::Norm(a) = Cli::try_parse_from(v).unwrap().cmd else { unreachable!() };
            a.ops()
        };
        let o = ops(&["-a", "in.vcf"]).unwrap();
        assert!(o.atomize && !o.atom_overlaps_missing && !o.is_empty());
        assert!(ops(&["-a", "--atom-overlaps", ".", "in.vcf"]).unwrap().atom_overlaps_missing);
        // only the first letter counts, as in bcftools
        assert!(!ops(&["-a", "--atom-overlaps", "*x", "in.vcf"]).unwrap().atom_overlaps_missing);
        assert!(ops(&["-a", "--atom-overlaps", "0", "in.vcf"]).is_err());
        assert_eq!(ops(&["-N", "in.vcf"]).unwrap().realign_below, Some(0));
        assert_eq!(ops(&["-N10", "in.vcf"]).unwrap().realign_below, Some(10));
        assert_eq!(ops(&["--no-realign=2.5", "in.vcf"]).unwrap().realign_below, Some(2));
        assert_eq!(ops(&["--do-not-normalize", "in.vcf"]).unwrap().realign_below, Some(0));
        assert!(ops(&["-N-1", "in.vcf"]).is_err());
        assert!(ops(&["-Nx", "in.vcf"]).is_err());
        assert!(ops(&["-S", "LEX", "in.vcf"]).unwrap().sort_lex);
        assert!(!ops(&["-S", "pos", "in.vcf"]).unwrap().sort_lex);
        assert!(ops(&["-S", "alpha", "in.vcf"]).is_err());
        // -N then a word: the word is the file, as getopt reads it
        let Cmd::Norm(a) = Cli::try_parse_from(["mmvt", "norm", "-N", "10"]).unwrap().cmd else { unreachable!() };
        assert_eq!(a.file.as_deref(), Some(Path::new("10")));
        // options bcftools has and mmvt does not are refused
        for args in [&["-g", "a.gff"][..], &["--right-align"]] {
            let mut v = vec!["mmvt", "norm", "-f", "r.fa"];
            v.extend_from_slice(args);
            v.push("in.vcf");
            let Cmd::Norm(a) = Cli::try_parse_from(v).unwrap().cmd else { unreachable!() };
            assert!(a.refuse_unsupported().is_err(), "{args:?}");
        }
        // -W is taken (docs/index.md)
        for args in [&["-W"][..], &["--write-index=tbi"]] {
            let mut v = vec!["mmvt", "norm", "-f", "r.fa"];
            v.extend_from_slice(args);
            v.push("in.vcf");
            let Cmd::Norm(a) = Cli::try_parse_from(v).unwrap().cmd else { unreachable!() };
            assert!(a.refuse_unsupported().is_ok() && a.write_index.is_some(), "{args:?}");
        }
        // and so are -i and -e (docs/expressions.md)
        for args in [&["-i", "QUAL>1"][..], &["-e", "QUAL>1"]] {
            let mut v = vec!["mmvt", "norm", "-f", "r.fa"];
            v.extend_from_slice(args);
            v.push("in.vcf");
            let Cmd::Norm(a) = Cli::try_parse_from(v).unwrap().cmd else { unreachable!() };
            assert!(a.refuse_unsupported().is_ok() && (a.include.is_some() || a.exclude.is_some()), "{args:?}");
        }
    }

    #[test]
    fn multiallelic_and_duplicate_options_are_read_as_bcftools_reads_them() {
        assert_eq!(parse_multiallelics("-").unwrap(), Multiallelics::Split(Collapse::Both));
        assert_eq!(parse_multiallelics("+any").unwrap(), Multiallelics::Join(Collapse::Any));
        assert_eq!(parse_multiallelics("-snps").unwrap(), Multiallelics::Split(Collapse::Snps));
        assert!(parse_multiallelics("any").is_err());
        assert!(parse_multiallelics("+all").is_err());
        assert!(parse_multiallelics("").is_err());
        assert_eq!(parse_rm_dup("none").unwrap(), RmDup::Exact);
        assert_eq!(parse_rm_dup("any").unwrap(), RmDup::All);
        assert!(parse_rm_dup("exactly").is_err());
        let cli = Cli::try_parse_from(["mmvt", "norm", "-m", "-any", "-d", "both", "in.vcf"]).unwrap();
        let Cmd::Norm(a) = cli.cmd else { unreachable!() };
        let ops = a.ops().unwrap();
        assert_eq!(ops.multiallelics, Some(Multiallelics::Split(Collapse::Any)));
        assert_eq!(ops.rm_dup, Some(RmDup::Both));
        let cli = Cli::try_parse_from(["mmvt", "norm", "-m-", "in.vcf"]).unwrap();
        let Cmd::Norm(a) = cli.cmd else { unreachable!() };
        assert_eq!(a.ops().unwrap().multiallelics, Some(Multiallelics::Split(Collapse::Both)));
        // given again: the last + or - wins, with the last type given; the
        // letters of -c add up; other options take the last value
        let cli = Cli::try_parse_from(["mmvt", "norm", "-m-snps", "-m+", "-c", "C", "-c", "w", "-d", "all", "-d", "snps", "in.vcf"]).unwrap();
        let Cmd::Norm(a) = cli.cmd else { unreachable!() };
        let ops = a.ops().unwrap();
        assert_eq!(ops.multiallelics, Some(Multiallelics::Join(Collapse::Snps)));
        assert_eq!(ops.rm_dup, Some(RmDup::Snps));
        let c = parse_check_ref_all(&a.check_ref).unwrap();
        assert_eq!((c.check, c.case), (Some(CheckRef::Lenient { warn: true, exclude: false }), AlleleCase::Upper));
        assert!(parse_check_ref_all(&["w".into(), String::new()]).is_err());
        // -d and -D: the last given wins
        let dup = |args: &[&str]| {
            let mut v = vec!["mmvt", "norm"];
            v.extend_from_slice(args);
            let Cmd::Norm(a) = Cli::try_parse_from(v).unwrap().cmd else { unreachable!() };
            a.ops().unwrap().rm_dup
        };
        assert_eq!(dup(&["-d", "snps", "-D", "in.vcf"]), Some(RmDup::Exact));
        assert_eq!(dup(&["-D", "-d", "snps", "in.vcf"]), Some(RmDup::Snps));
        assert_eq!(dup(&["-D", "in.vcf"]), Some(RmDup::Exact));
    }

    #[test]
    fn bcftools_command_lines_parse() {
        let cli = Cli::try_parse_from(["mmvt", "norm", "-f", "r.fa", "--no-version", "-c", "w", "-w", "500", "-O", "z", "in.vcf"]).unwrap();
        let Cmd::Norm(a) = cli.cmd else { unreachable!() };
        // htslib's default level 6 is libdeflate's 7
        assert_eq!(a.output_type().unwrap(), (Some(false), Some(true), 7));
        assert_eq!(a.site_win, 500);
    }

    #[test]
    fn output_types_follow_bcftools() {
        let t = |args: &[&str]| {
            let mut v = vec!["mmvt", "norm", "-f", "r.fa"];
            v.extend_from_slice(args);
            let Cmd::Norm(a) = Cli::try_parse_from(v).unwrap().cmd else { unreachable!() };
            a.output_type()
        };
        let (bcf, bgzf, raw) = (Some(true), Some(true), Some(false));
        assert_eq!(t(&["-O", "b"]).unwrap(), (bcf, bgzf, 7));
        assert_eq!(t(&["-O", "b0"]).unwrap(), (bcf, bgzf, 0));
        assert_eq!(t(&["-O", "b9"]).unwrap(), (bcf, bgzf, 12));
        assert_eq!(t(&["-O", "u"]).unwrap(), (bcf, raw, 0));
        assert!(t(&["-O", "u0"]).is_err());
        assert!(t(&["-O", "u5", "-o", "x.bcf"]).is_err());
        assert!(t(&["-O", "q"]).is_err());
        assert!(t(&["-O", "b10"]).is_err());
        // the name wins, as for bcftools
        assert_eq!(t(&["-o", "x.bcf"]).unwrap(), (bcf, bgzf, 7));
        assert_eq!(t(&["-O", "z", "-o", "x.BCF"]).unwrap(), (bcf, bgzf, 7));
        assert_eq!(t(&["-O", "u", "-o", "x.bcf"]).unwrap(), (bcf, raw, 0));
        assert_eq!(t(&["-O", "b", "-o", "x.vcf"]).unwrap(), (raw, raw, 7));
        assert_eq!(t(&["-O", "u0", "-o", "x.vcf"]).unwrap(), (raw, raw, 0));
        assert_eq!(t(&["-O", "b0", "-o", "x.vcf.gz"]).unwrap(), (raw, bgzf, 0));
        assert_eq!(t(&["-O", "5"]).unwrap(), (raw, raw, 6));
        assert_eq!(t(&["-O", "5", "-o", "x.bcf"]).unwrap(), (bcf, bgzf, 6));
        // other names follow -O, or mmvt's own rule without it (.gz is BGZF)
        assert_eq!(t(&["-O", "u", "-o", "x.gz"]).unwrap(), (bcf, raw, 0));
        assert_eq!(t(&["-o", "x.gz"]).unwrap(), (None, None, 7));
    }

    #[test]
    fn write_index_reads_as_bcftools_reads_it() {
        use mmvt::index::IndexFormat::{Csi, Tbi};
        let w = |cmd: &str, args: &[&str]| {
            let mut v = vec!["mmvt", cmd];
            v.extend_from_slice(args);
            v.push("in.vcf");
            match Cli::try_parse_from(getopt_w(v.iter().map(std::ffi::OsString::from))).map(|c| c.cmd) {
                Ok(Cmd::View(a)) => Ok(a.write_index),
                Ok(Cmd::Norm(a)) => Ok(a.write_index),
                Ok(Cmd::Sort(a)) => Ok(a.write_index()),
                Ok(Cmd::Concat(a)) => Ok(a.write_index()),
                Ok(_) => unreachable!(),
                Err(e) => Err(e.to_string()),
            }
        };
        for cmd in ["view", "norm", "sort", "concat"] {
            assert_eq!(w(cmd, &[]).unwrap(), None);
            assert_eq!(w(cmd, &["-W"]).unwrap(), Some(Csi), "{cmd}");
            assert_eq!(w(cmd, &["--write-index"]).unwrap(), Some(Csi));
            assert_eq!(w(cmd, &["--write-index=tbi"]).unwrap(), Some(Tbi));
            assert_eq!(w(cmd, &["--write-index=csi"]).unwrap(), Some(Csi));
            assert_eq!(w(cmd, &["-W=tbi"]).unwrap(), Some(Tbi));
            // getopt's optional argument after '=' keeps the '='
            assert_eq!(w(cmd, &["--write-index==tbi"]).unwrap(), Some(Tbi));
            assert!(w(cmd, &["--write-index=bai"]).is_err());
            // attached, as getopt takes it (not -W -t bi)
            assert_eq!(w(cmd, &["-Wtbi"]).unwrap(), Some(Tbi));
            assert_eq!(w(cmd, &["-Wcsi"]).unwrap(), Some(Csi));
            assert!(w(cmd, &["-Wbai"]).is_err());
        }
        // `-W tbi`: tbi is the input (and in.vcf one too many for view)
        assert!(w("sort", &["-W", "tbi"]).is_err());
    }
}
