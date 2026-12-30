//! The mmvt command.

use anyhow::{Context, Result, bail};
use clap::{Parser, Subcommand};
use mmio::log::{detail, fmt, step, warn};
use mmvt::{AlleleCase, CheckRef, NormOpts};
use std::path::{Path, PathBuf};
use std::sync::Arc;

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
(time, CPU, peak memory). Errors come last, as `mmvt: error: ...`. -q keeps stderr to warnings and
errors, -v adds details, --log FILE writes everything to FILE. stdout carries only the data.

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
    log: mmio::log::LogArgs,
}

#[derive(Subcommand)]
enum Cmd {
    /// Left-align and trim indels, and check REF, against the reference
    /// (bcftools norm -f REF)
    #[command(after_help = NORM_HELP)]
    Norm(NormArgs),
    /// Convert between VCF and BCF, as bcftools view does (no filtering)
    #[command(after_help = VIEW_HELP)]
    View(ViewArgs),
    /// Print fields of each record in a format of your own (bcftools query)
    #[command(after_help = QUERY_HELP)]
    Query(QueryArgs),
}

const QUERY_HELP: &str = "\
Examples:
  mmvt query -f '%CHROM\\t%POS\\t%REF\\t%ALT[\\t%GT]\\n' calls.vcf.gz
  mmvt query -H -f '%CHROM:%POS %INFO/DP{0}[ %SAMPLE=%AD]\\n' -s a,b calls.bcf
  mmvt query -l calls.vcf.gz

The format is bcftools query's: %CHROM %POS %POS0 %END %END0 %ID %REF %ALT %ALT{N} %FIRST_ALT
%QUAL %FILTER %TYPE %IS_TS %MASK %LINE %_CHROM_POS_ID %RSX, INFO tags as %TAG or %INFO/TAG (with
{N} for one value), %INFO for the whole column, %FORMAT for FORMAT and the samples; in [...], once
per sample: %SAMPLE, FORMAT tags (%AD{1}), %GT %TGT %IUPACGT %PBINOM(TAG); and %_GT_TO_PROB3,
%_PL_TO_PROB3, %_GP_TO_PROB3, %_GT_TO_HAP, %_GT_TO_HAP2. \\n and \\t are newline and tab. Output
is what bcftools 1.25 prints, byte for byte, but for the cases docs/query.md lists (a GT keeps
VCFv4.4's leading phase, an empty FORMAT string prints `.`). Not supported: -i/-e, -r/-R/-t/-T,
several files, and the expression functions (%SUM(...), N_PASS(...), ...).";

#[derive(clap::Args)]
struct QueryArgs {
    /// Input VCF (plain, gzip, BGZF or zstd) or BCF; `-` or nothing for stdin
    file: Option<PathBuf>,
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
}

impl QueryArgs {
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
    let Some(format) = &a.format else {
        bail!("give the format with -f, as for bcftools query (e.g. -f '%CHROM\\t%POS[\\t%GT]\\n')");
    };
    let opts = mmvt::QueryOpts {
        format: format.clone(),
        header: a.print_header,
        samples,
        force_samples: a.force_samples,
        allow_undef_tags: a.allow_undef_tags,
        auto_newline: !a.no_newline,
        threads: a.threads(),
        chunk: a.chunk_bytes.unwrap_or(mmvt::QueryOpts::default().chunk),
    };
    let s = mmvt::query_file(a.input(), a.output(), &opts)?;
    step!("{} records", fmt::count(s.records));
    Ok(())
}

const VIEW_HELP: &str = "\
Examples:
  mmvt view calls.vcf.gz -o calls.bcf
  mmvt view -O u calls.bcf | some-tool

Every record is read and written again as htslib does (`bcftools view --no-version`), so VCF
text comes out as htslib formats it (floats, header lines). Records are not checked against a
reference or reordered. A contig, FILTER, INFO or FORMAT name missing from the header is an
error (bcftools adds a header line for it, but not to the header it has already written).";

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
}

const NORM_HELP: &str = "\
Examples:
  mmvt norm -f hap1.fa calls.vcf.gz -o calls.norm.vcf.gz
  some-caller | mmvt norm -f ref.fa -c w > out.vcf

What changes, as bcftools norm -f: indels are shifted left through repeats and trimmed to one
anchor base; MNPs and complex alleles lose bases shared by all alleles at either end; <DEL>
alleles are realigned using the bases they delete, <DUP> ones using the bases they duplicate
(from END or SVLEN); INFO/END follows a moved record. Breakends (single ones too), '*', other
symbolic alleles and a symbolic ALT among several ALTs are left as they are. Alleles keep their
letter case unless -c c or -c C asks otherwise. Records that move are put back in order within
--site-win bases; one moved further is written out of order (as by bcftools), and mmvt warns.";

#[derive(clap::Args)]
struct NormArgs {
    /// Input VCF (plain, gzip, BGZF or zstd) or BCF; `-` or nothing for stdin
    file: Option<PathBuf>,
    /// Reference FASTA (plain or BGZF; a .fai is used if fresh, else built
    /// in memory)
    #[arg(short = 'f', long = "fasta-ref", value_name = "FASTA")]
    fasta_ref: PathBuf,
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
    /// x leaves the record out (wx: both). Add c to write REF in the
    /// reference's case (ALTs in the case of its first base), or C for
    /// uppercase (as bcftools 1.25)
    #[arg(short = 'c', long = "check-ref", value_name = "e|w|x|wx|c|C", default_value = "e")]
    check_ref: String,
    /// How far (bp) a record may move left and still be put back in order
    #[arg(short = 'w', long = "site-win", value_name = "INT", default_value_t = 1000)]
    site_win: i64,
    /// Threads [default: $LSB_DJOB_NUMPROC, else up to 8]
    #[arg(short = 'j', long)]
    threads: Option<usize>,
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
    let vcf_level = level.unwrap_or(mmio::bgzf::DEFAULT_LEVEL);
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
    let opts = NormOpts {
        threads: a.threads(),
        bgzf,
        level,
        bcf,
        provenance: prov.wanted(a.output.as_deref()).then(|| prov.vcf_line()),
        chunk: a.chunk_bytes.unwrap_or(NormOpts::default().chunk),
        ..NormOpts::default()
    };
    let s = mmvt::convert_file(a.input(), a.output(), &opts)?;
    step!("{} records", fmt::count(s.records));
    if let Some(p) = &s.path {
        let size = std::fs::metadata(p).map(|m| fmt::bytes(m.len())).unwrap_or_default();
        step!("wrote {} ({size})", p.display());
    }
    Ok(())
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

/// bcftools 1.25's reading of `-c`: the letters e, w, x and s (s, fix REF,
/// is not supported here), and c or C for the allele case; e wins over w
/// and x; none of e, w and x means e.
fn parse_check_ref(s: &str) -> Result<(CheckRef, AlleleCase)> {
    if s.is_empty() {
        bail!("-c needs one or more of e, w, x, c and C");
    }
    let (mut exit, mut warn, mut exclude, mut case) = (false, false, false, AlleleCase::Keep);
    for ch in s.chars() {
        match ch {
            'e' => exit = true,
            'w' => warn = true,
            'x' => exclude = true,
            's' => bail!("-c {s}: setting REF from the reference (bcftools' -c s) is not supported; use e, w, x or wx"),
            'c' | 'C' => {
                let mode = if ch == 'c' { AlleleCase::Fasta } else { AlleleCase::Upper };
                if case != AlleleCase::Keep && case != mode {
                    bail!("-c {s}: c and C cannot be combined");
                }
                case = mode;
            }
            _ => bail!("-c {s}: '{ch}' is not one of e, w, x, c and C"),
        }
    }
    let check = if exit || !(warn || exclude) { CheckRef::Exit } else { CheckRef::Lenient { warn, exclude } };
    Ok((check, case))
}

fn open_reference(path: &Path, threads: usize) -> Result<mmft::Indexed> {
    mmft::Indexed::open_or_build(path, threads)
        .with_context(|| format!("cannot read the reference {}", path.display()))?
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
    let (check_ref, allele_case) = parse_check_ref(&a.check_ref)?;
    if a.site_win < 0 {
        bail!("--site-win {} must be 0 or more", a.site_win);
    }
    let reference = Arc::new(open_reference(&a.fasta_ref, threads)?);
    detail!("reference {}: {} sequences", a.fasta_ref.display(), fmt::count(reference.fai.entries.len() as u64));
    let out = a.output();
    let opts = NormOpts {
        check_ref,
        allele_case,
        site_window: a.site_win,
        threads,
        bgzf,
        level,
        bcf,
        provenance: prov.wanted(a.output.as_deref()).then(|| prov.vcf_line()),
        chunk: a.chunk_bytes.unwrap_or(NormOpts::default().chunk),
    };
    let s = mmvt::normalise_file(a.input(), reference, out, &opts)?;
    let n = &s.norm;
    step!(
        "{} records, {} realigned{}{}{}",
        fmt::count(n.total),
        fmt::count(n.changed),
        if n.case_changed > 0 { format!(", {} with letter case changed", fmt::count(n.case_changed)) } else { String::new() },
        if n.excluded > 0 { format!(", {} left out (-c x)", fmt::count(n.excluded)) } else { String::new() },
        if n.symbolic + n.spanning > 0 {
            format!(", {} breakend, symbolic or '*' left as they are", fmt::count(n.symbolic + n.spanning))
        } else {
            String::new()
        }
    );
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
        for w in s.warnings.iter().take(10) {
            warn!("{w}");
        }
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

fn main() {
    let cli = Cli::parse();
    let (name, threads, inputs, output, no_prov, prov_full) = match &cli.cmd {
        Cmd::Norm(a) => (
            "norm",
            a.threads(),
            vec![a.input().to_path_buf(), a.fasta_ref.clone()],
            a.output.clone(),
            a.no_provenance,
            a.provenance_full,
        ),
        Cmd::View(a) => ("view", a.threads(), vec![a.input().to_path_buf()], a.output.clone(), a.no_provenance, a.provenance_full),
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
    let run_log = mmio::log::init(
        mmio::log::config!()
            .command(name)
            .level(cli.log.level())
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
            eprintln!("mmvt: error: cannot write the run log {file}: {e}");
            std::process::exit(1);
        }
    };
    let r = match &cli.cmd {
        Cmd::Norm(a) => norm(a, &prov),
        Cmd::View(a) => view(a, &prov),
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
        let p = |s| parse_check_ref(s).unwrap();
        let keep = AlleleCase::Keep;
        assert_eq!(p("e"), (CheckRef::Exit, keep));
        assert_eq!(p("we"), (CheckRef::Exit, keep));
        assert_eq!(p("w"), (CheckRef::Lenient { warn: true, exclude: false }, keep));
        assert_eq!(p("x"), (CheckRef::Lenient { warn: false, exclude: true }, keep));
        assert_eq!(p("wx"), (CheckRef::Lenient { warn: true, exclude: true }, keep));
        assert_eq!(p("c"), (CheckRef::Exit, AlleleCase::Fasta));
        assert_eq!(p("wC"), (CheckRef::Lenient { warn: true, exclude: false }, AlleleCase::Upper));
        assert_eq!(p("cc"), (CheckRef::Exit, AlleleCase::Fasta));
        assert!(parse_check_ref("cC").is_err());
        assert!(parse_check_ref("q").is_err());
        assert!(parse_check_ref("").is_err());
        assert!(parse_check_ref("s").is_err());
    }

    #[test]
    fn bcftools_command_lines_parse() {
        let cli = Cli::try_parse_from(["mmvt", "norm", "-f", "r.fa", "--no-version", "-c", "w", "-w", "500", "-O", "z", "in.vcf"]).unwrap();
        let Cmd::Norm(a) = cli.cmd else { unreachable!() };
        assert_eq!(a.output_type().unwrap(), (Some(false), Some(true), mmio::bgzf::DEFAULT_LEVEL));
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
        assert_eq!(t(&["-O", "b", "-o", "x.vcf"]).unwrap(), (raw, raw, 6));
        assert_eq!(t(&["-O", "u0", "-o", "x.vcf"]).unwrap(), (raw, raw, 0));
        assert_eq!(t(&["-O", "b0", "-o", "x.vcf.gz"]).unwrap(), (raw, bgzf, 0));
        assert_eq!(t(&["-O", "5"]).unwrap(), (raw, raw, 5));
        assert_eq!(t(&["-O", "5", "-o", "x.bcf"]).unwrap(), (bcf, bgzf, 6));
        // other names follow -O, or mmvt's own rule without it (.gz is BGZF)
        assert_eq!(t(&["-O", "u", "-o", "x.gz"]).unwrap(), (bcf, raw, 0));
        assert_eq!(t(&["-o", "x.gz"]).unwrap(), (None, None, 6));
    }
}
