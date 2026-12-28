//! The mmvt command.

use anyhow::{Context, Result, bail};
use clap::{Parser, Subcommand};
use mmio::log::{detail, fmt, step, warn};
use mmvt::{AlleleCase, CheckRef, NormOpts};
use std::path::{Path, PathBuf};
use std::sync::Arc;

/// What `mmvt --help` adds below the commands.
const AFTER_HELP: &str = "\
Input is VCF text: plain, gzip, BGZF or zstd; `-` or nothing reads stdin. Output goes to stdout,
or to -o FILE (`.gz` or `.bgz` writes BGZF, on all threads). The reference is FASTA, plain or
BGZF, with or without a .fai (one is built in memory if there is none). Exit status: 0 done,
1 an error (part of the output may already be out: use it only after a 0), 2 a wrong command line.

mmvt norm writes what bcftools 1.25 writes, byte for byte, given input that htslib writes
unchanged (as mmvt's own writer does, or as `bcftools view` leaves it). These two are the same:
  bcftools norm -f REF --no-version [-c e|w|x|wx][c|C] [-w N] [-O v|z] [-o OUT] F
  mmvt norm -f REF --no-provenance [-c e|w|x|wx][c|C] [-w N] [-O v|z] [-o OUT] F
mmvt changes only POS, REF, ALT and INFO/END of the records it realigns and copies every other
byte. bcftools reformats every line through htslib, so on other input the two can differ in
formatting (float digits, header lines).

stderr says what mmvt is doing: a start line, progress on runs of more than 2 s, and a summary
(time, CPU, peak memory). Errors come last, as `mmvt: error: ...`. -q keeps stderr to warnings and
errors, -v adds details, --log FILE writes everything to FILE. stdout carries only the data.

Each VCF written to a file carries a provenance line, `##mm={json}` (tool, version, command,
input fingerprints), last among the ## lines; --no-provenance or MM_NO_PROVENANCE=1 leaves it out.
Index the output with `mmbt index` or `tabix -p vcf`.";

#[derive(Parser)]
#[command(
    name = "mmvt",
    version,
    long_version = concat!(env!("CARGO_PKG_VERSION"), " (normalisation matches bcftools 1.25)"),
    about = "Writes VCF and normalises variants against the reference, as bcftools norm -f does, byte for byte",
    long_about = "mmvt: writes VCF 4.3 and normalises variants against the reference (left-aligned, trimmed,\nREF checked), as bcftools norm -f does, byte for byte.",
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
    /// Input VCF: plain, gzip, BGZF or zstd; `-` or nothing for stdin
    file: Option<PathBuf>,
    /// Reference FASTA (plain or BGZF; a .fai is used if fresh, else built
    /// in memory)
    #[arg(short = 'f', long = "fasta-ref", value_name = "FASTA")]
    fasta_ref: PathBuf,
    /// Write to FILE instead of stdout (`.gz`/`.bgz` writes BGZF)
    #[arg(short = 'o', long, value_name = "FILE")]
    output: Option<PathBuf>,
    /// v: plain VCF, z: BGZF, z0..z9: BGZF at that level [default: from
    /// the -o name]
    #[arg(short = 'O', long = "output-type", value_name = "v|z[0-9]")]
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

    /// BGZF or not, and the level, from -O.
    fn output_type(&self) -> Result<(Option<bool>, u32)> {
        let Some(t) = self.output_type.as_deref() else {
            return Ok((None, mmio::bgzf::DEFAULT_LEVEL));
        };
        match t.as_bytes() {
            [b'v'] => Ok((Some(false), mmio::bgzf::DEFAULT_LEVEL)),
            [b'z'] => Ok((Some(true), mmio::bgzf::DEFAULT_LEVEL)),
            [b'z', d @ b'0'..=b'9'] => Ok((Some(true), (d - b'0') as u32)),
            [b'b' | b'u', ..] => bail!("-O {t}: mmvt writes VCF (v, z); BCF output is not supported yet"),
            _ => bail!("-O {t}: give v (plain VCF) or z (BGZF), z0..z9 for a compression level"),
        }
    }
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
    let (bgzf, level) = a.output_type()?;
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
    let Cmd::Norm(a) = &cli.cmd;
    let threads = a.threads();
    let inputs = [a.input().to_path_buf(), a.fasta_ref.clone()];
    if let Some(log) = cli.log.file() {
        let clash = inputs.iter().chain(a.output.iter()).any(|f| same_file(log, f));
        if clash {
            eprintln!("mmvt: error: --log {} is an input or the output: give the run log a file of its own", log.display());
            std::process::exit(2);
        }
    }
    let prov = mmio::provenance!()
        .args(std::env::args_os().skip(1))
        .off(a.no_provenance)
        .full(a.provenance_full)
        .inputs(inputs.iter().filter(|p| p.as_os_str() != "-"));
    let run_log = mmio::log::init(
        mmio::log::config!()
            .command("norm")
            .level(cli.log.level())
            .log_file(cli.log.file())
            .threads(threads)
            .data_to_stdout(a.output().as_os_str() == "-")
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
    match norm(a, &prov) {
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
        let Cmd::Norm(a) = cli.cmd;
        assert_eq!(a.output_type().unwrap(), (Some(true), mmio::bgzf::DEFAULT_LEVEL));
        assert_eq!(a.site_win, 500);
        let cli = Cli::try_parse_from(["mmvt", "norm", "-f", "r.fa", "-O", "b"]).unwrap();
        let Cmd::Norm(a) = cli.cmd;
        assert!(a.output_type().is_err());
    }
}
