//! mmvt against bcftools 1.25, byte for byte, without bcftools: the
//! expected files in tests/data were written by
//! `bcftools norm -f ref.fa --no-version [-c C] [-w N] in.vcf` (1.25).
//!
//! - tests/data/edge: one record per edge case, named in the ID column
//!   (left-shifting to the contig start and through a 300 bp repeat,
//!   IUPAC codes in the reference, soft-masked padding, END following a
//!   moved record, <DEL>/<DUP> realigned, an unsized <DEL> moved to
//!   position 1 as bcftools moves it, breakends (single ones too), `*` and
//!   a symbolic ALT among several left alone, REF-only records, gVCF,
//!   lowercase alleles under -c c and -c C, bad REF and ALT under -c w and
//!   -c x);
//! - tests/data/gen5, gen2bad: seeds 5 and 2 of tests/common/synth.rs (the
//!   farm-scale harness, dev/golden, runs thousands of seeds).
//!
//! - tests/data/bcf: BCF (dev/golden/bcf_fixtures.sh made it): seed 7 of
//!   the generator's rich mode (many INFO/FORMAT types and numbers, edge
//!   values, 5 samples, bad REFs) and v44.vcf, the same as VCFv4.4 with a
//!   sparse IDX= dictionary and handmade GT phasing, END, <DEL> and <*>
//!   records. in.bcf and v44.bcf are `bcftools view -Ob`; expected.*w.vcf
//!   and .bcf are `bcftools norm -c w [-Ob]` of them, expected.w.vcfin.bcf
//!   of in.vcf; expected.*view.vcf are `bcftools view`. BCF is compared
//!   after decompression (the compressed bytes depend on the libdeflate
//!   version; dev/golden/bcf.sh compares them too).
//!
//! Each case runs at 1 and 3 threads with 4 KiB chunks, so the threaded
//! path runs on these small files. The writer is checked too: it
//! regenerates gen5 and gen2bad byte for byte, and its own normalisation
//! matches bcftools'.

#[path = "common/synth.rs"]
mod synth;

use mmvt::{AlleleCase, CheckRef, NormOpts, convert_file, normalise_file};
use std::path::{Path, PathBuf};
use std::sync::Arc;

fn data(p: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data").join(p)
}

fn tmp(name: &str) -> PathBuf {
    Path::new(env!("CARGO_TARGET_TMPDIR")).join(name)
}

const W: CheckRef = CheckRef::Lenient { warn: true, exclude: false };
const X: CheckRef = CheckRef::Lenient { warn: false, exclude: true };
const E: CheckRef = CheckRef::Exit;
const KEEP: AlleleCase = AlleleCase::Keep;

/// Normalises DIR/INPUT against DIR/ref.fa.
fn norm(dir: &str, input: &str, mode: (CheckRef, AlleleCase), site_window: i64, threads: usize) -> anyhow::Result<Vec<u8>> {
    let (check_ref, allele_case) = mode;
    let d = data(dir);
    let reference = Arc::new(mmft::Indexed::open_or_build(d.join("ref.fa"), 1)?.expect("plain FASTA"));
    let name = format!("golden-{dir}-{input}-{check_ref:?}-{allele_case:?}-{site_window}-{threads}.vcf");
    let out = tmp(&name.replace([' ', '{', '}', ':', ','], ""));
    let opts = NormOpts { check_ref, allele_case, site_window, threads, chunk: 4096, ..NormOpts::default() };
    let r = normalise_file(&d.join(input), reference, &out, &opts);
    let got = std::fs::read(&out);
    let _ = std::fs::remove_file(&out);
    r?;
    Ok(got?)
}

/// The first line that differs, with its record's ID (the edge case's name).
fn first_difference(got: &[u8], want: &[u8]) -> String {
    let (g, w) = (String::from_utf8_lossy(got), String::from_utf8_lossy(want));
    for (i, (a, b)) in g.lines().zip(w.lines()).enumerate() {
        if a != b {
            let id = b.split('\t').nth(2).unwrap_or("");
            return format!("line {} ({id}):\n  mmvt:     {a}\n  bcftools: {b}", i + 1);
        }
    }
    format!("mmvt wrote {} lines, bcftools {}", g.lines().count(), w.lines().count())
}

fn same_as_bcftools(dir: &str, input: &str, expected: &str, mode: (CheckRef, AlleleCase), site_window: i64) {
    let want = std::fs::read(data(dir).join(expected)).unwrap();
    for threads in [1, 3] {
        let got = norm(dir, input, mode, site_window, threads).unwrap();
        assert!(got == want, "{dir}/{expected} at {threads} threads differs at {}", first_difference(&got, &want));
    }
}

#[test]
fn edge_cases() {
    same_as_bcftools("edge", "in.vcf", "expected.e.vcf", (E, KEEP), 1000);
}

#[test]
fn edge_cases_with_a_10_bp_site_window() {
    // records that move further than the window: written out of order, as by bcftools
    same_as_bcftools("edge", "in.vcf", "expected.e.w10.vcf", (E, KEEP), 10);
}

#[test]
fn allele_case_from_the_reference() {
    // -c c: REF base by base as the reference, ALTs as its first base
    same_as_bcftools("edge", "in.vcf", "expected.e.case-ref.vcf", (E, AlleleCase::Fasta), 1000);
    same_as_bcftools("edge", "bad.vcf", "expected.bad.x.case-ref.vcf", (X, AlleleCase::Fasta), 1000);
    same_as_bcftools("gen5", "in.vcf", "expected.e.case-ref.vcf", (E, AlleleCase::Fasta), 1000);
}

#[test]
fn allele_case_upper() {
    // -c C: every base uppercase, but not a breakend's mate name
    same_as_bcftools("edge", "in.vcf", "expected.e.case-upper.vcf", (E, AlleleCase::Upper), 1000);
    same_as_bcftools("edge", "bad.vcf", "expected.bad.w.case-upper.vcf", (W, AlleleCase::Upper), 1000);
}

#[test]
fn allele_case_from_a_ref_past_the_end_is_an_error() {
    // as bcftools: "Could not fetch REF sequence"
    let e = norm("edge", "bad.vcf", (W, AlleleCase::Fasta), 1000, 2).unwrap_err();
    assert!(format!("{e:#}").contains("REF runs past the end"), "{e:#}");
}

#[test]
fn bad_ref_and_alt_warned_and_kept() {
    same_as_bcftools("edge", "bad.vcf", "expected.bad.w.vcf", (W, KEEP), 1000);
}

#[test]
fn bad_ref_and_alt_left_out_but_alt_equal_to_ref_kept() {
    same_as_bcftools("edge", "bad.vcf", "expected.bad.x.vcf", (X, KEEP), 1000);
}

#[test]
fn bad_ref_is_an_error_by_default() {
    for (dir, input) in [("edge", "bad.vcf"), ("gen2bad", "in.vcf")] {
        let e = norm(dir, input, (E, KEEP), 1000, 2).unwrap_err();
        assert!(format!("{e:#}").contains("give -c w"), "{e:#}");
    }
}

#[test]
fn generated_seed_5() {
    same_as_bcftools("gen5", "in.vcf", "expected.e.vcf", (E, KEEP), 1000);
    same_as_bcftools("gen5", "in.vcf", "expected.e.w10.vcf", (E, KEEP), 10);
}

#[test]
fn generated_seed_2_bad() {
    same_as_bcftools("gen2bad", "in.vcf", "expected.bad.w.vcf", (W, KEEP), 1000);
    same_as_bcftools("gen2bad", "in.vcf", "expected.bad.x.vcf", (X, KEEP), 1000);
}

/// The writer writes what it wrote when the fixtures were made (and
/// `bcftools view --no-version` then gave back the same bytes), and its
/// own normalisation is bcftools'.
#[test]
fn the_writer_regenerates_the_fixtures() {
    for (dir, seed, bad, expected) in [("gen5", 5, false, "expected.e.vcf"), ("gen2bad", 2, true, "expected.bad.w.vcf")] {
        let out = tmp(&format!("writer-{dir}"));
        let _ = std::fs::remove_dir_all(&out);
        synth::generate(seed, &out, 150, bad).unwrap();
        for (got, want) in [("ref.fa", "ref.fa"), ("raw.vcf", "in.vcf"), ("norm.vcf", expected)] {
            let (g, w) = (std::fs::read(out.join(got)).unwrap(), std::fs::read(data(dir).join(want)).unwrap());
            assert!(g == w, "{dir}: the writer's {got} is not {want}: {}", first_difference(&g, &w));
        }
        std::fs::remove_dir_all(&out).unwrap();
    }
}

/// A BCF's bytes after decompression (any BCF: BGZF or not).
fn unbgzf(p: &Path) -> Vec<u8> {
    use std::io::Read;
    let (mut r, _) = mmft::io::input::open(p, 1).unwrap();
    let mut v = Vec::new();
    r.read_to_end(&mut v).unwrap();
    v
}

/// The first byte at which two BCFs (decompressed) differ.
fn first_byte(got: &[u8], want: &[u8]) -> String {
    let i = got.iter().zip(want).position(|(a, b)| a != b).unwrap_or(got.len().min(want.len()));
    format!("byte {i} of {} (bcftools {})", got.len(), want.len())
}

/// Runs mmvt on tests/data/bcf/INPUT into OUT (normalising with -c w when
/// `norm`, converting otherwise) and returns what it wrote, decompressed.
fn bcf_run(input: &str, out: &str, norm: bool, bcf: Option<bool>, bgzf: Option<bool>, threads: usize) -> Vec<u8> {
    let d = data("bcf");
    let o = tmp(&format!("bcf-{threads}-{norm}-{input}-{out}"));
    let opts = NormOpts { check_ref: W, threads, chunk: 4096, bcf, bgzf, ..NormOpts::default() };
    if norm {
        let reference = Arc::new(mmft::Indexed::open_or_build(d.join("ref.fa"), 1).unwrap().expect("plain FASTA"));
        normalise_file(&d.join(input), reference, &o, &opts).unwrap();
    } else {
        convert_file(&d.join(input), &o, &opts).unwrap();
    }
    let got = unbgzf(&o);
    std::fs::remove_file(&o).unwrap();
    got
}

fn same_bcf(got: &[u8], expected: &str, what: &str) {
    let want = unbgzf(&data("bcf").join(expected));
    assert!(got == want, "{what}: not {expected}: {}", first_byte(got, &want));
}

fn same_vcf(got: &[u8], expected: &str, what: &str) {
    let want = std::fs::read(data("bcf").join(expected)).unwrap();
    assert!(got == want, "{what}: not {expected}: {}", first_difference(got, &want));
}

#[test]
fn bcf_in_vcf_out() {
    for threads in [1, 3] {
        for (input, expected) in [("in.bcf", "expected.w.vcf"), ("v44.bcf", "expected.v44.w.vcf")] {
            let got = bcf_run(input, "out.vcf", true, None, None, threads);
            same_vcf(&got, expected, &format!("{input} at {threads} threads"));
        }
    }
}

#[test]
fn bcf_in_bcf_out() {
    for threads in [1, 3] {
        for (input, expected) in [("in.bcf", "expected.w.bcf"), ("v44.bcf", "expected.v44.w.bcf")] {
            // -O u (BGZF level 0), and -O b
            let got = bcf_run(input, "out.u.bcf", true, Some(true), Some(false), threads);
            same_bcf(&got, expected, &format!("{input} -O u at {threads} threads"));
            let got = bcf_run(input, "out.bcf", true, None, None, threads);
            same_bcf(&got, expected, &format!("{input} -O b at {threads} threads"));
        }
    }
}

#[test]
fn vcf_in_bcf_out() {
    for threads in [1, 3] {
        for (input, expected) in [("in.vcf", "expected.w.vcfin.bcf"), ("v44.vcf", "expected.v44.w.bcf")] {
            let got = bcf_run(input, "out.bcf", true, None, None, threads);
            same_bcf(&got, expected, &format!("{input} at {threads} threads"));
        }
    }
}

/// `mmvt view` (convert_file) = `bcftools view`, every way round. VCF to
/// VCF and BCF to BCF only for VCFv4.4: before it, htslib marks the first
/// allele's phasing as it reads BCF, so those outputs are not the fixtures
/// (and it writes a GT a sample left out as `-65` from VCF, `.` from BCF);
/// dev/golden/bcf.sh checks them against bcftools.
#[test]
fn view_converts_as_bcftools_view() {
    for threads in [1, 3] {
        for (vcf, bcf, view) in [("in.vcf", "in.bcf", "expected.view.vcf"), ("v44.vcf", "v44.bcf", "expected.v44.view.vcf")] {
            let w = format!("{vcf} at {threads} threads");
            same_vcf(&bcf_run(bcf, "out.vcf", false, None, None, threads), view, &w);
            same_bcf(&bcf_run(vcf, "out.bcf", false, None, None, threads), bcf, &w);
            if vcf == "v44.vcf" {
                same_vcf(&bcf_run(vcf, "out.vcf", false, None, None, threads), view, &w);
                same_bcf(&bcf_run(bcf, "out.u.bcf", false, Some(true), Some(false), threads), bcf, &w);
            }
        }
    }
}

/// The writer writes BCF as bcftools does, from records and with its own
/// normalisation, and its VCF and reference are the fixture's.
#[test]
fn the_writer_writes_bcf() {
    let out = tmp("writer-bcf");
    let _ = std::fs::remove_dir_all(&out);
    synth::generate_with(7, &out, 60, true, synth::Opts { rich: true, bcf: true }).unwrap();
    for (got, want) in [("ref.fa", "ref.fa"), ("raw.vcf", "in.vcf")] {
        let (g, w) = (std::fs::read(out.join(got)).unwrap(), std::fs::read(data("bcf").join(want)).unwrap());
        assert!(g == w, "the writer's {got} is not {want}: {}", first_difference(&g, &w));
    }
    same_bcf(&unbgzf(&out.join("raw.bcf")), "in.bcf", "the writer's raw.bcf");
    same_bcf(&unbgzf(&out.join("norm.bcf")), "expected.w.vcfin.bcf", "the writer's norm.bcf");
    std::fs::remove_dir_all(&out).unwrap();
}

/// A BCF cut short, or not BCF 2.2, is an error that says so.
#[test]
fn broken_bcf_is_an_error() {
    let whole = unbgzf(&data("bcf").join("in.bcf"));
    let reference = Arc::new(mmft::Indexed::open_or_build(data("bcf").join("ref.fa"), 1).unwrap().expect("plain FASTA"));
    for (name, bytes, says) in [
        ("cut.bcf", whole[..whole.len() - 7].to_vec(), "cut short"),
        ("head.bcf", whole[..100].to_vec(), "header is cut short"),
        ("v21.bcf", [b"BCF\x02\x01".as_slice(), &whole[5..]].concat(), "only BCF 2.2"),
    ] {
        let f = tmp(name);
        std::fs::write(&f, &bytes).unwrap();
        let o = tmp(&format!("{name}.vcf"));
        let e = normalise_file(&f, reference.clone(), &o, &NormOpts { check_ref: W, ..NormOpts::default() }).unwrap_err();
        assert!(format!("{e:#}").contains(says), "{name}: {e:#}");
        let _ = std::fs::remove_file(&o);
        std::fs::remove_file(&f).unwrap();
    }
}
