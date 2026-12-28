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
//! Each case runs at 1 and 3 threads with 4 KiB chunks, so the threaded
//! path runs on these small files. The writer is checked too: it
//! regenerates gen5 and gen2bad byte for byte, and its own normalisation
//! matches bcftools'.

#[path = "common/synth.rs"]
mod synth;

use mmvt::{AlleleCase, CheckRef, NormOpts, normalise_file};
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
