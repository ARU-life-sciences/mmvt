//! `mmvt norm -m`, `-d` and friends from the command line: output, the
//! summary line, option parsing as bcftools 1.25 parses it, and errors.
#![cfg(feature = "cli")]

use std::path::{Path, PathBuf};
use std::process::Command;

fn mmvt() -> Command {
    let mut c = Command::new(env!("CARGO_BIN_EXE_mmvt"));
    c.env_remove("MM_NO_PROVENANCE").env_remove("MM_LOG").env("MM_PROGRESS", "never");
    c
}

fn data(f: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/normops").join(f)
}

fn s(p: &Path) -> &str {
    p.to_str().unwrap()
}

fn text(b: &[u8]) -> String {
    String::from_utf8_lossy(b).into_owned()
}

/// Runs mmvt norm with ARGS on tests/data/normops/in.vcf to stdout.
fn norm(args: &[&str]) -> std::process::Output {
    let input = data("in.vcf");
    mmvt().arg("norm").arg("--no-provenance").args(args).arg(s(&input)).output().unwrap()
}

#[test]
fn split_and_join_write_what_bcftools_writes() {
    let r = data("ref.fa");
    let cases: [(&[&str], &str); 5] = [
        (&["-m-"], "expected.split.vcf"),
        (&["-m", "-any", "-f", s(&r), "-c", "w"], "expected.split-any.f.vcf"),
        (&["-m+any", "-f", s(&r), "-cw", "-j", "3"], "expected.join-any.f.vcf"),
        (&["-D"], "expected.rmdup-exact.vcf"),
        (&["--rm-dup", "any"], "expected.rmdup-all.vcf"),
    ];
    for (args, expected) in cases {
        let o = norm(args);
        assert!(o.status.success(), "{args:?}: {}", text(&o.stderr));
        assert!(o.stdout == std::fs::read(data(expected)).unwrap(), "{args:?} is not {expected}");
    }
}

#[test]
fn the_summary_counts_what_bcftools_counts() {
    // bcftools 1.25 on in.vcf: Lines total/split/joined/realigned/mismatch_removed/dup_removed/skipped
    let r = data("ref.fa");
    let o = norm(&["-m-any", "-f", s(&r), "-c", "w", "-o", "/dev/null"]);
    let e = text(&o.stderr);
    assert!(e.contains("28 records, 7 realigned, 9 split"), "{e}"); // 28/9/0/7/0/0/0
    let o = norm(&["-m+", "-o", "/dev/null"]);
    let e = text(&o.stderr);
    assert!(e.contains("28 records, 0 realigned, 5 joined"), "{e}"); // 28/0/5/0/0/0/0
    let o = norm(&["-d", "all", "-o", "/dev/null"]);
    let e = text(&o.stderr);
    assert!(e.contains("14 duplicates removed"), "{e}"); // 28/0/0/0/0/14/0
}

#[test]
fn options_given_twice_are_read_as_bcftools_reads_them() {
    // the letters of -c add up (C then w: uppercase and warn); -m keeps
    // the last type given
    let r = data("ref.fa");
    let a = norm(&["-c", "C", "-c", "w", "-m-snps", "-m+", "-f", s(&r)]);
    let b = norm(&["-c", "wC", "-m+snps", "-f", s(&r)]);
    assert!(a.status.success() && b.status.success(), "{}", text(&a.stderr));
    assert_eq!(a.stdout, b.stdout);
}

#[test]
fn deprecated_d_warns() {
    let o = norm(&["-D", "-o", "/dev/null"]);
    assert!(o.status.success());
    assert!(text(&o.stderr).contains("-D is deprecated"), "{}", text(&o.stderr));
}

#[test]
fn bad_option_values_exit_1_with_a_message() {
    let cases: [(&[&str], &str); 7] = [
        (&["-m", "any"], "-m any"),
        (&["-m+all"], "-m +all"),
        (&["-d", "exactly"], "-d exactly"),
        (&["-m-", "--keep-sum", "DP"], "--keep-sum DP"),
        (&["-m+", "--no-update", "DP"], "--no-update DP"),
        (&["-m-", "--multi-overlaps", "x"], "--multi-overlaps x"),
        (&["-m-", "-c", "w"], "need the reference"),
    ];
    for (args, says) in cases {
        let o = norm(args);
        assert_eq!(o.status.code(), Some(1), "{args:?}");
        let e = text(&o.stderr);
        assert!(e.contains("mmvt: error:") && e.contains(says), "{args:?}: {e}");
    }
}

#[test]
fn nothing_to_do_without_a_reference_exits_2() {
    let o = norm(&["-c", "c"]);
    assert_eq!(o.status.code(), Some(2));
    assert!(text(&o.stderr).contains("-m, -d or -c C"));
}

fn atom(f: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/atomize").join(f)
}

#[test]
fn atomize_set_ref_regions_and_targets_write_what_bcftools_writes() {
    let r = atom("ref.fa");
    let cases: [(&[&str], &str, &str); 5] = [
        (&["-a"], "in.vcf.gz", "expected.a.vcf"),
        (&["--atomize", "--atom-overlaps", ".", "--old-rec-tag", "OR", "-j", "3"], "in.bcf", "expected.a.dot.tag.vcf"),
        (&["-f", s(&r), "-c", "s", "--old-rec-tag", "OR"], "in.vcf.gz", "expected.s.tag.vcf"),
        (&["-f", s(&r), "-c", "w", "-N2"], "in.vcf.gz", "expected.w.N2.vcf"),
        (&["-a", "-r", "chr1:20-60,chr2", "-t", "^chr1:50-52"], "in.vcf.gz", "expected.a.regions.vcf"),
    ];
    for (args, input, expected) in cases {
        let o = mmvt().arg("norm").arg("--no-provenance").args(args).arg(s(&atom(input))).output().unwrap();
        assert!(o.status.success(), "{args:?}: {}", text(&o.stderr));
        assert!(o.stdout == std::fs::read(atom(expected)).unwrap(), "{args:?} is not {expected}");
    }
}

#[test]
fn the_summary_counts_what_bcftools_counts_with_a_and_c_s() {
    // bcftools 1.25: Lines 22/0/0/5/0/0/0, REF/ALT total/modified/added 22/3/6
    let r = atom("ref.fa");
    let o = mmvt().args(["norm", "-f", s(&r), "-c", "s", "-o", "/dev/null"]).arg(s(&atom("in.vcf.gz"))).output().unwrap();
    let e = text(&o.stderr);
    assert!(e.contains("22 records, 5 realigned, 22 REF checked (3 swapped with an ALT, 6 set from the reference)"), "{e}");
    let o = mmvt().args(["norm", "-a", "-o", "/dev/null"]).arg(s(&atom("in.vcf.gz"))).output().unwrap();
    let e = text(&o.stderr);
    assert!(e.contains("22 records, 0 realigned, 19 decomposed into 38"), "{e}");
}

#[test]
fn bcftools_options_mmvt_lacks_or_reads_otherwise_are_errors() {
    let input = atom("in.vcf.gz");
    let r = atom("ref.fa");
    let cases: [(&[&str], &str); 9] = [
        (&["-a", "--atom-overlaps", "x"], "--atom-overlaps x"),
        (&["-m-", "-S", "alpha"], "--sort alpha"),
        (&["-f", s(&r), "-N-1"], "--no-realign -1"),
        (&["-a", "-c", "s"], "need the reference"),
        (&["-a", "-i", "XX>10"], "the tag \"XX\" is not defined"),
        (&["-a", "-i", "QUAL>"], "Error occurred while processing the filter"),
        (&["-a", "-g", "a.gff"], "not supported"),
        (&["-a", "--right-align"], "not supported"),
        (&["-a", "-r", "chr1", "-"], "index"),
    ];
    for (args, says) in cases {
        let mut c = mmvt();
        c.arg("norm").args(args);
        if args.last() != Some(&"-") {
            c.arg(s(&input));
        }
        let o = c.output().unwrap();
        assert_eq!(o.status.code(), Some(1), "{args:?}: {}", text(&o.stderr));
        let e = text(&o.stderr);
        assert!(e.contains("mmvt: error:") && e.contains(says), "{args:?}: {e}");
    }
    // -i with -e is a wrong command line (bcftools: "only one -i or -e expression can be given")
    let o = mmvt().args(["norm", "-a", "-i", "QUAL>10", "-e", "QUAL>20"]).arg(s(&input)).output().unwrap();
    assert_eq!(o.status.code(), Some(2), "{}", text(&o.stderr));
    // -a alone needs no reference; -N then a word takes the word as the file
    let o = mmvt().args(["norm", "-a", "-N", "-o", "/dev/null"]).arg(s(&input)).output().unwrap();
    assert!(o.status.success(), "{}", text(&o.stderr));
}
