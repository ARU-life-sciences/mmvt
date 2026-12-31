//! The mmvt command: exit codes, messages, input and output forms.
#![cfg(feature = "cli")]

use std::io::{Read, Write};
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

fn mmvt() -> Command {
    let mut c = Command::new(env!("CARGO_BIN_EXE_mmvt"));
    c.env_remove("MM_NO_PROVENANCE").env_remove("MM_LOG").env("MM_PROGRESS", "never");
    c
}

fn edge(f: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/edge").join(f)
}

fn tmp(name: &str) -> PathBuf {
    Path::new(env!("CARGO_TARGET_TMPDIR")).join(name)
}

fn text(b: &[u8]) -> String {
    String::from_utf8_lossy(b).into_owned()
}

#[test]
fn help_and_version() {
    let o = mmvt().arg("--help").output().unwrap();
    assert!(o.status.success());
    assert!(text(&o.stdout).contains("bcftools 1.25"));
    let o = mmvt().arg("--version").output().unwrap();
    assert!(text(&o.stdout).starts_with("mmvt "));
    let o = mmvt().args(["norm", "--help"]).output().unwrap();
    assert!(o.status.success());
    assert!(text(&o.stdout).contains("--fasta-ref"));
}

#[test]
fn a_wrong_command_line_exits_2() {
    let o = mmvt().args(["norm", "in.vcf"]).output().unwrap();
    assert_eq!(o.status.code(), Some(2), "no -f");
    let o = mmvt().args(["norm", "-f", "r.fa", "--no-such-option", "in.vcf"]).output().unwrap();
    assert_eq!(o.status.code(), Some(2), "an unknown option");
}

#[test]
fn errors_exit_1_with_a_message() {
    let r = edge("ref.fa");
    let cases: [(&[&str], &str); 4] = [
        (&["norm", "-f", "/nonexistent/ref.fa", "x.vcf"], "reference"),
        (&["norm", "-f", r.to_str().unwrap(), "/nonexistent/in.vcf"], "cannot open"),
        (&["norm", "-f", r.to_str().unwrap(), "-O", "u5", "x.vcf"], "compression level"),
        (&["norm", "-f", r.to_str().unwrap(), "--right-align", "x.vcf"], "not supported"),
    ];
    for (args, says) in cases {
        let o = mmvt().args(args).output().unwrap();
        assert_eq!(o.status.code(), Some(1), "{args:?}");
        let e = text(&o.stderr);
        assert!(e.contains("mmvt: error:") && e.contains(says), "{args:?}: {e}");
    }
    // a bad REF under the default -c e names the record and the way out
    let o = mmvt().args(["norm", "-q", "-f"]).arg(edge("ref.fa")).arg(edge("bad.vcf")).output().unwrap();
    assert_eq!(o.status.code(), Some(1));
    let e = text(&o.stderr);
    assert!(e.contains("chr1:23") && e.contains("-c w"), "{e}");
}

#[test]
fn stdin_bgzf_output_and_the_provenance_line() {
    let want = std::fs::read(edge("expected.e.vcf")).unwrap();
    // stdin to a pipe: no provenance line
    let mut c = mmvt()
        .args(["norm", "-q", "-f"])
        .arg(edge("ref.fa"))
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .unwrap();
    c.stdin.take().unwrap().write_all(&std::fs::read(edge("in.vcf")).unwrap()).unwrap();
    let o = c.wait_with_output().unwrap();
    assert!(o.status.success());
    assert_eq!(o.stdout, want);
    // BGZF to a file: the provenance line, last among the ## lines
    let out = tmp("cli-out.vcf.gz");
    let o = mmvt().args(["norm", "-q", "-j", "2", "-f"]).arg(edge("ref.fa")).arg(edge("in.vcf")).arg("-o").arg(&out).output().unwrap();
    assert!(o.status.success(), "{}", text(&o.stderr));
    let raw = std::fs::read(&out).unwrap();
    assert_eq!(&raw[..4], b"\x1f\x8b\x08\x04", "BGZF");
    assert!(raw.ends_with(&[0x1f, 0x8b, 8, 4, 0, 0, 0, 0, 0, 0xff, 6, 0, b'B', b'C', 2, 0, 0x1b, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0]), "EOF block");
    let (mut plain, _) = mmft::io::input::open(&out, 1).unwrap();
    let mut got = Vec::new();
    plain.read_to_end(&mut got).unwrap();
    let got = text(&got);
    let prov = got.lines().position(|l| l.starts_with("##mm={")).expect("a provenance line");
    assert!(got.lines().nth(prov + 1).unwrap().starts_with("#CHROM"));
    let without: String = got.lines().filter(|l| !l.starts_with("##mm=")).map(|l| format!("{l}\n")).collect();
    assert_eq!(without.as_bytes(), want.as_slice());
    std::fs::remove_file(&out).unwrap();
}

#[test]
fn a_closed_pipe_ends_quietly() {
    // a big input, so the output outruns the reader
    let input = tmp("cli-big.vcf");
    let mut f = std::fs::File::create(&input).unwrap();
    let src = std::fs::read(edge("in.vcf")).unwrap();
    let (head, body) = src.split_at(src.windows(7).position(|w| w == b"#CHROM\t").unwrap());
    f.write_all(head).unwrap();
    let body_start = body.iter().position(|&b| b == b'\n').unwrap() + 1;
    f.write_all(&body[..body_start]).unwrap();
    for _ in 0..20_000 {
        f.write_all(b"chr1\t70\t.\tA\tG\t30\tPASS\t.\tGT\t0/1\n").unwrap();
    }
    drop(f);
    let mut c = mmvt()
        .args(["norm", "-q", "-f"])
        .arg(edge("ref.fa"))
        .arg(&input)
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    let mut first = [0u8; 100];
    c.stdout.as_mut().unwrap().read_exact(&mut first).unwrap();
    drop(c.stdout.take());
    let o = c.wait_with_output().unwrap();
    assert_eq!(o.status.code(), Some(0), "{}", text(&o.stderr));
    std::fs::remove_file(&input).unwrap();
}

fn bcf_data(f: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/bcf").join(f)
}

/// BCF through pipes: `norm -O u` to stdout, then `view` from stdin back to
/// VCF, which is bcftools' `norm -c w` output; `.bcf` names write BCF; a
/// tag missing from the header gets the line htslib assumes in BCF output.
#[test]
fn bcf_through_pipes_and_names() {
    let r = bcf_data("ref.fa");
    let o = mmvt().args(["norm", "-q", "--no-provenance", "-c", "w", "-O", "u", "-f"]).arg(&r).arg(bcf_data("in.bcf")).output().unwrap();
    assert!(o.status.success(), "{}", text(&o.stderr));
    assert!(o.stdout.starts_with(&[0x1f, 0x8b]), "-O u is BGZF (level 0)");
    let mut c = mmvt().args(["view", "--quiet", "--no-provenance", "-"]).stdin(Stdio::piped()).stdout(Stdio::piped()).spawn().unwrap();
    c.stdin.take().unwrap().write_all(&o.stdout).unwrap();
    let v = c.wait_with_output().unwrap();
    assert!(v.status.success());
    assert!(v.stdout == std::fs::read(bcf_data("expected.w.vcf")).unwrap(), "norm -O u | view -");
    // a .bcf name writes BCF, which reads back to the same VCF
    let out = tmp("cli-out.bcf");
    let o = mmvt().args(["view", "--quiet", "--no-provenance", "-o"]).arg(&out).arg(bcf_data("v44.vcf")).output().unwrap();
    assert!(o.status.success(), "{}", text(&o.stderr));
    let o = mmvt().args(["view", "--quiet", "--no-provenance"]).arg(&out).output().unwrap();
    assert!(o.stdout == std::fs::read(bcf_data("expected.v44.view.vcf")).unwrap());
    std::fs::remove_file(&out).unwrap();
    // FORMAT XX is not in the header: BCF to stdout (held back) and to a
    // file both get htslib's line for it, and are the same bytes
    let bad = tmp("cli-undeclared.vcf");
    let mut v = std::fs::read(bcf_data("v44.vcf")).unwrap();
    v.extend_from_slice(b"chr2\t5\t.\tA\tG\t.\t.\t.\tXX\t1\t1\t1\t1\t1\n");
    std::fs::write(&bad, &v).unwrap();
    let o = mmvt().args(["view", "--quiet", "--no-provenance", "-O", "u"]).arg(&bad).output().unwrap();
    assert!(o.status.success(), "{}", text(&o.stderr));
    let e = text(&o.stderr);
    assert!(e.contains("warning: FORMAT XX is not in the header (first used at chr2:5)"), "{e}");
    assert!(e.contains(r#"##FORMAT=<ID=XX,Number=1,Type=String,Description="Dummy">"#), "{e}");
    let out = tmp("cli-undeclared.bcf");
    let f = mmvt().args(["view", "--quiet", "--no-provenance", "-O", "u", "-o"]).arg(&out).arg(&bad).output().unwrap();
    assert!(f.status.success(), "{}", text(&f.stderr));
    assert!(std::fs::read(&out).unwrap() == o.stdout, "file and stdout BCF differ");
    let back = mmvt().args(["view", "--quiet", "--no-provenance"]).arg(&out).output().unwrap();
    assert!(back.status.success(), "{}", text(&back.stderr));
    let t = text(&back.stdout);
    let (head, recs) = t.split_at(t.find("#CHROM").unwrap());
    assert!(head.ends_with("##FORMAT=<ID=XX,Number=1,Type=String,Description=\"Dummy\">\n"), "{head}");
    assert!(recs.ends_with("chr2\t5\t.\tA\tG\t.\t.\t.\tXX\t1\t1\t1\t1\t1\n"), "{recs}");
    // VCF output keeps the header as it was, as bcftools view does
    let o = mmvt().args(["view", "--quiet", "--no-provenance"]).arg(&bad).output().unwrap();
    assert!(o.status.success(), "{}", text(&o.stderr));
    assert!(!text(&o.stdout).contains("##FORMAT=<ID=XX"));
    assert!(text(&o.stderr).contains("the VCF's header is left as it was"), "{}", text(&o.stderr));
    std::fs::remove_file(&bad).unwrap();
    std::fs::remove_file(&out).unwrap();
}

/// A name the header lacks, first used after the first 32 chunks of input:
/// BCF to stdout can no longer get its line and fails, naming it and the
/// way out; to a file the header is written again at the end, for view and
/// norm, at any thread count.
#[test]
fn undeclared_names_late_in_the_input() {
    let src = std::fs::read(bcf_data("v44.vcf")).unwrap();
    let body = src.split(|&b| b == b'\n').skip_while(|l| l.starts_with(b"#")).filter(|l| !l.is_empty()).collect::<Vec<_>>();
    let mut v: Vec<u8> = src.split_inclusive(|&b| b == b'\n').take_while(|l| l.starts_with(b"#")).flatten().copied().collect();
    let mut n = 0;
    // the first chunk takes what the header read read past the header (up
    // to 128 KiB), then 4 KiB chunks
    while v.len() < 100 * 4096 {
        for l in &body {
            v.extend_from_slice(l);
            v.push(b'\n');
            n += 1;
        }
    }
    v.extend_from_slice(b"chr2\t5\t.\tA\tG\t.\tlate\tXI=3;LATE=1\tGT\t1\t1\t1\t1\t1\n");
    let input = tmp("cli-late.vcf");
    std::fs::write(&input, &v).unwrap();
    let o = mmvt().args(["view", "--quiet", "-O", "u", "--chunk-bytes", "4096", "-j", "3"]).arg(&input).output().unwrap();
    assert_eq!(o.status.code(), Some(1));
    let e = text(&o.stderr);
    assert!(e.contains("FILTER late") && e.contains("chr2:5") && e.contains("write to a file (-o)"), "{e}");
    for (cmd, j) in [("view", "1"), ("view", "3"), ("norm", "2")] {
        let out = tmp(&format!("cli-late-{cmd}-{j}.bcf"));
        let mut c = mmvt();
        c.args([cmd, "--quiet", "--no-provenance", "-O", "b", "--chunk-bytes", "4096", "-j", j, "-o"]).arg(&out);
        if cmd == "norm" {
            c.args(["-c", "w", "-f"]).arg(bcf_data("ref.fa"));
        }
        let o = c.arg(&input).output().unwrap();
        assert!(o.status.success(), "{cmd} -j {j}: {}", text(&o.stderr));
        let back = mmvt().args(["view", "--quiet", "--no-provenance"]).arg(&out).output().unwrap();
        assert!(back.status.success(), "{cmd} -j {j}: {}", text(&back.stderr));
        let t = text(&back.stdout);
        for line in [
            "##FILTER=<ID=late,Description=\"Dummy\">\n",
            // XI is a FORMAT tag: as INFO it is missing too
            "##INFO=<ID=XI,Number=1,Type=String,Description=\"Dummy\">\n",
            "##INFO=<ID=LATE,Number=1,Type=String,Description=\"Dummy\">\n",
        ] {
            assert!(t.contains(line), "{cmd} -j {j}: no {line}");
        }
        assert!(t.contains("\nchr2\t5\t.\tA\tG\t.\tlate\tXI=3;LATE=1\tGT\t1\t1\t1\t1\t1\n"), "{cmd} -j {j}");
        assert_eq!(t.lines().filter(|l| !l.starts_with('#')).count(), n + 1, "{cmd} -j {j}");
        std::fs::remove_file(&out).unwrap();
    }
    std::fs::remove_file(&input).unwrap();
}
