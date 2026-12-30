//! `mmvt sort`: the order bcftools sort 1.25 gives (checked with it),
//! blocks written to temporary files and merged, and the temporary
//! directory gone afterwards, also after an error.
#![cfg(feature = "cli")]

use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

fn mmvt() -> Command {
    let mut c = Command::new(env!("CARGO_BIN_EXE_mmvt"));
    c.env_remove("MM_NO_PROVENANCE").env_remove("MM_LOG").env("MM_PROGRESS", "never");
    c
}

fn dir(name: &str) -> PathBuf {
    let d = Path::new(env!("CARGO_TARGET_TMPDIR")).join(name);
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

fn text(b: &[u8]) -> String {
    String::from_utf8_lossy(b).into_owned()
}

fn is_empty(d: &Path) -> bool {
    std::fs::read_dir(d).unwrap().next().is_none()
}

const HEAD: &str = "##fileformat=VCFv4.3\n##FILTER=<ID=PASS,Description=\"All filters passed\">\n##contig=<ID=chr1,length=100000>\n##contig=<ID=chr2,length=100000>\n\
                    ##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n\
                    ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
                    #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n";

/// Records at distinct positions, shuffled (seeded), so every -m gives
/// one order; chr2 comes first in the input but second in the header.
fn shuffled(n: usize) -> (String, String) {
    let mut recs: Vec<String> = (0..n)
        .map(|i| {
            let chrom = if i % 3 == 0 { "chr2" } else { "chr1" };
            format!("{chrom}\t{}\trs{i}\tA\tG,T\t{}\tPASS\tDP={}\tGT\t0|1\t1/2", 1 + i * 7, i % 50, i % 99)
        })
        .collect();
    let mut sorted = recs.clone();
    sorted.sort_by_key(|r| {
        let f: Vec<&str> = r.split('\t').collect();
        (f[0] == "chr2", f[1].parse::<u64>().unwrap())
    });
    let mut x = 0x9e37_79b9_7f4a_7c15u64;
    for i in (1..recs.len()).rev() {
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        recs.swap(i, (x % (i as u64 + 1)) as usize);
    }
    let join = |v: Vec<String>| format!("{HEAD}{}\n", v.join("\n"));
    (join(recs), join(sorted))
}

#[test]
fn ties_are_ordered_as_bcftools_orders_them() {
    let d = dir("sort_ties");
    let f = d.join("ties.vcf");
    let head = "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
    let recs = ["a\tG", "B\tG", "A\tG", "A\t[chr1:5[G", "A\tT"];
    let body: String = recs.iter().map(|r| format!("chr1\t5\t.\t{r}\t.\t.\t.\n")).collect();
    std::fs::write(&f, format!("{head}{body}")).unwrap();
    // bcftools sort 1.25: in one block REF and ALT compare as text, ties
    // in input order; one record a block (-m 0), allele by allele
    // ignoring case, ties to the earlier block
    for (m, want) in [
        ("768M", ["A\tG", "A\tT", "A\t[chr1:5[G", "B\tG", "a\tG"]),
        ("0", ["A\t[chr1:5[G", "a\tG", "A\tG", "A\tT", "B\tG"]),
    ] {
        for j in ["1", "3"] {
            let o = mmvt().args(["sort", "--quiet", "--no-provenance", "-m", m, "-j", j]).arg(&f).arg("-T").arg(&d).output().unwrap();
            assert!(o.status.success(), "{}", text(&o.stderr));
            let out = text(&o.stdout);
            let got: Vec<String> = out.lines().filter(|l| !l.starts_with('#')).map(|l| l.split('\t').skip(3).take(2).collect::<Vec<_>>().join("\t")).collect();
            assert_eq!(got, want, "-m {m} -j {j}");
            let want_head = head.replace("\n##contig", "\n##FILTER=<ID=PASS,Description=\"All filters passed\">\n##contig");
            assert!(out.starts_with(&want_head), "the header as bcftools writes it: {out}");
        }
    }
    std::fs::remove_file(&f).unwrap();
    assert!(is_empty(&d), "no temporary files left");
}

#[test]
fn blocks_spill_to_temporary_files_and_merge() {
    let d = dir("sort_spill");
    let (input, want) = shuffled(3000);
    let f = d.join("in.vcf");
    std::fs::write(&f, &input).unwrap();
    let t = dir("sort_spill_tmp");
    // 20k bytes a block: some 70 blocks, so partial merges (32 files)
    for (m, j) in [("768M", "1"), ("20k", "1"), ("20k", "4"), ("1k", "2")] {
        let o = mmvt().args(["sort", "--no-provenance", "-m", m, "-j", j, "--chunk-bytes", "4096", "-T"]).arg(&t).arg(&f).output().unwrap();
        assert!(o.status.success(), "{}", text(&o.stderr));
        assert_eq!(text(&o.stdout), want, "-m {m} -j {j}");
        let e = text(&o.stderr);
        if m == "768M" {
            assert!(!e.contains("temporary files ("), "in memory: {e}");
        } else {
            assert!(e.contains("partial merges"), "{e}");
        }
        assert!(is_empty(&t), "-m {m}: temporary directory removed");
    }
    // BCF out, read back; BCF in; stdin; -T as a prefix
    let bcf = d.join("out.bcf");
    let o = mmvt().args(["sort", "--quiet", "--no-provenance", "-m", "20k", "-T"]).arg(&t).arg(&f).arg("-o").arg(&bcf).output().unwrap();
    assert!(o.status.success(), "{}", text(&o.stderr));
    let o = mmvt().args(["view", "--quiet", "--no-provenance"]).arg(&bcf).output().unwrap();
    assert_eq!(text(&o.stdout), want, "BCF out");
    let o = mmvt().args(["sort", "--quiet", "--no-provenance", "-m", "20k", "-T"]).arg(t.join("p.")).arg(&bcf).output().unwrap();
    assert_eq!(text(&o.stdout), want, "BCF in");
    let mut c = mmvt()
        .args(["sort", "--quiet", "--no-provenance", "-m", "5k", "-T"])
        .arg(&t)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .unwrap();
    let mut w = c.stdin.take().unwrap();
    let feed = std::thread::spawn(move || w.write_all(input.as_bytes()));
    let o = c.wait_with_output().unwrap();
    feed.join().unwrap().unwrap();
    assert_eq!(text(&o.stdout), want, "stdin");
    assert!(is_empty(&t));
    // to a file: the provenance line, last among the ## lines
    let vcf = d.join("out.vcf");
    let o = mmvt().args(["sort", "--quiet", "-T"]).arg(&t).arg(&f).arg("-o").arg(&vcf).output().unwrap();
    assert!(o.status.success(), "{}", text(&o.stderr));
    let out = std::fs::read_to_string(&vcf).unwrap();
    let meta: Vec<&str> = out.lines().take_while(|l| l.starts_with("##")).collect();
    assert!(meta.last().unwrap().starts_with("##mm="), "{meta:?}");
}

#[test]
fn records_bcftools_sort_refuses_leave_no_temporary_files() {
    let d = dir("sort_refuse");
    let t = dir("sort_refuse_tmp");
    let (input, _) = shuffled(2000);
    for (name, extra, says) in [
        ("undeclared", "chr1\t3\t.\tA\tG\t.\t.\tNOPE=1\tGT\t0/1\t0/0\n", "INFO NOPE"),
        ("contig", "chrZ\t3\t.\tA\tG\t.\t.\t.\tGT\t0/1\t0/0\n", "chrZ"),
    ] {
        let f = d.join(format!("{name}.vcf"));
        std::fs::write(&f, format!("{input}{extra}")).unwrap();
        let out = d.join(format!("{name}.out.vcf"));
        for j in ["1", "3"] {
            let o = mmvt().args(["sort", "-m", "20k", "-j", j, "--chunk-bytes", "4096", "-T"]).arg(&t).arg(&f).arg("-o").arg(&out).output().unwrap();
            assert_eq!(o.status.code(), Some(1), "{name} -j {j}");
            let e = text(&o.stderr);
            assert!(e.contains(says) && e.contains(":3"), "{name}: {e}");
            assert!(is_empty(&t), "{name} -j {j}: temporary files left");
            assert!(!out.exists(), "{name}: the output is opened only once the input is read");
        }
    }
}

#[test]
fn max_mem_is_read_as_bcftools_reads_it() {
    let d = dir("sort_mem");
    let f = d.join("h.vcf");
    std::fs::write(&f, HEAD).unwrap();
    for m in ["abc", "-5M", "k", "nan"] {
        let o = mmvt().args(["sort", "-m", m]).arg(&f).output().unwrap();
        assert_eq!(o.status.code(), Some(2), "-m {m}");
    }
    // header only, and a suffix bcftools ignores (10kb is 10 bytes)
    for m in ["768M", "10kb", "2G", "0"] {
        let o = mmvt().args(["sort", "--quiet", "--no-provenance", "-m", m]).arg(&f).output().unwrap();
        assert!(o.status.success(), "-m {m}: {}", text(&o.stderr));
        assert_eq!(text(&o.stdout), HEAD);
    }
}
