//! Names a record uses that its header lacks (contig, FILTER, INFO,
//! FORMAT): every command reads them as htslib does and writes what bcftools
//! 1.25 writes (docs/undeclared.md). The expected records are bcftools 1.25's
//! output on the same input; dev/golden/undeclared_ops.sh checks the same at
//! scale.
#![cfg(feature = "cli")]

use mmvt::bcf::BcfReader;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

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

/// `mmvt CMD --no-provenance ARGS FILE`.
fn run(cmd: &str, args: &[&str], file: &Path) -> Output {
    mmvt().arg(cmd).arg("--no-provenance").args(args).arg(file).output().unwrap()
}

/// The records of VCF output.
fn records(o: &Output) -> String {
    text(&o.stdout).lines().filter(|l| !l.starts_with('#')).map(|l| format!("{l}\n")).collect()
}

/// A BCF file's header as htslib numbers it (IDX).
fn bcf_header(p: &Path) -> String {
    text(&BcfReader::open(p, 1, 1 << 16).unwrap().header().meta_text(true))
}

const HEAD: &str = "##fileformat=VCFv4.3\n##FILTER=<ID=PASS,Description=\"All filters passed\">\n\
##contig=<ID=chr1,length=1000>\n##INFO=<ID=DP,Number=1,Type=Integer,Description=\"D\">\n\
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"G\">\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2\n";

/// INFO XI, XJ and FORMAT XF missing from the header, in records to split.
const SPLIT: &str = "chr1\t5\t.\tA\tG,T\t.\tPASS\tDP=3;XI=4\tGT:XF\t0/1:7\t1/2:8\n\
chr1\t9\t.\tC\tT\t.\tPASS\tDP=3\tGT\t0/1\t0/0\n\
chr1\t12\t.\tA\tC,G\t.\tPASS\tXI=1;XJ=2\tGT:XF\t1/2:3\t0/0:.\n";

/// A record that uses names missing from the header in every column:
/// contig chr2, FILTER q10, INFO XI, FORMAT XF.
const ALL: &str = "chr1\t5\t.\tA\tG\t.\tPASS\tDP=3\tGT\t0/1\t0/0\n\
chr1\t7\t.\tA\tG,T\t.\tPASS\tDP=3;XI=4\tGT\t0/1\t1/2\n\
chr1\t9\t.\tC\tT\t.\tq10\tDP=3\tGT:XF\t0/1:7\t0/0:8\n\
chr2\t3\t.\tA\tG\t.\tPASS\tXI=5\tGT\t1/1\t0/1\n";

#[test]
fn bcf_60_split_records_leave_out_fields_htslib_assumed() {
    let d = dir("undecl-bcf60-split");
    let f = d.join("in.vcf");
    std::fs::write(&f, format!("{HEAD}{SPLIT}")).unwrap();
    let want = "chr1\t5\t.\tA\tG\t.\tPASS\tDP=3\tGT\t0/1\t1/0\n\
                chr1\t5\t.\tA\tT\t.\tPASS\tDP=3\tGT\t0/0\t0/1\n\
                chr1\t9\t.\tC\tT\t.\tPASS\tDP=3\tGT\t0/1\t0/0\n\
                chr1\t12\t.\tA\tC\t.\tPASS\t.\tGT\t1/0\t0/0\n\
                chr1\t12\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\t0/0\n";
    for j in ["1", "3"] {
        let o = run("norm", &["-m-", "-j", j, "--chunk-bytes", "64"], &f);
        assert!(o.status.success(), "{}", text(&o.stderr));
        // bcftools 1.25 writes the header as it was: nothing uses the names
        assert_eq!(text(&o.stdout), format!("{HEAD}{want}"));
        let e = text(&o.stderr);
        // XI and XF in two records, XI, XJ and XF in two
        assert!(e.contains("10 INFO or FORMAT field(s)") && e.contains("BCF-60"), "{e}");
    }
    // GT missing from the header goes too, and an INFO DP the header has
    // only as FORMAT
    let f3 = d.join("in3.vcf");
    std::fs::write(
        &f3,
        "##fileformat=VCFv4.3\n##FILTER=<ID=PASS,Description=\"All filters passed\">\n\
         ##contig=<ID=chr1,length=1000>\n##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"D\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2\n\
         chr1\t5\t.\tA\tG,T\t.\tPASS\tDP=3\tGT:DP\t0/1:7\t1/2:8\n\
         chr1\t9\t.\tC\tT,G\t.\tPASS\t.\tGT\t0/1\t0|2\n",
    )
    .unwrap();
    let o = run("norm", &["-m-"], &f3);
    assert!(o.status.success(), "{}", text(&o.stderr));
    assert_eq!(
        records(&o),
        "chr1\t5\t.\tA\tG\t.\tPASS\t.\tDP\t7\t8\nchr1\t5\t.\tA\tT\t.\tPASS\t.\tDP\t7\t8\n\
         chr1\t9\t.\tC\tT\t.\tPASS\t.\t.\t.\t.\nchr1\t9\t.\tC\tG\t.\tPASS\t.\t.\t.\t.\n"
    );
    // an INFO DP the header has only as FORMAT, the only name it lacks
    let f4 = d.join("in4.vcf");
    std::fs::write(
        &f4,
        "##fileformat=VCFv4.3\n##FILTER=<ID=PASS,Description=\"All filters passed\">\n\
         ##contig=<ID=chr1,length=1000>\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"G\">\n\
         ##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"D\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2\n\
         chr1\t5\t.\tA\tG,T\t.\tPASS\tDP=3\tGT:DP\t0/1:4\t1/2:5\nchr1\t9\t.\tC\tT\t.\tPASS\t.\tGT\t0/1\t0/0\n",
    )
    .unwrap();
    let o = run("norm", &["-m-"], &f4);
    assert!(o.status.success(), "{}", text(&o.stderr));
    assert_eq!(
        records(&o),
        "chr1\t5\t.\tA\tG\t.\tPASS\t.\tGT:DP\t0/1:4\t1/0:5\nchr1\t5\t.\tA\tT\t.\tPASS\t.\tGT:DP\t0/0:4\t0/1:5\n\
         chr1\t9\t.\tC\tT\t.\tPASS\t.\tGT\t0/1\t0/0\n"
    );
    // BCF out: the records written use none of the names, so the header is
    // the input's, as bcftools writes it
    let out = d.join("out.bcf");
    let o = mmvt().args(["norm", "--no-provenance", "-m-", "-o"]).arg(&out).arg(&f).output().unwrap();
    assert!(o.status.success(), "{}", text(&o.stderr));
    assert!(!bcf_header(&out).contains("Dummy"), "{}", bcf_header(&out));
    std::fs::remove_dir_all(d).unwrap();
}

#[test]
fn bcf_60_joined_records_leave_out_fields_htslib_assumed() {
    let d = dir("undecl-bcf60-join");
    let f = d.join("in.vcf");
    std::fs::write(
        &f,
        format!(
            "{HEAD}chr1\t5\t.\tA\tG\t.\tPASS\tDP=3;XI=4\tGT:XF\t0/1:7\t1/1:8\n\
             chr1\t5\t.\tA\tT\t.\tPASS\tDP=3;XI=5\tGT:XF\t0/1:7\t0/0:8\n\
             chr1\t9\t.\tC\tT,G\t.\tPASS\tDP=3\tGT\t0/1\t0/0\n"
        ),
    )
    .unwrap();
    for args in [&["-m+"][..], &["-m+", "--old-rec-tag", "OR"], &["-m+", "-Ou"]] {
        let o = run("norm", args, &f);
        assert!(o.status.success(), "{args:?}: {}", text(&o.stderr));
        assert!(text(&o.stderr).contains("2 INFO or FORMAT field(s)"), "{args:?}: {}", text(&o.stderr));
        if args.contains(&"-Ou") {
            continue;
        }
        assert_eq!(
            records(&o),
            "chr1\t5\t.\tA\tG,T\t.\tPASS\tDP=3\tGT\t2/1\t1/1\nchr1\t9\t.\tC\tT,G\t.\tPASS\tDP=3\tGT\t0/1\t0/0\n",
            "{args:?}"
        );
    }
    std::fs::remove_dir_all(d).unwrap();
}

#[test]
fn norm_writes_every_record_with_names_missing_from_the_header() {
    let d = dir("undecl-norm");
    let f = d.join("in.vcf");
    std::fs::write(&f, format!("{HEAD}{ALL}")).unwrap();
    // bcftools 1.25 fails writing VCF at chr1:9 (its output header lacks
    // q10); mmvt writes every record, as BCF has them
    let kept = "chr1\t5\t.\tA\tG\t.\tPASS\tDP=3\tGT\t0/1\t0/0\n\
                chr1\t9\t.\tC\tT\t.\tq10\tDP=3\tGT:XF\t0/1:7\t0/0:8\n\
                chr2\t3\t.\tA\tG\t.\tPASS\tXI=5\tGT\t1/1\t0/1\n";
    for (args, want) in [
        (&["-d", "all"][..], ALL.to_string()),
        (&["-d", "exact", "-j", "3", "--chunk-bytes", "64"], ALL.to_string()),
        (&["-m-"], kept.replace("\nchr1\t9", "\nchr1\t7\t.\tA\tG\t.\tPASS\tDP=3\tGT\t0/1\t1/0\nchr1\t7\t.\tA\tT\t.\tPASS\tDP=3\tGT\t0/0\t0/1\nchr1\t9")),
        (&["-m+"], ALL.to_string()),
    ] {
        let o = run("norm", args, &f);
        assert!(o.status.success(), "{args:?}: {}", text(&o.stderr));
        assert!(text(&o.stdout).starts_with(HEAD), "{args:?}: the header is the input's");
        assert_eq!(records(&o), want, "{args:?}");
    }
    // BCF out: the header gets the lines htslib assumes that the records
    // written use, numbered as htslib numbers them, before the provenance
    // line; to a file and to stdout alike, at any thread count
    let out = d.join("out.bcf");
    let o = mmvt().args(["norm", "-m-", "-Ou", "-o"]).arg(&out).arg(&f).output().unwrap();
    assert!(o.status.success(), "{}", text(&o.stderr));
    // in the order htslib added them
    let h = bcf_header(&out);
    let tail = "##INFO=<ID=XI,Number=1,Type=String,Description=\"Dummy\",IDX=3>\n\
                ##FILTER=<ID=q10,Description=\"Dummy\",IDX=4>\n\
                ##FORMAT=<ID=XF,Number=1,Type=String,Description=\"Dummy\",IDX=5>\n\
                ##contig=<ID=chr2,IDX=1>\n##mm=";
    assert!(h.contains(tail), "{h}");
    let back = mmvt().args(["view", "--no-provenance"]).arg(&out).output().unwrap();
    assert!(back.status.success());
    assert!(text(&back.stdout).ends_with(&format!("chr1\t9\t.\tC\tT\t.\tq10\tDP=3\tGT:XF\t0/1:7\t0/0:8\n{}", &ALL[ALL.find("chr2").unwrap()..])));
    let file = std::fs::read(&out).unwrap();
    for j in ["1", "3"] {
        let o = mmvt().args(["norm", "-m-", "-Ou", "--no-provenance", "-j", j, "--chunk-bytes", "64", "-o"]).arg(&out).arg(&f).output().unwrap();
        assert!(o.status.success(), "{}", text(&o.stderr));
        let s = mmvt().args(["norm", "-m-", "-Ou", "--no-provenance", "-j", j]).arg(&f).output().unwrap();
        assert!(s.status.success(), "{}", text(&s.stderr));
        assert!(s.stdout == std::fs::read(&out).unwrap(), "-j {j}: stdout and file differ");
        assert!(s.stdout.len() < file.len(), "-j {j}: no provenance line");
    }
    std::fs::remove_dir_all(d).unwrap();
}

#[test]
fn names_of_records_left_out_are_numbered_all_the_same() {
    // htslib reads every record, so XA (only in records -c x leaves out)
    // takes number 2 and XB 3; only XB's line is in the header
    let d = dir("undecl-cx");
    let fa = d.join("ref.fa");
    std::fs::write(&fa, ">chr1\nCAGATTTTCATATTATGCAGAAAATCTACTTCGCCTGATACGAGTCGGTTATCT\n").unwrap();
    let f = d.join("in.vcf");
    std::fs::write(
        &f,
        "##fileformat=VCFv4.3\n##contig=<ID=chr1,length=54>\n##INFO=<ID=DP,Number=1,Type=Integer,Description=\"D\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
         chr1\t5\t.\tA\tG\t.\tPASS\tDP=3;XA=1\nchr1\t7\t.\tT\tG\t.\tPASS\tDP=3;XB=1\nchr1\t9\t.\tN\tT\t.\tPASS\tXA=2\n",
    )
    .unwrap();
    for ops in [&[][..], &["-m-"], &["-d", "all"]] {
        let out = d.join("out.bcf");
        let o = mmvt()
            .args(["norm", "--no-provenance", "-c", "x", "-f"])
            .arg(&fa)
            .args(ops)
            .arg("-o")
            .arg(&out)
            .arg(&f)
            .output()
            .unwrap();
        assert!(o.status.success(), "{ops:?}: {}", text(&o.stderr));
        let h = bcf_header(&out);
        assert!(h.ends_with("##INFO=<ID=XB,Number=1,Type=String,Description=\"Dummy\",IDX=3>\n"), "{ops:?}: {h}");
        assert!(!h.contains("XA"), "{ops:?}: {h}");
    }
    std::fs::remove_dir_all(d).unwrap();
}

#[test]
fn view_filters_read_names_missing_from_the_header() {
    let d = dir("undecl-view");
    let f = d.join("in.vcf");
    std::fs::write(&f, format!("{HEAD}{ALL}")).unwrap();
    // bcftools 1.25's output
    let o = run("view", &["-v", "snps"], &f);
    assert!(o.status.success(), "{}", text(&o.stderr));
    assert_eq!(text(&o.stdout), format!("{HEAD}{ALL}"));
    let o = run("view", &["-c", "2", "-j", "3", "--chunk-bytes", "64"], &f);
    assert!(o.status.success(), "{}", text(&o.stderr));
    assert_eq!(
        records(&o),
        "chr1\t7\t.\tA\tG,T\t.\tPASS\tDP=3;XI=4;AC=2,1;AN=4\tGT\t0/1\t1/2\nchr2\t3\t.\tA\tG\t.\tPASS\tXI=5;AC=3;AN=4\tGT\t1/1\t0/1\n"
    );
    // BCF out with no record written that uses one: the input's header, as
    // bcftools writes it
    let out = d.join("indels.bcf");
    let o = mmvt().args(["view", "--no-provenance", "-v", "indels", "-o"]).arg(&out).arg(&f).output().unwrap();
    assert!(o.status.success(), "{}", text(&o.stderr));
    assert!(!bcf_header(&out).contains("Dummy"));
    // BCF out with records that use them (bcftools fails at chr1:7): the
    // lines they use
    let out = d.join("multi.bcf");
    let o = mmvt().args(["view", "--no-provenance", "-m", "3", "-o"]).arg(&out).arg(&f).output().unwrap();
    assert!(o.status.success(), "{}", text(&o.stderr));
    let h = bcf_header(&out);
    assert!(h.ends_with("##INFO=<ID=XI,Number=1,Type=String,Description=\"Dummy\",IDX=3>\n"), "{h}");
    std::fs::remove_dir_all(d).unwrap();
}

#[test]
fn view_stops_where_bcftools_stops_subsetting_samples() {
    let d = dir("undecl-subset");
    let f = d.join("in.vcf");
    std::fs::write(&f, format!("{HEAD}{ALL}")).unwrap();
    // a record that makes htslib add a line stops bcftools in sample subset
    // mode ("Undefined tags in the header, cannot proceed in the sample
    // subset mode")
    for args in [&["-s", "s2"][..], &["-G"], &["-s", "s1", "-a"], &["-s", "s1", "-Ou"]] {
        let o = run("view", args, &f);
        assert_eq!(o.status.code(), Some(1), "{args:?}");
        let e = text(&o.stderr);
        assert!(e.contains("chr1:7") && e.contains("sample subset mode"), "{args:?}: {e}");
    }
    // unless the reader leaves it out (-f): then bcftools fails formatting a
    // later record that uses the name, against the subset's header
    let flt = d.join("flt.vcf");
    std::fs::write(
        &flt,
        format!(
            "{HEAD}chr1\t5\t.\tA\tG\t.\tPASS\tDP=3\tGT\t0/1\t0/0\nchr1\t9\t.\tC\tT\t.\tq10\tDP=3\tGT\t0/1\t0/0\n\
             chr1\t20\t.\tC\tT\t.\tPASS\tDP=4\tGT\t0/1\t1/1\nchr1\t30\t.\tA\tG\t.\tq10;PASS\tDP=1\tGT\t1/1\t0/1\n"
        ),
    )
    .unwrap();
    let o = run("view", &["-f", "PASS", "-s", "s1"], &flt);
    assert_eq!(o.status.code(), Some(1));
    let e = text(&o.stderr);
    assert!(e.contains("chr1:30") && e.contains("FILTER q10"), "{e}");
    // -f PASS with all samples reads on
    let o = run("view", &["-f", "PASS"], &flt);
    assert!(o.status.success(), "{}", text(&o.stderr));
    std::fs::remove_dir_all(d).unwrap();
}

#[test]
fn norm_a_c_s_and_targets_read_names_missing_from_the_header() {
    // a worker's copy of the header lacks the names, so these lines are done
    // again in the sink, against the header htslib adds the lines to;
    // bcftools 1.25 atomizes through that header (abuf's out_hdr is the
    // reading header), so the atoms keep XI and XF, unlike split records
    let d = dir("undecl-atomize");
    let fa = d.join("ref.fa");
    std::fs::write(&fa, ">chr1\nCAGATTTTCATATTATGCAGAAAATCTACTTCGCCTGATACGAGTCGGTTATCT\n").unwrap();
    let head = HEAD.replace("length=1000", "length=54");
    let body = "chr1\t2\t.\tA\tG\t.\tPASS\tDP=3\tGT\t0/1\t0/0\n\
                chr1\t5\t.\tTT\tGA\t.\tPASS\tDP=3;XI=4\tGT:XF\t0/1:7\t1/1:8\n\
                chr1\t9\t.\tG\tC\t.\tq10\tXI=1\tGT\t0/1\t0/0\n\
                chr1\t12\t.\tATA\tGTA,A\t.\tPASS\tXI=2\tGT:XF\t1/2:3\t0/0:.\n";
    let f = d.join("in.vcf");
    std::fs::write(&f, format!("{head}{body}chr2\t3\t.\tAC\tGT\t.\tPASS\tXJ=2\tGT\t1/1\t0/1\n")).unwrap();
    let f1 = d.join("in1.vcf");
    std::fs::write(&f1, format!("{head}{body}")).unwrap();
    let atoms = "chr1\t2\t.\tA\tG\t.\tPASS\tDP=3\tGT\t0/1\t0/0\n\
                 chr1\t5\t.\tT\tG\t.\tPASS\tDP=3;XI=4\tGT:XF\t0/1:7\t1/1:8\n\
                 chr1\t6\t.\tT\tA\t.\tPASS\tDP=3;XI=4\tGT:XF\t0/1:7\t1/1:8\n";
    let fa_s = fa.to_str().unwrap();
    let cases: [(&[&str], &Path, String); 3] = [
        (
            &["-a"],
            &f,
            format!(
                "{atoms}chr1\t9\t.\tG\tC\t.\tq10\tXI=1\tGT\t0/1\t0/0\n\
                 chr1\t12\t.\tA\tG,*\t.\tPASS\tXI=2\tGT:XF\t1/2:3\t0/0:.\n\
                 chr1\t12\t.\tATA\tA,*\t.\tPASS\tXI=2\tGT:XF\t2/1:3\t0/0:.\n\
                 chr2\t3\t.\tA\tG\t.\tPASS\tXJ=2\tGT\t1/1\t0/1\nchr2\t4\t.\tC\tT\t.\tPASS\tXJ=2\tGT\t1/1\t0/1\n"
            ),
        ),
        // -c s swaps REF G for the reference's C at 9, GT following, then -a
        (
            &["-a", "-f", fa_s, "-c", "s"],
            &f1,
            format!(
                "{atoms}chr1\t9\t.\tC\tG\t.\tq10\tXI=1\tGT\t1/0\t1/1\n\
                 chr1\t12\t.\tA\tG,*\t.\tPASS\tXI=2\tGT:XF\t1/2:3\t0/0:.\n\
                 chr1\t12\t.\tATT\tA,*\t.\tPASS\tXI=2\tGT:XF\t2/1:3\t0/0:.\n"
            ),
        ),
        (
            &["-a", "-t", "chr2"],
            &f,
            "chr2\t3\t.\tA\tG\t.\tPASS\tXJ=2\tGT\t1/1\t0/1\nchr2\t4\t.\tC\tT\t.\tPASS\tXJ=2\tGT\t1/1\t0/1\n".to_string(),
        ),
    ];
    for (args, input, want) in &cases {
        for j in ["1", "3"] {
            let mut a = args.to_vec();
            a.extend(["-j", j, "--chunk-bytes", "64"]);
            let o = run("norm", &a, input);
            assert!(o.status.success(), "{args:?} -j {j}: {}", text(&o.stderr));
            assert_eq!(records(&o), *want, "{args:?} -j {j}");
            // BCF out holds the same records
            let out = d.join("out.bcf");
            let o = mmvt().args(["norm", "--no-provenance"]).args(&a).arg("-o").arg(&out).arg(input).output().unwrap();
            assert!(o.status.success(), "{args:?} -j {j}: {}", text(&o.stderr));
            let o = mmvt().args(["view", "--no-provenance"]).arg(&out).output().unwrap();
            assert!(o.status.success(), "{args:?} -j {j}: {}", text(&o.stderr));
            assert_eq!(records(&o), *want, "{args:?} -j {j} BCF");
        }
    }
    // names in the lines -t leaves out are numbered all the same (XI, XF
    // and q10 take 3 to 5), as htslib reads every line
    let out = d.join("t.bcf");
    let o = mmvt().args(["norm", "--no-provenance", "-a", "-t", "chr2", "-Ou", "-o"]).arg(&out).arg(&f).output().unwrap();
    assert!(o.status.success(), "{}", text(&o.stderr));
    let h = bcf_header(&out);
    assert!(h.contains("##INFO=<ID=XJ,Number=1,Type=String,Description=\"Dummy\",IDX=6>"), "{h}");
    assert!(h.contains("##contig=<ID=chr2,IDX=1>") && !h.contains("ID=XI"), "{h}");
    std::fs::remove_dir_all(d).unwrap();
}

#[test]
fn a_nul_in_the_sample_columns_stops_norm_where_htslib_stops() {
    let d = dir("undecl-nul");
    let fa = d.join("ref.fa");
    std::fs::write(&fa, ">chr1\nCAGATTTTCATATTATGCAGAAAATCTACTTCGCCTGATACGAGTCGGTTATCT\n").unwrap();
    let head = HEAD.replace("length=1000", "length=54");
    let line = |samples: &str| format!("{head}chr1\t5\t.\tA\tG\t.\tPASS\tDP=3\tGT\t0/1\t0/0\nchr1\t7\t.\tA\tG\t.\tPASS\tDP=3\t{samples}\n");
    let bad = [("in the samples", "GT\t0/1\t0/0\0\0"), ("in FORMAT", "GT\0\t0/1\t0/0")];
    for (what, samples) in bad {
        let f = d.join("nul.vcf");
        std::fs::write(&f, line(samples)).unwrap();
        for args in [&["-m-"][..], &["-d", "exact"], &["-c", "w", "-f", fa.to_str().unwrap()], &["-m+", "-Ou"]] {
            let o = run("norm", args, &f);
            assert_eq!(o.status.code(), Some(1), "{what} {args:?}");
            let e = text(&o.stderr);
            assert!(e.contains("chr1:7") && e.contains("NUL"), "{what} {args:?}: {e}");
        }
    }
    // past the samples htslib reads, or after FORMAT `.`, a NUL passes
    for samples in ["GT\t0/1\t0/0\tx\0", ".\0\t0/1\t0/0"] {
        let f = d.join("ok.vcf");
        std::fs::write(&f, line(samples)).unwrap();
        let o = run("norm", &["-m-"], &f);
        assert!(o.status.success(), "{samples:?}: {}", text(&o.stderr));
    }
    std::fs::remove_dir_all(d).unwrap();
}

#[test]
fn a_file_that_cannot_be_opened_is_named_once() {
    let d = dir("undecl-open");
    let f = d.join("in.vcf");
    std::fs::write(&f, format!("{HEAD}{ALL}")).unwrap();
    let nope = d.join("nope.txt");
    let n = nope.to_str().unwrap();
    let fs = f.to_str().unwrap();
    let cases: [&[&str]; 9] = [
        &["view", n],
        &["norm", "-m-", n],
        &["query", "-f", "%POS\n", n],
        &["sort", n],
        &["concat", n],
        &["view", "-S", n, fs],
        &["view", "-T", n, fs],
        &["view", "-R", n, fs],
        &["norm", "-f", n, fs],
    ];
    for args in cases {
        // --quiet: the run's start line names the inputs
        let o = mmvt().arg(args[0]).arg("--quiet").args(&args[1..]).output().unwrap();
        assert_eq!(o.status.code(), Some(1), "{args:?}");
        let e = text(&o.stderr);
        assert_eq!(e.matches("nope.txt").count(), 1, "{args:?}: {e}");
        assert!(e.contains("No such file"), "{args:?}: {e}");
    }
    std::fs::remove_dir_all(d).unwrap();
}
