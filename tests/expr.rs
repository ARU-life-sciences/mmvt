//! Filter expressions (`-i`/`-e`; src/expr, docs/expressions.md) in
//! `mmvt view`, `query` and `norm`, against bcftools 1.25: every expected
//! output below is bcftools 1.25's on the fixture (checked 2026-12-30),
//! and the bcftools bugs BCF-50 to BCF-59 (notes/bcftools_repros.md),
//! copied or not as docs/divergences.md says.
#![cfg(feature = "cli")]

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

fn mmvt() -> Command {
    let mut c = Command::new(env!("CARGO_BIN_EXE_mmvt"));
    c.env_remove("MM_NO_PROVENANCE").env_remove("MM_LOG").env("MM_PROGRESS", "never");
    c
}

fn write(name: &str, content: &str) -> PathBuf {
    let p = Path::new(env!("CARGO_TARGET_TMPDIR")).join(name);
    std::fs::write(&p, content).unwrap();
    p
}

fn text(b: &[u8]) -> String {
    String::from_utf8_lossy(b).into_owned()
}

/// The output without its `##` lines.
fn body(b: &[u8]) -> String {
    text(b).lines().filter(|l| !l.starts_with("##")).map(|l| format!("{l}\n")).collect()
}

fn query(args: &[&str], file: &Path) -> Output {
    mmvt().args(["query", "--quiet"]).args(args).arg(file).output().unwrap()
}

fn ok(o: &Output) -> String {
    assert!(o.status.success(), "{}", text(&o.stderr));
    text(&o.stdout)
}

const FIX: &str = "##fileformat=VCFv4.2
##FILTER=<ID=PASS,Description=\"All filters passed\">
##FILTER=<ID=q10,Description=\"Quality below 10\">
##contig=<ID=chr1,length=10000>
##contig=<ID=chr2,length=10000>
##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">
##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele frequency\">
##INFO=<ID=S,Number=1,Type=String,Description=\"A string\">
##INFO=<ID=FL,Number=0,Type=Flag,Description=\"A flag\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC
chr1\t100\trs1\tA\tG\t50\tPASS\tDP=30;AF=0.5;S=ab;FL\tGT:DP:AD\t0/1:10:5,5\t0/0:12:12,0\t1/1:8:0,8
chr1\t200\trs2\tC\tT,G\t5\tq10\tDP=8;AF=0.1,0.2\tGT:DP:AD\t1/2:3:0,1,2\t./.:.:.\t0/1:20:10,10
chr1\t300\t.\tAT\tA\t.\tPASS\tS=cd\tGT:DP:AD\t0|1:15:7,8\t0|0:30:30,0\t0/0:2:2,0
chr2\t50\trs4;rs5\tG\tGTT\t99\t.\tDP=.;FL\tGT:DP:AD\t1/1:25:0,25\t0/1:9:4,5\t./.:.:.
chr2\t80\trs6\tT\t<DEL>\t20\tPASS\tAF=.\tGT:DP:AD\t0/0:5:5,.\t0/1:6:3,3\t0/0:7:7,0
";

/// Expression; what `query -i EXPR -f '%POS '` prints (spaces as
/// bcftools'); what `query -e EXPR -f '[%POS:%SAMPLE ]'` prints. Empty
/// for the last three, which both refuse.
const TABLE: &[(&str, &str, &str)] = &[
    ("QUAL>10", "100  50  80", "200:A 200:B 200:C  300:A 300:B 300:C"),
    ("QUAL=\".\"", "300", "100:A 100:B 100:C  200:A 200:B 200:C  50:A 50:B 50:C  80:A 80:B 80:C"),
    ("FILTER=\"PASS\"", "100  300  80", "200:A 200:B 200:C  50:A 50:B 50:C"),
    ("FILTER=\"q10\"", "200", "100:A 100:B 100:C  300:A 300:B 300:C  50:A 50:B 50:C  80:A 80:B 80:C"),
    ("FILTER=\".\"", "50", "100:A 100:B 100:C  200:A 200:B 200:C  300:A 300:B 300:C  80:A 80:B 80:C"),
    ("FILTER!=\"PASS\"", "200  50", "100:A 100:B 100:C  300:A 300:B 300:C  80:A 80:B 80:C"),
    ("FILTER~\"q10\"", "200", "100:A 100:B 100:C  300:A 300:B 300:C  50:A 50:B 50:C  80:A 80:B 80:C"),
    ("CHROM=\"chr2\"", "50  80", "100:A 100:B 100:C  200:A 200:B 200:C  300:A 300:B 300:C"),
    ("POS>=200 && POS<=300", "200  300", "100:A 100:B 100:C  50:A 50:B 50:C  80:A 80:B 80:C"),
    ("ID=\"rs1\"", "100", "200:A 200:B 200:C  300:A 300:B 300:C  50:A 50:B 50:C  80:A 80:B 80:C"),
    ("ID=\".\"", "300", "100:A 100:B 100:C  200:A 200:B 200:C  50:A 50:B 50:C  80:A 80:B 80:C"),
    ("ID=\"rs5\"", "50", "100:A 100:B 100:C  200:A 200:B 200:C  300:A 300:B 300:C  80:A 80:B 80:C"),
    ("ID~\"rs[46]\"", "50  80", "100:A 100:B 100:C  200:A 200:B 200:C  300:A 300:B 300:C"),
    ("ID!~\"rs1\"", "100", "200:A 200:B 200:C  300:A 300:B 300:C  50:A 50:B 50:C  80:A 80:B 80:C"),
    ("REF=\"AT\"", "300", "100:A 100:B 100:C  200:A 200:B 200:C  50:A 50:B 50:C  80:A 80:B 80:C"),
    ("ALT=\"G\"", "100  200", "300:A 300:B 300:C  50:A 50:B 50:C  80:A 80:B 80:C"),
    ("ALT[1]=\"G\"", "200", "100:A 100:B 100:C  300:A 300:B 300:C  50:A 50:B 50:C  80:A 80:B 80:C"),
    ("ALT~\"<DEL>\"", "80", "100:A 100:B 100:C  200:A 200:B 200:C  300:A 300:B 300:C  50:A 50:B 50:C"),
    ("TYPE=\"snp\"", "100  200", "300:A 300:B 300:C  50:A 50:B 50:C  80:A 80:B 80:C"),
    ("TYPE=\"indel\"", "300  50", "100:A 100:B 100:C  200:A 200:B 200:C  80:A 80:B 80:C"),
    ("TYPE=\"other\"", "80", "100:A 100:B 100:C  200:A 200:B 200:C  300:A 300:B 300:C  50:A 50:B 50:C"),
    ("TYPE~\"snp\"", "100  200", "300:A 300:B 300:C  50:A 50:B 50:C  80:A 80:B 80:C"),
    ("N_ALT=2", "200", "100:A 100:B 100:C  300:A 300:B 300:C  50:A 50:B 50:C  80:A 80:B 80:C"),
    ("N_SAMPLES=3", "100  200  300  50  80", ""),
    ("ILEN<0", "300", "100:A 100:B 100:C  200:A 200:B 200:C  50:A 50:B 50:C  80:A 80:B 80:C"),
    ("ILEN=2", "50", "100:A 100:B 100:C  200:A 200:B 200:C  300:A 300:B 300:C  80:A 80:B 80:C"),
    ("INFO/DP>10", "100", "200:A 200:B 200:C  300:A 300:B 300:C  50:A 50:B 50:C  80:A 80:B 80:C"),
    ("INFO/DP=\".\"", "300  50  80", "100:A 100:B 100:C  200:A 200:B 200:C"),
    ("AF>0.15", "100  200", "300:A 300:B 300:C  50:A 50:B 50:C  80:A 80:B 80:C"),
    ("AF[0]>0.05", "100  200", "300:A 300:B 300:C  50:A 50:B 50:C  80:A 80:B 80:C"),
    ("AF=\".\"", "300  50  80", "100:A 100:B 100:C  200:A 200:B 200:C"),
    ("S=\"ab\"", "100", "200:A 200:B 200:C  300:A 300:B 300:C  50:A 50:B 50:C  80:A 80:B 80:C"),
    ("S~\"c\"", "300", "100:A 100:B 100:C  200:A 200:B 200:C  50:A 50:B 50:C  80:A 80:B 80:C"),
    ("S!=\"ab\"", "200  300  50  80", "100:A 100:B 100:C"),
    ("FL", "", "100:A 100:B 100:C  200:A 200:B 200:C  300:A 300:B 300:C  50:A 50:B 50:C  80:A 80:B 80:C"),
    ("FL=1", "100  50", "200:A 200:B 200:C  300:A 300:B 300:C  80:A 80:B 80:C"),
    ("FL=0", "200  300  80", "100:A 100:B 100:C  50:A 50:B 50:C"),
    ("INFO/FL!=1", "200  300  80", "100:A 100:B 100:C  50:A 50:B 50:C"),
    ("FMT/DP>20", "300  50", "100:A 100:B 100:C  200:A 200:B 200:C  300:A 300:C  50:B 50:C  80:A 80:B 80:C"),
    ("FMT/DP[0]>20", "50", "100:A 100:B 100:C  200:A 200:B 200:C  300:A 300:B 300:C  50:B 50:C  80:A 80:B 80:C"),
    ("FMT/DP[1-2]>=10", "100  200  300", "100:A 100:C  200:A 200:B  300:A 300:C  50:A 50:B 50:C  80:A 80:B 80:C"),
    ("FMT/DP[*]=\".\"", "200  50", "100:A 100:B 100:C  200:A 200:C  300:A 300:B 300:C  50:A 50:B  80:A 80:B 80:C"),
    ("FMT/AD[*:1]>=8", "100  200  300  50", "100:A 100:B  200:A 200:B  300:B 300:C  50:B 50:C  80:A 80:B 80:C"),
    ("FMT/AD[1:0]>10", "100  300", "100:A 100:C  200:A 200:B 200:C  300:A 300:C  50:A 50:B 50:C  80:A 80:B 80:C"),
    ("FMT/AD[0:*]=5", "100  80", "100:B 100:C  200:A 200:B 200:C  300:A 300:B 300:C  50:A 50:B 50:C  80:B 80:C"),
    ("GT=\"het\"", "100  200  300  50  80", "100:B 100:C  200:B  300:B 300:C  50:A 50:C  80:A 80:C"),
    ("GT=\"hom\"", "100  300  50  80", "100:A  200:A 200:B 200:C  300:A  50:B 50:C  80:B"),
    ("GT=\"AA\"", "100  50", "100:A 100:B  200:A 200:B 200:C  300:A 300:B 300:C  50:B 50:C  80:A 80:B 80:C"),
    ("GT=\"RA\"", "100  200  300  50  80", "100:B 100:C  200:A 200:B  300:B 300:C  50:A 50:C  80:A 80:C"),
    ("GT=\"mis\"", "200  50", "100:A 100:B 100:C  200:A 200:C  300:A 300:B 300:C  50:A 50:B  80:A 80:B 80:C"),
    ("GT=\"ref\"", "100  300  80", "100:A 100:C  200:A 200:B 200:C  300:A  50:A 50:B 50:C  80:B"),
    ("GT=\"alt\"", "100  200  300  50  80", "100:B  200:B  300:B 300:C  50:C  80:A 80:C"),
    ("GT=\"0|1\"", "300", "100:A 100:B 100:C  200:A 200:B 200:C  300:B 300:C  50:A 50:B 50:C  80:A 80:B 80:C"),
    ("GT=\"1/2\"", "200", "100:A 100:B 100:C  200:B 200:C  300:A 300:B 300:C  50:A 50:B 50:C  80:A 80:B 80:C"),
    ("GT~\"\\|\"", "100  200  300  50  80", ""),
    ("GT!=\"het\"", "100  200  300  50  80", "100:A  200:A 200:C  300:A  50:B  80:B"),
    ("AC[0]>1", "100  200  50", "300:A 300:B 300:C  80:A 80:B 80:C"),
    ("AN=6", "100  300  80", "200:A 200:B 200:C  50:A 50:B 50:C"),
    ("AF[0]=0.5", "100", "200:A 200:B 200:C  300:A 300:B 300:C  50:A 50:B 50:C  80:A 80:B 80:C"),
    ("MAF>0.3", "100", "200:A 200:B 200:C  300:A 300:B 300:C  50:A 50:B 50:C  80:A 80:B 80:C"),
    ("MAC>=2", "100", "200:A 200:B 200:C  300:A 300:B 300:C  50:A 50:B 50:C  80:A 80:B 80:C"),
    ("SUM(FMT/DP)>40", "300", "100:A 100:B 100:C  200:A 200:B 200:C  50:A 50:B 50:C  80:A 80:B 80:C"),
    ("MAX(FMT/DP)>=25", "300  50", "100:A 100:B 100:C  200:A 200:B 200:C  80:A 80:B 80:C"),
    ("MIN(FMT/AD)=0", "100  200  300  50  80", ""),
    ("AVG(FMT/DP)>12", "300  50", "100:A 100:B 100:C  200:A 200:B 200:C  80:A 80:B 80:C"),
    ("MEDIAN(FMT/DP)=10", "100", "200:A 200:B 200:C  300:A 300:B 300:C  50:A 50:B 50:C  80:A 80:B 80:C"),
    ("STDEV(FMT/DP)>5", "200  300  50", "100:A 100:B 100:C  80:A 80:B 80:C"),
    ("ABS(ILEN)=2", "50", "100:A 100:B 100:C  200:A 200:B 200:C  300:A 300:B 300:C  80:A 80:B 80:C"),
    ("COUNT(FMT/DP)=3", "100  300  80", "200:A 200:B 200:C  50:A 50:B 50:C"),
    ("COUNT(GT=\"het\")>=1", "100  200  300  50  80", ""),
    ("strlen(REF)>1", "300", "100:A 100:B 100:C  200:A 200:B 200:C  50:A 50:B 50:C  80:A 80:B 80:C"),
    ("strlen(S)=2", "100  300", "200:A 200:B 200:C  50:A 50:B 50:C  80:A 80:B 80:C"),
    ("PHRED(0.01)=20", "100  200  300  50  80", ""),
    ("binom(FMT/AD)<0.5", "", "100:A 100:B 100:C  200:A 200:B 200:C  300:A 300:B 300:C  50:A 50:B 50:C  80:A 80:B 80:C"),
    ("N_PASS(GT=\"het\")>=2", "200", "100:A 100:B 100:C  300:A 300:B 300:C  50:A 50:B 50:C  80:A 80:B 80:C"),
    ("F_PASS(FMT/DP>9)>0.5", "100  300", "200:A 200:B 200:C  50:A 50:B 50:C  80:A 80:B 80:C"),
    ("INFO/DP*2>50", "100", "200:A 200:B 200:C  300:A 300:B 300:C  50:A 50:B 50:C  80:A 80:B 80:C"),
    ("QUAL/2>20", "100  50", "200:A 200:B 200:C  300:A 300:B 300:C  80:A 80:B 80:C"),
    ("QUAL-INFO/DP>10", "100", "200:A 200:B 200:C  300:A 300:B 300:C  50:A 50:B 50:C  80:A 80:B 80:C"),
    ("-INFO/DP<-10", "100", "200:A 200:B 200:C  300:A 300:B 300:C  50:A 50:B 50:C  80:A 80:B 80:C"),
    ("1+2*3=7", "100  200  300  50  80", ""),
    ("(QUAL>10 & FMT/DP>10) | POS=300", "100  300  50", "100:A 100:C  200:A 200:B 200:C  300:A 300:B 300:C  50:B 50:C  80:A 80:B 80:C"),
    ("QUAL>10 && FMT/DP>10", "100  50", "100:A 100:C  200:A 200:B 200:C  300:A 300:B 300:C  50:B 50:C  80:A 80:B 80:C"),
    ("QUAL>10 & FMT/DP>10", "100  50", "100:A 100:C  200:A 200:B 200:C  300:A 300:B 300:C  50:B 50:C  80:A 80:B 80:C"),
    ("FMT/DP>10 && GT=\"het\"", "100  200  300  50", "100:C  200:B  300:C  50:C  80:A 80:B 80:C"),
    ("FMT/DP>10 & GT=\"het\"", "200  300", "100:A 100:B 100:C  200:A 200:B  300:B 300:C  50:A 50:B 50:C  80:A 80:B 80:C"),
    ("FMT/DP>10 || GT=\"hom\"", "100  200  300  50  80", ""),
    ("FMT/DP>10 | GT=\"hom\"", "100  200  300  50  80", "100:A  200:A 200:B  50:B 50:C  80:B"),
    ("SMPL_MAX(FMT/AD)>8", "100  200  300  50", "100:A 100:C  200:A 200:B  300:A 300:C  50:B 50:C  80:A 80:B 80:C"),
    ("sMAX(FMT/AD)>8", "100  200  300  50", "100:A 100:C  200:A 200:B  300:A 300:C  50:B 50:C  80:A 80:B 80:C"),
    ("QUAL>10 || INFO/DP=\".\"", "100  300  50  80", "200:A 200:B 200:C"),
    ("QUAL>=50 || INFO/DP<10", "100  200  50", "300:A 300:B 300:C  80:A 80:B 80:C"),
    ("DP>10", "", ""),
    ("!FL", "", ""),
    ("INFO/DP=.", "", ""),
];

fn squash(s: &str) -> String {
    s.replace('\n', " ").trim().to_string()
}

#[test]
fn query_selects_records_and_samples_as_bcftools() {
    let f = write("expr_fix.vcf", FIX);
    let mut bad = Vec::new();
    for &(e, inc, exc) in TABLE {
        let i = query(&["-i", e, "-f", "%POS "], &f);
        let x = query(&["-e", e, "-f", "[%POS:%SAMPLE ]"], &f);
        if inc.is_empty() && exc.is_empty() {
            // both refuse: bcftools exits 255, mmvt 1, before any record
            if i.status.code() != Some(1) || x.status.code() != Some(1) || !i.stdout.is_empty() {
                bad.push(format!("{e}: expected an error, got {:?}", i.status));
            }
            continue;
        }
        if !i.status.success() || squash(&text(&i.stdout)) != inc {
            bad.push(format!("-i {e}: {:?} {}", text(&i.stdout), text(&i.stderr)));
        }
        if !x.status.success() || squash(&text(&x.stdout)) != exc {
            bad.push(format!("-e {e}: {:?} {}", text(&x.stdout), text(&x.stderr)));
        }
    }
    assert!(bad.is_empty(), "{} of {} differ:\n{}", bad.len(), TABLE.len(), bad.join("\n"));
}

#[test]
fn bad_expressions_fail_with_bcftools_messages() {
    let f = write("expr_bad.vcf", FIX);
    for (e, msg) in [
        ("DP>10", "ambiguous filtering expression, both INFO/DP and FORMAT/DP are defined in the VCF header"),
        ("!FL", "Could not parse the expression: [!FL]"),
        ("INFO/DP=.", "the tag \".\" is not defined in the VCF header"),
    ] {
        let o = query(&["-i", e, "-f", "%POS\n"], &f);
        assert_eq!(o.status.code(), Some(1), "{e}");
        assert!(text(&o.stderr).contains(msg), "{e}: {}", text(&o.stderr));
    }
    let o = mmvt().args(["view", "--quiet", "-i", "QUAL>1", "-e", "QUAL>2"]).arg(&f).output().unwrap();
    assert_eq!(o.status.code(), Some(2));
}

#[test]
fn query_functions_as_bcftools() {
    let f = write("expr_func.vcf", FIX);
    let fmt = "%POS %SUM(FMT/DP) %MAX(FMT/AD) %MIN(INFO/AF) %AVG(FMT/DP) %MEDIAN(FMT/AD) %STDEV(FMT/DP) %COUNT(FMT/AD) %N_PASS(GT=\"het\") %N_PASS(FMT/DP>9)\n";
    assert_eq!(
        ok(&query(&["-f", fmt], &f)),
        "100 30 12 0.5 10 5 1.63299 6 1 2
200 23 10 0.1 11.5 2 8.5 5 2 1
300 47 30 . 15.6667 4.5 11.4407 6 1 2
50 34 25 . 17 4.5 8 4 1 1
80 18 7 . 6 3 0.816497 5 1 0
"
    );
    assert_eq!(
        ok(&query(&["-f", "%POS[ %SAMPLE=%sSUM(FMT/AD)/%SMPL_MAX(FMT/AD)]\n"], &f)),
        "100 A=10/5 B=12/12 C=8/8
200 A=3/2 B=nan/nan C=20/10
300 A=15/8 B=30/30 C=2/2
50 A=25/25 B=9/5 C=nan/nan
80 A=5/5 B=6/3 C=7/7
"
    );
    assert_eq!(
        ok(&query(&["-f", "%POS %ABS(INFO/AF) %PHRED(INFO/AF) %strlen(REF) %BINOM(FMT/AD)\n"], &f)),
        "100 0.5 3.0103 1 1
200 0.1 10 1 1
300 . . 2 1
50 . . 1 1
80 nan nan 1 1
"
    );
}

#[test]
fn query_per_sample_filters_as_bcftools() {
    let f = write("expr_smpl.vcf", FIX);
    let fmt = "%POS[ %SAMPLE:%DP]\n";
    assert_eq!(ok(&query(&["-i", "FMT/DP>10", "-f", fmt], &f)), "100 B:12\n200 C:20\n300 A:15 B:30\n50 A:25\n");
    assert_eq!(
        ok(&query(&["-e", "FMT/DP>10", "-f", fmt], &f)),
        "100 A:10 C:8\n200 A:3 B:.\n300 C:2\n50 B:9 C:.\n80 A:5 B:6 C:7\n"
    );
    assert_eq!(
        ok(&query(&["-i", "FMT/DP>10", "-F", "x", "-f", fmt], &f)),
        "100 x:x B:12 x:x\n200 x:x x:x C:20\n300 A:15 B:30 x:x\n50 A:25 x:x x:x\n"
    );
    // -H names the samples only when the filter selects records alone
    assert_eq!(
        ok(&query(&["-i", "FMT/DP>10", "-H", "-f", fmt], &f)),
        "#[1]POS [2]SAMPLE:[3]DP [4]SAMPLE:[5]DP [6]SAMPLE:[7]DP\n100 B:12\n200 C:20\n300 A:15 B:30\n50 A:25\n"
    );
    assert_eq!(
        ok(&query(&["-i", "QUAL>10", "-H", "-f", fmt], &f)),
        "#[1]POS [2]A:SAMPLE:[3]A:DP [4]B:SAMPLE:[5]B:DP [6]C:SAMPLE:[7]C:DP\n100 A:10 B:12 C:8\n50 A:25 B:9 C:.\n80 A:5 B:6 C:7\n"
    );
    assert_eq!(
        ok(&query(&["-i", "GT=\"het\"", "-s", "B,C", "-f", "%POS[ %SAMPLE:%GT]\n"], &f)),
        "200 C:0/1\n50 B:0/1\n80 B:0/1\n"
    );
    // the same on three threads in small chunks
    let o = mmvt()
        .args(["query", "--quiet", "-j", "3", "--chunk-bytes", "200", "-i", "FMT/DP>10", "-f", fmt])
        .arg(&f)
        .output()
        .unwrap();
    assert_eq!(ok(&o), "100 B:12\n200 C:20\n300 A:15 B:30\n50 A:25\n");
}

#[test]
fn view_filters_before_subsetting_samples() {
    let f = write("expr_view.vcf", FIX);
    let run = |args: &[&str]| mmvt().args(["view", "--quiet", "--no-provenance"]).args(args).arg(&f).output().unwrap();
    let o = run(&["-i", "FMT/DP[1]>10", "-s", "A"]);
    assert!(o.status.success(), "{}", text(&o.stderr));
    assert_eq!(
        body(&o.stdout),
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA
chr1\t100\trs1\tA\tG\t50\tPASS\tDP=30;AF=0.5;S=ab;FL;AC=1;AN=2\tGT:DP:AD\t0/1:10:5,5
chr1\t300\t.\tAT\tA\t.\tPASS\tS=cd;AC=1;AN=2\tGT:DP:AD\t0|1:15:7,8
"
    );
    let o = run(&["-e", "TYPE=\"snp\"", "-G"]);
    assert_eq!(
        body(&o.stdout),
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
chr1\t300\t.\tAT\tA\t.\tPASS\tS=cd
chr2\t50\trs4;rs5\tG\tGTT\t99\t.\tDP=.;FL
chr2\t80\trs6\tT\t<DEL>\t20\tPASS\tAF=.
"
    );
}

#[test]
fn norm_leaves_records_that_fail_as_they_are() {
    let f = write("expr_norm.vcf", FIX);
    let run = |args: &[&str]| mmvt().args(["norm", "--no-provenance"]).args(args).arg(&f).output().unwrap();
    let head = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\n";
    let r100 = "chr1\t100\trs1\tA\tG\t50\tPASS\tDP=30;AF=0.5;S=ab;FL\tGT:DP:AD\t0/1:10:5,5\t0/0:12:12,0\t1/1:8:0,8\n";
    let rest = "chr1\t300\t.\tAT\tA\t.\tPASS\tS=cd\tGT:DP:AD\t0|1:15:7,8\t0|0:30:30,0\t0/0:2:2,0
chr2\t50\trs4;rs5\tG\tGTT\t99\t.\tDP=.;FL\tGT:DP:AD\t1/1:25:0,25\t0/1:9:4,5\t./.:.:.
chr2\t80\trs6\tT\t<DEL>\t20\tPASS\tAF=.\tGT:DP:AD\t0/0:5:5,.\t0/1:6:3,3\t0/0:7:7,0
";
    let o = run(&["-m-", "-i", "POS=200"]);
    assert!(o.status.success(), "{}", text(&o.stderr));
    assert_eq!(
        body(&o.stdout),
        format!(
            "{head}{r100}chr1\t200\trs2\tC\tT\t5\tq10\tDP=8;AF=0.1\tGT:DP:AD\t1/0:3:0,1\t./.:.:.,.\t0/1:20:10,10
chr1\t200\trs2\tC\tG\t5\tq10\tDP=8;AF=0.2\tGT:DP:AD\t0/1:3:0,2\t./.:.:.,.\t0/0:20:10,.
{rest}"
        )
    );
    // bcftools: "Lines total/split/.../skipped: 5/1/0/0/0/0/4"
    assert!(text(&o.stderr).contains("4 left as they are by -i/-e"), "{}", text(&o.stderr));
    let o = run(&["-m-", "-e", "POS=200"]);
    assert_eq!(
        body(&o.stdout),
        format!(
            "{head}{r100}chr1\t200\trs2\tC\tT,G\t5\tq10\tDP=8;AF=0.1,0.2\tGT:DP:AD\t1/2:3:0,1,2\t./.:.:.\t0/1:20:10,10
{rest}"
        )
    );
}

/// A reference and records for norm's other operations, filtered as
/// bcftools filters them: a record that fails is not set from the
/// reference, realigned, split, decomposed or joined, but is still sorted
/// into the buffer (and written at once by `-m +`, before the records held
/// to join).
const NORM_REF: &str = ">chr1\nACGTTTTTGCAGCAGCATTACGGATCCAAGTGTGTGTGACCATG\n";
const NORM_FIX: &str = "##fileformat=VCFv4.2
##FILTER=<ID=PASS,Description=\"All filters passed\">
##contig=<ID=chr1,length=44>
##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB
chr1\t4\t.\tTTTTT\tTTTT\t30\tPASS\tDP=5\tGT\t0/1\t0/0
chr1\t10\t.\tCAGCAG\tCAGCAGCAG\t10\tPASS\tDP=9\tGT\t1/1\t0/1
chr1\t18\t.\tTTA\tGTC\t40\tPASS\tDP=3\tGT\t0/1\t1/1
chr1\t18\t.\tT\tC\t5\tPASS\tDP=7\tGT\t0/1\t0/0
chr1\t30\t.\tGTGTGT\tGTGT,GTGTGTGT\t50\tPASS\tDP=2\tGT\t1/2\t0/1
chr1\t30\t.\tG\tT\t8\tPASS\t.\tGT\t0/0\t0/1
chr1\t38\t.\tC\tG\t9\tPASS\tDP=6\tGT\t0/1\t0/0
";

#[test]
fn norm_filters_in_bcftools_order_with_its_other_operations() {
    let r = write("expr_norm_ops.fa", NORM_REF);
    let f = write("expr_norm_ops.vcf", NORM_FIX);
    let rs = r.to_str().unwrap();
    // each expected output is bcftools 1.25's, and its "skipped" count
    let cases: [(&[&str], &str, u32); 5] = [
        (
            &["-f", rs, "-a", "-e", "QUAL<20"],
            "chr1\t3\t.\tGT\tG\t30\tPASS\tDP=5\tGT\t0/1\t0/0
chr1\t10\t.\tCAGCAG\tCAGCAGCAG\t10\tPASS\tDP=9\tGT\t1/1\t0/1
chr1\t18\t.\tT\tG\t40\tPASS\tDP=3\tGT\t0/1\t1/1
chr1\t18\t.\tT\tC\t5\tPASS\tDP=7\tGT\t0/1\t0/0
chr1\t20\t.\tA\tC\t40\tPASS\tDP=3\tGT\t0/1\t1/1
chr1\t29\t.\tA\tAGT,*\t50\tPASS\tDP=2\tGT\t2/1\t0/2
chr1\t29\t.\tAGT\tA,*\t50\tPASS\tDP=2\tGT\t1/2\t0/1
chr1\t30\t.\tG\tT\t8\tPASS\t.\tGT\t0/0\t0/1
chr1\t38\t.\tC\tG\t9\tPASS\tDP=6\tGT\t0/1\t0/0
",
            4,
        ),
        (
            &["-m+any", "-e", "DP=9"],
            "chr1\t10\t.\tCAGCAG\tCAGCAGCAG\t10\tPASS\tDP=9\tGT\t1/1\t0/1
chr1\t4\t.\tTTTTT\tTTTT\t30\tPASS\tDP=5\tGT\t0/1\t0/0
chr1\t18\t.\tTTA\tGTC,CTA\t40\tPASS\tDP=3\tGT\t2/1\t1/1
chr1\t30\t.\tGTGTGT\tGTGT,GTGTGTGT,TTGTGT\t50\tPASS\tDP=2\tGT\t1/2\t3/1
chr1\t38\t.\tC\tG\t9\tPASS\tDP=6\tGT\t0/1\t0/0
",
            1,
        ),
        (
            &["-f", rs, "-S", "lex", "-m-", "-i", "QUAL>20"],
            "chr1\t3\t.\tGT\tG\t30\tPASS\tDP=5\tGT\t0/1\t0/0
chr1\t10\t.\tCAGCAG\tCAGCAGCAG\t10\tPASS\tDP=9\tGT\t1/1\t0/1
chr1\t18\t.\tT\tC\t5\tPASS\tDP=7\tGT\t0/1\t0/0
chr1\t18\t.\tTTA\tGTC\t40\tPASS\tDP=3\tGT\t0/1\t1/1
chr1\t29\t.\tA\tAGT\t50\tPASS\tDP=2\tGT\t0/1\t0/0
chr1\t29\t.\tAGT\tA\t50\tPASS\tDP=2\tGT\t1/0\t0/1
chr1\t30\t.\tG\tT\t8\tPASS\t.\tGT\t0/0\t0/1
chr1\t38\t.\tC\tG\t9\tPASS\tDP=6\tGT\t0/1\t0/0
",
            4,
        ),
        (
            // -c s and the REF check only on records that pass
            &["-f", rs, "-c", "ws", "-N3", "-i", "DP>4"],
            "chr1\t4\t.\tTTTTT\tTTTT\t30\tPASS\tDP=5\tGT\t0/1\t0/0
chr1\t10\t.\tCAGCAG\tCAGCAGCAG\t10\tPASS\tDP=9\tGT\t1/1\t0/1
chr1\t18\t.\tTTA\tGTC\t40\tPASS\tDP=3\tGT\t0/1\t1/1
chr1\t18\t.\tT\tC\t5\tPASS\tDP=7\tGT\t0/1\t0/0
chr1\t30\t.\tGTGTGT\tGTGT,GTGTGTGT\t50\tPASS\tDP=2\tGT\t1/2\t0/1
chr1\t30\t.\tG\tT\t8\tPASS\t.\tGT\t0/0\t0/1
chr1\t38\t.\tG\tC\t9\tPASS\tDP=6\tGT\t1/0\t1/1
",
            3,
        ),
        (
            // targets first: only the records in them are tested
            &["-f", rs, "-t", "chr1:5-30", "-m-", "-i", "QUAL>20"],
            "chr1\t10\t.\tCAGCAG\tCAGCAGCAG\t10\tPASS\tDP=9\tGT\t1/1\t0/1
chr1\t18\t.\tTTA\tGTC\t40\tPASS\tDP=3\tGT\t0/1\t1/1
chr1\t18\t.\tT\tC\t5\tPASS\tDP=7\tGT\t0/1\t0/0
chr1\t29\t.\tAGT\tA\t50\tPASS\tDP=2\tGT\t1/0\t0/1
chr1\t29\t.\tA\tAGT\t50\tPASS\tDP=2\tGT\t0/1\t0/0
chr1\t30\t.\tG\tT\t8\tPASS\t.\tGT\t0/0\t0/1
",
            3,
        ),
    ];
    let head = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\n";
    for (args, want, skipped) in cases {
        for j in ["1", "3"] {
            let o = mmvt().args(["norm", "--no-provenance", "-j", j, "--chunk-bytes", "100"]).args(args).arg(&f).output().unwrap();
            assert!(o.status.success(), "{args:?}: {}", text(&o.stderr));
            assert_eq!(body(&o.stdout), format!("{head}{want}"), "{args:?} -j {j}");
            let e = text(&o.stderr);
            assert!(e.contains(&format!("{skipped} left as they are by -i/-e")), "{args:?}: {e}");
        }
    }
}

/// BCF-59: bcftools 1.25 compiles norm's -i/-e after adding the
/// --old-rec-tag line to the header but before it syncs the header (only
/// -a syncs it first), and crashes when the expression names that tag;
/// mmvt reads the tag as a String, as bcftools does when -a is given or
/// the input declares it.
#[test]
fn bcf_59_old_rec_tag_named_in_the_filter() {
    let r = write("bcf59.fa", NORM_REF);
    let f = write("bcf59.vcf", &NORM_FIX.replace("\tDP=6\t", "\tDP=6;OR=x\t"));
    let o = mmvt()
        .args(["norm", "--no-provenance", "-f", r.to_str().unwrap(), "--old-rec-tag", "OR", "-e", "OR=\"x\""])
        .arg(&f)
        .output()
        .unwrap();
    // bcftools 1.25's, with INFO/OR declared in the input (it crashes without)
    let want = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB
chr1\t3\t.\tGT\tG\t30\tPASS\tDP=5;OR=chr1|4|TTTTT|TTTT\tGT\t0/1\t0/0
chr1\t8\t.\tT\tTGCA\t10\tPASS\tDP=9;OR=chr1|10|CAGCAG|CAGCAGCAG\tGT\t1/1\t0/1
chr1\t18\t.\tTTA\tGTC\t40\tPASS\tDP=3\tGT\t0/1\t1/1
chr1\t18\t.\tT\tC\t5\tPASS\tDP=7\tGT\t0/1\t0/0
chr1\t29\t.\tAGT\tA,AGTGT\t50\tPASS\tDP=2;OR=chr1|30|GTGTGT|GTGT,GTGTGTGT\tGT\t1/2\t0/1
chr1\t30\t.\tG\tT\t8\tPASS\t.\tGT\t0/0\t0/1
chr1\t38\t.\tC\tG\t9\tPASS\tDP=6;OR=x\tGT\t0/1\t0/0
";
    // (the record at 38 fails, so its REF, unlike the reference's, is not checked)
    assert_eq!(body(&ok(&o).into_bytes()), want);
}

#[test]
fn query_filters_on_several_files_regions_and_targets() {
    let f = write("expr_multi.vcf", FIX);
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR"));
    let a = dir.join("expr_multi_a.vcf.gz");
    let b = dir.join("expr_multi_b.bcf");
    for (out, ty, more) in [(&a, "-Oz", &[][..]), (&b, "-Ob", &["-e", "POS=200"][..])] {
        let o = mmvt().args(["view", "--quiet", "--no-provenance", ty, "-W", "-o"]).arg(out).args(more).arg(&f).output().unwrap();
        assert!(o.status.success(), "{}", text(&o.stderr));
    }
    let list = write("expr_multi_list.txt", &format!("{}\n{}\n", a.display(), b.display()));
    let (a, b, list) = (a.to_str().unwrap(), b.to_str().unwrap(), list.to_str().unwrap());
    // bcftools 1.25's outputs
    let cases: [(&[&str], &str); 5] = [
        (&["-i", "GT=\"het\"", "-f", "%CHROM:%POS[ %SAMPLE]\n", a, b], "chr1:100 A\nchr1:200 A C\nchr1:300 A\nchr2:50 B\nchr2:80 B\n"),
        (&["-r", "chr1:150-400,chr2", "-e", "QUAL<10", "-f", "%CHROM:%POS %QUAL\n", b, a], "chr1:300 .\nchr2:50 99\nchr2:80 20\n"),
        (&["-t", "chr1", "-i", "FMT/DP>9", "-f", "%POS[ %SAMPLE=%DP]\n", a], "100 A=10 B=12\n200 C=20\n300 A=15 B=30\n"),
        (&["-v", list, "-e", "INFO/DP>10", "-f", "%CHROM:%POS\n"], "chr1:200\nchr1:300\nchr2:50\nchr2:80\nchr1:300\nchr2:50\nchr2:80\n"),
        (&["-v", list, "-i", "N_PASS(GT=\"alt\")>1", "-f", "%POS %N_PASS(GT=\"het\")\n", b], "100 1\n200 2\n50 1\n100 1\n50 1\n"),
    ];
    for (args, want) in cases {
        for j in ["1", "3"] {
            let o = mmvt().args(["query", "--quiet", "-j", j]).args(args).output().unwrap();
            assert_eq!(ok(&o), want, "{args:?} -j {j}");
        }
    }
}

#[test]
fn library_filter_reports_what_it_reads() {
    use mmvt::bcf::BcfHeader;
    use mmvt::expr::Filter;
    let hdr = BcfHeader::parse(FIX.split("chr1\t100").next().unwrap().as_bytes()).unwrap();
    // filter.c's max_unpack: BCF_UN_STR always, FLT 2, INFO 4, FMT 8
    for (e, unpack, fmt) in [
        ("QUAL>10", 1, false),
        ("FILTER=\"PASS\"", 3, false),
        ("INFO/DP>3", 5, false),
        ("FL", 5, false),
        ("FMT/DP>3", 9, true),
        ("GT=\"het\" && FILTER=\"q10\" && S=\"x\"", 15, true),
        // the header's INFO/AF, then MAF on the fly, which reads genotypes
        // when the header lacks INFO/AC and AN
        ("AF>0.1", 5, false),
        ("MAF>0.1", 9, true),
    ] {
        let f = Filter::new(&hdr, e).unwrap();
        assert_eq!((f.max_unpack(), f.reads_format()), (unpack, fmt), "{e}");
    }
}

// ---- bcftools bugs (notes/bcftools_repros.md) ----

const SITES: &str = "##fileformat=VCFv4.3
##contig=<ID=chr1,length=1000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
chr1\t10\trs1\tA\tG\t.\tPASS\t.
chr1\t20\trs2\tC\tT\t.\tPASS\t.
";

/// BCF-50, copied: `ID!~"x"` is not negated in filter.c, so it selects
/// what `ID~"x"` selects.
#[test]
fn bcf_50_id_not_like_selects_as_like() {
    let f = write("bcf50.vcf", SITES);
    assert_eq!(ok(&query(&["-i", "ID~\"rs1\"", "-f", "%ID\n"], &f)), "rs1\n");
    assert_eq!(ok(&query(&["-i", "ID!~\"rs1\"", "-f", "%ID\n"], &f)), "rs1\n");
    assert_eq!(ok(&query(&["-i", "REF!~\"A\"", "-f", "%ID\n"], &f)), "rs2\n");
}

/// BCF-51, not copied: a FORMAT field absent from the record has no
/// values (bcftools uses the last record's).
#[test]
fn bcf_51_absent_format_field_has_no_values() {
    let f = write(
        "bcf51.vcf",
        "##fileformat=VCFv4.3
##contig=<ID=chr1,length=1000>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2
chr1\t10\t.\tA\tG\t.\tPASS\t.\tGT:AD\t0/1:5,7\t0/0:9,0
chr1\t20\t.\tC\tT\t.\tPASS\t.\tGT\t0/1\t1/1
",
    );
    assert_eq!(
        ok(&query(&["-f", "%POS [%AD ] %COUNT(FMT/AD) [ %SMPL_MAX(FMT/AD)]\n"], &f)),
        "10 5,7 9,0  4  7 9\n20 . .  0  nan nan\n"
    );
    assert_eq!(ok(&query(&["-i", "SMPL_MAX(FMT/AD)>6", "-f", "%POS\n"], &f)), "10\n");
}

/// BCF-52, not copied: `TAG=@file` with the INFO tag absent compares no
/// string (bcftools uses the last record's, or crashes).
#[test]
fn bcf_52_absent_info_string_is_not_looked_up() {
    let f = write(
        "bcf52.vcf",
        "##fileformat=VCFv4.3
##contig=<ID=chr1,length=1000>
##INFO=<ID=S,Number=1,Type=String,Description=\"One string\">
##INFO=<ID=L,Number=.,Type=String,Description=\"A list\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
chr1\t10\t.\tA\tG\t.\tPASS\tS=x
chr1\t20\t.\tC\tT\t.\tPASS\t.
chr1\t30\t.\tG\tA\t.\tPASS\tL=x,y
",
    );
    let list = write("bcf52.txt", "x\n");
    let at = format!("S=@{}", list.display());
    assert_eq!(ok(&query(&["-i", &at, "-f", "%POS %S\n"], &f)), "10 x\n");
    let at = format!("L=@{}", list.display());
    assert_eq!(ok(&query(&["-i", &at, "-f", "%POS %L\n"], &f)), "30 x,y\n");
}

/// BCF-53, an error: bcftools crashes on `%N_PASS` of an expression that
/// reads no FORMAT field.
#[test]
fn bcf_53_npass_without_format_is_an_error() {
    let f = write(
        "bcf53.vcf",
        "##fileformat=VCFv4.3
##contig=<ID=chr1,length=1000>
##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1
chr1\t10\t.\tA\tG\t.\tPASS\tDP=5\tGT\t0/1
",
    );
    assert_eq!(ok(&query(&["-f", "%POS %N_PASS(GT=\"het\")\n"], &f)), "10 1\n");
    let o = query(&["-f", "%POS %N_PASS(INFO/DP>3)\n"], &f);
    assert_eq!(o.status.code(), Some(1));
    assert!(text(&o.stderr).contains("needs an expression on FORMAT fields"), "{}", text(&o.stderr));
}

/// BCF-54, an error: AC, AN, AF, MAC and MAF on a record with neither
/// INFO/AC and AN nor samples (bcftools: SIGFPE).
#[test]
fn bcf_54_allele_counts_without_samples_are_an_error() {
    let f = write("bcf54.vcf", SITES);
    for e in ["AF>0.1", "AC>0", "MAF>0", "MAC>0", "AN>0"] {
        let o = mmvt().args(["view", "--quiet", "-i", e]).arg(&f).output().unwrap();
        assert_eq!(o.status.code(), Some(1), "{e}");
        assert!(text(&o.stderr).contains("chr1:10"), "{e}: {}", text(&o.stderr));
    }
}

/// BCF-55, an error: comparing two per-sample strings (bcftools fails an
/// assertion).
#[test]
fn bcf_55_two_per_sample_strings_are_an_error() {
    let f = write(
        "bcf55.vcf",
        "##fileformat=VCFv4.3
##contig=<ID=chr1,length=1000>
##FORMAT=<ID=A,Number=1,Type=String,Description=\"a\">
##FORMAT=<ID=B,Number=1,Type=String,Description=\"b\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1
chr1\t10\t.\tA\tG\t.\tPASS\t.\tA:B\tx:x
",
    );
    let o = mmvt().args(["view", "--quiet", "-i", "FMT/A=FMT/B"]).arg(&f).output().unwrap();
    assert_eq!(o.status.code(), Some(1));
    assert!(text(&o.stderr).contains("two per-sample strings"), "{}", text(&o.stderr));
}

/// Per-sample operands with different numbers of values in a record stop
/// bcftools with its message; mmvt stops there too.
#[test]
fn per_sample_value_counts_must_agree() {
    let f = write(
        "expr_nval.vcf",
        "##fileformat=VCFv4.3
##contig=<ID=chr1,length=1000>
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"d\">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"a\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1
chr1\t10\t.\tA\tG\t.\tPASS\t.\tDP:AD\t3:1,2
",
    );
    let o = mmvt().args(["view", "--quiet", "-i", "FMT/AD<=FMT/DP"]).arg(&f).output().unwrap();
    assert_eq!(o.status.code(), Some(1));
    assert!(
        text(&o.stderr).contains("Incompatible number of per-sample values in comparison: 2 vs 1"),
        "{}",
        text(&o.stderr)
    );
}

/// BCF-56, an error: a negative index (bcftools crashes compiling it).
#[test]
fn bcf_56_negative_index_is_an_error() {
    let f = write(
        "bcf56.vcf",
        "##fileformat=VCFv4.3
##contig=<ID=chr1,length=1000>
##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele frequency\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
chr1\t10\t.\tA\tG,T\t.\tPASS\tAF=0.1,0.2
",
    );
    assert_eq!(ok(&query(&["-i", "AF[1]>0.15", "-f", "%POS\n"], &f)), "10\n");
    let o = query(&["-i", "AF[-1]>0.15", "-f", "%POS\n"], &f);
    assert_eq!(o.status.code(), Some(1));
    assert!(text(&o.stderr).contains("negative indexes are not supported"), "{}", text(&o.stderr));
}

const TWO: &str = "##fileformat=VCFv4.3
##contig=<ID=chr1,length=1000>
##INFO=<ID=DP,Number=1,Type=Integer,Description=\"d\">
##INFO=<ID=AF,Number=A,Type=Float,Description=\"f\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"d\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"q\">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"a\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB
";

fn fails_with(args: &[&str], file: &Path, msg: &str) {
    let o = mmvt().arg("--quiet").args(args).arg(file).output().unwrap();
    assert_eq!(o.status.code(), Some(1), "{}", text(&o.stdout));
    assert!(text(&o.stderr).contains(msg), "{}", text(&o.stderr));
}

/// bcftools computes these from values it has not set for the samples a
/// subscript leaves out: errors in mmvt.
#[test]
fn values_bcftools_has_not_set_are_errors() {
    let f = write(
        "expr_unset.vcf",
        &format!(
            "{TWO}chr1\t10\t.\tA\tG,T\t.\tPASS\tAF=0.1,0.2\tGT:DP:GQ:AD\t0/2:3:7:1,9\t0/1:4:8:3,4\n\
             chr1\t20\t.\tA\tG,T\t.\tPASS\tAF=0.1,0.2\tGT:DP:GQ:AD\t0/1:3:7:1,2\t0/2:4:8:3,4\n"
        ),
    );
    fails_with(
        &["view", "-i", "FMT/DP[0]*FMT/DP[1]>3"],
        &f,
        "arithmetic between FORMAT values of different samples (different sample subscripts) is not supported",
    );
    fails_with(&["view", "-i", "FMT/DP[0]!=INFO/DP*FMT/GQ"], &f, "with an empty per-sample value is not supported");
    // binom() of a genotype's allele past the sample's values reads the next
    // sample's (copied: at 10, A's binom(1,3)), and past the last sample's,
    // memory bcftools has not set
    fails_with(
        &["query", "-f", "%POS [%SAMPLE ]\n", "-i", "binom(FMT/AD)>=0.5"],
        &f,
        "binom(): sample B's genotype names allele 2, beyond the values of AD",
    );
    // with every sample, or the same ones, they are computed
    assert_eq!(ok(&query(&["-i", "FMT/DP[0]*FMT/GQ[0]>20", "-f", "%POS [%SAMPLE ]\n"], &f)), "10 A \n20 A \n");
    assert_eq!(ok(&query(&["-i", "FMT/DP*FMT/GQ>30", "-f", "%POS [%SAMPLE ]\n"], &f)), "10 B \n20 B \n");
    let g = write(
        "expr_binom.vcf",
        &format!("{TWO}chr1\t10\t.\tA\tG,T\t.\tPASS\tAF=0.1,0.2\tGT:DP:GQ:AD\t0/2:3:7:1,9\t0/1:4:8:3,4\n"),
    );
    assert_eq!(ok(&query(&["-i", "binom(FMT/AD)>=0.5", "-f", "%POS [%SAMPLE ]\n"], &g)), "10 A B \n");
}

/// BCF-57: bcftools makes N_MISSING and F_MISSING site values at the first
/// record with GT, and a value computed from a FORMAT field per-sample at
/// the first record where it has values, and keeps both so from then on.
/// mmvt refuses the first at a record without GT. query copies the second
/// (its records go through one state in order until the samples settle);
/// view and norm treat the value throughout as bcftools does once it has
/// had values.
#[test]
fn bcf_57_per_sample_state_set_at_first_values() {
    let f = write(
        "bcf57a.vcf",
        &format!(
            "{TWO}chr1\t10\t.\tA\tC\t.\t.\tAF=0.5\tDP\t3\t4\n\
             chr1\t20\t.\tA\tC\t.\t.\tAF=0.5\tGT:DP\t0/1:3\t0/0:4\n"
        ),
    );
    fails_with(&["query", "-f", "%POS\n", "-i", "N_MISSING=0"], &f, "N_MISSING at a record without FORMAT/GT is not supported");
    let g = write(
        "bcf57b.vcf",
        &format!(
            "{TWO}chr1\t10\t.\tA\tC,G\t.\t.\tAF=.,0.5\tDP\t3\t4\n\
             chr1\t20\t.\tA\tC,G\t.\t.\tDP=2;AF=.,0.5\tDP\t3\t4\n\
             chr1\t30\t.\tA\tC,G\t.\t.\tAF=.,0.5\tDP\t3\t4\n"
        ),
    );
    // INFO/DP*FMT/DP has had no values at 10, so bcftools compares it as a
    // site value there, and 10 passes; 30, with the same values, does not
    let e = "INFO/DP*FMT/DP!=AF";
    let fmt = "%POS [%SAMPLE ]\n";
    assert_eq!(ok(&query(&["-i", e, "-f", fmt], &g)), "10 A B \n20 A B \n");
    assert_eq!(ok(&query(&["-j", "3", "--chunk-bytes", "100", "-i", e, "-f", fmt], &g)), "10 A B \n20 A B \n");
    assert_eq!(ok(&query(&["-e", e, "-f", fmt], &g)), "30 A B \n");
    // the first record -t keeps is the first the filter sees
    assert_eq!(ok(&query(&["-t", "chr1:25-40", "-i", e, "-f", fmt], &g)), "30 A B \n");
    assert_eq!(ok(&query(&["-t", "chr1:15-40", "-i", e, "-f", fmt], &g)), "20 A B \n");
    // view keeps the samples bcftools works out at the first record with
    // values from the start (bcftools 1.25 prints 10 as well)
    let o = mmvt().args(["view", "--quiet", "--no-provenance", "-i", e]).arg(&g).output().unwrap();
    let pos: Vec<String> = ok(&o).lines().filter(|l| !l.starts_with('#')).map(|l| l.split('\t').nth(1).unwrap().to_string()).collect();
    assert_eq!(pos, ["20"]);
}

/// BCF-54 through query: a format with no FORMAT field makes htslib read a
/// VCF record without its samples (vcfquery.c's max_unpack), so AC, AN,
/// AF, MAC and MAF have no genotypes to count where INFO/AC or INFO/AN is
/// absent, and bcftools 1.25 dies of SIGFPE; mmvt stops with an error. A
/// format with a FORMAT field reads the genotypes.
#[test]
fn bcf_54_query_without_format_fields_reads_no_genotypes() {
    let f = write(
        "bcf54q.vcf",
        "##fileformat=VCFv4.2
##contig=<ID=1>
##INFO=<ID=AC,Number=A,Type=Integer,Description=\"c\">
##INFO=<ID=AN,Number=1,Type=Integer,Description=\"n\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB
1\t10\t.\tA\tC\t.\t.\tAC=1;AN=4\tGT\t0/1\t0/0
1\t20\t.\tA\tC\t.\t.\t.\tGT\t0/1\t1/1
",
    );
    let o = query(&["-i", "MAF>0.1", "-f", "%POS\n"], &f);
    assert_eq!(o.status.code(), Some(1));
    assert_eq!(text(&o.stdout), "10\n");
    assert!(text(&o.stderr).contains("bcftools 1.25 crashes here"), "{}", text(&o.stderr));
    assert_eq!(ok(&query(&["-i", "MAF>0.1", "-f", "%POS [%GT]\n"], &f)), "10 0/10/0\n20 0/11/1\n");
}

/// BCF-58: a filter that does not see every record gets each record's own
/// AC/AN/AF/MAC/MAF, with a warning (bcftools 1.25 can reuse an earlier
/// record's).
#[test]
fn bcf_58_allele_counts_are_each_records_own() {
    let f = write(
        "bcf58.vcf",
        "##fileformat=VCFv4.2
##contig=<ID=1>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"x\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB
1\t10\t.\tA\tC\t.\t.\t.\tGT\t1/1\t0/1
1\t20\t.\tA\tCT\t.\t.\t.\tGT\t0/0\t0/0
1\t30\t.\tA\tCT\t.\t.\t.\tGT\t0/0\t0/0
1\t40\t.\tA\tC\t.\t.\t.\tGT\t0/0\t0/0
1\t50\t.\tA\tC\t.\t.\t.\tGT\t0/0\t0/0
",
    );
    // bcftools 1.25 prints 40 as well, with the counts of 10
    let o = mmvt().args(["view", "--no-provenance", "-v", "snps", "-i", "MAF>0.1"]).arg(&f).output();
    let o = o.unwrap();
    let w = text(&o.stderr);
    assert!(w.contains("AC, AN, AF, MAC or MAF of an earlier record"), "{w}");
    let pos: Vec<String> = ok(&o).lines().filter(|l| !l.starts_with('#')).map(|l| l.split('\t').nth(1).unwrap().to_string()).collect();
    assert_eq!(pos, ["10"]);
    // and bcftools 1.25 prints "40 2" here
    let o = mmvt().args(["query", "-i", "POS=10||POS=40", "-f", "%POS %N_PASS(AC>0)\n"]).arg(&f).output().unwrap();
    assert!(text(&o.stderr).contains("of an earlier record"), "{}", text(&o.stderr));
    assert_eq!(ok(&o), "10 2\n40 0\n");
    // no warning when the filter sees every record
    let o = mmvt().args(["view", "--no-provenance", "-i", "MAF>0.1"]).arg(&f).output().unwrap();
    assert!(!text(&o.stderr).contains("earlier record"), "{}", text(&o.stderr));
}
