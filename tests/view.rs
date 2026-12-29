//! `mmvt view`'s subsetting and filtering options against bcftools view
//! 1.25: outputs checked with bcftools 1.25 (`view --no-version`) on the
//! fixture below, and the bcftools bugs mmvt does not copy (BCF-08,
//! BCF-09 in notes/bcftools_repros.md; docs/divergences.md).
#![cfg(feature = "cli")]

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

fn mmvt() -> Command {
    let mut c = Command::new(env!("CARGO_BIN_EXE_mmvt"));
    c.env_remove("MM_NO_PROVENANCE").env_remove("MM_LOG").env("MM_PROGRESS", "never");
    c
}

fn tmp(name: &str) -> PathBuf {
    Path::new(env!("CARGO_TARGET_TMPDIR")).join(name)
}

fn text(b: &[u8]) -> String {
    String::from_utf8_lossy(b).into_owned()
}

/// The output without its `##` lines.
fn body(b: &[u8]) -> String {
    text(b).lines().filter(|l| !l.starts_with("##")).map(|l| format!("{l}\n")).collect()
}

fn run(args: &[&str], file: &Path) -> Output {
    mmvt().args(["view", "--quiet", "--no-provenance"]).args(args).arg(file).output().unwrap()
}

fn write(name: &str, content: &str) -> PathBuf {
    let p = tmp(name);
    std::fs::write(&p, content).unwrap();
    p
}

const FIXTURE: &str = "##fileformat=VCFv4.2
##FILTER=<ID=q10,Description=\"Quality below 10\">
##contig=<ID=chr1,length=1000>
##contig=<ID=chr2,length=1000>
##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">
##INFO=<ID=AF,Number=A,Type=Float,Description=\"Frequency\">
##INFO=<ID=AC,Number=A,Type=Integer,Description=\"Allele count\">
##INFO=<ID=AN,Number=1,Type=Integer,Description=\"Allele number\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Depths\">
##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"Likelihoods\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC
chr1\t10\t.\tA\tC,G\t50\tPASS\tDP=9;AF=0.5,0.1;AC=3,1;AN=6\tGT:AD:PL\t0/1:3,2,0:10,0,20,30,40,50\t1/2:0,2,1:9,8,7,6,5,4\t0|1:4,1,0:1,2,3,4,5,6
chr1\t20\trs1\tAT\tA\t30\tq10\tDP=5\tGT:AD:PL\t0/0:5,0:0,10,20\t./.:.:.\t1|1:0,4:30,10,0
chr1\t30\t.\tG\t.\t.\t.\t.\tGT\t0/0\t0/0\t0
chr1\t40\trs2\tC\tT\t20\tPASS\tAC=1;AN=6\tGT:AD\t0/1:2,2\t0/0:3,0\t0/0:6,0
chr2\t5\t.\tGTA\tG,GTAA,CTA\t.\tPASS\t.\tGT\t0/1\t2|3\t1/1
chr2\t50\t.\tA\t<*>\t.\t.\t.\tGT\t0/0\t0/0\t./.
";

/// (options, bcftools 1.25 `view --no-version` output without the ## lines)
const CASES: &[(&str, &str)] = &[
    ("-s C,A", "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tC\tA\nchr1\t10\t.\tA\tC,G\t50\tPASS\tDP=9;AF=0.5,0.1;AC=2,0;AN=4\tGT:AD:PL\t0|1:4,1,0:1,2,3,4,5,6\t0/1:3,2,0:10,0,20,30,40,50\nchr1\t20\trs1\tAT\tA\t30\tq10\tDP=5;AC=2;AN=4\tGT:AD:PL\t1|1:0,4:30,10,0\t0/0:5,0:0,10,20\nchr1\t30\t.\tG\t.\t.\t.\tAN=3\tGT\t0\t0/0\nchr1\t40\trs2\tC\tT\t20\tPASS\tAC=1;AN=4\tGT:AD\t0/0:6,0\t0/1:2,2\nchr2\t5\t.\tGTA\tG,GTAA,CTA\t.\tPASS\tAC=3,0,0;AN=4\tGT\t1/1\t0/1\nchr2\t50\t.\tA\t<*>\t.\t.\tAC=0;AN=2\tGT\t./.\t0/0\n"),
    ("-s ^B", "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tC\nchr1\t10\t.\tA\tC,G\t50\tPASS\tDP=9;AF=0.5,0.1;AC=2,0;AN=4\tGT:AD:PL\t0/1:3,2,0:10,0,20,30,40,50\t0|1:4,1,0:1,2,3,4,5,6\nchr1\t20\trs1\tAT\tA\t30\tq10\tDP=5;AC=2;AN=4\tGT:AD:PL\t0/0:5,0:0,10,20\t1|1:0,4:30,10,0\nchr1\t30\t.\tG\t.\t.\t.\tAN=3\tGT\t0/0\t0\nchr1\t40\trs2\tC\tT\t20\tPASS\tAC=1;AN=4\tGT:AD\t0/1:2,2\t0/0:6,0\nchr2\t5\t.\tGTA\tG,GTAA,CTA\t.\tPASS\tAC=3,0,0;AN=4\tGT\t0/1\t1/1\nchr2\t50\t.\tA\t<*>\t.\t.\tAC=0;AN=2\tGT\t0/0\t./.\n"),
    ("-G", "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t10\t.\tA\tC,G\t50\tPASS\tDP=9;AF=0.5,0.1;AC=3,1;AN=6\nchr1\t20\trs1\tAT\tA\t30\tq10\tDP=5\nchr1\t30\t.\tG\t.\t.\t.\t.\nchr1\t40\trs2\tC\tT\t20\tPASS\tAC=1;AN=6\nchr2\t5\t.\tGTA\tG,GTAA,CTA\t.\tPASS\t.\nchr2\t50\t.\tA\t<*>\t.\t.\t.\n"),
    ("-s B -a", "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tB\nchr1\t10\t.\tA\tC,G\t50\tPASS\tDP=9;AF=0.5,0.1;AC=1,1;AN=2\tGT:AD:PL\t1/2:0,2,1:9,8,7,6,5,4\nchr1\t20\trs1\tAT\t.\t30\tq10\tDP=5;AN=0\tGT:AD:PL\t./.:.:.\nchr1\t30\t.\tG\t.\t.\t.\tAN=2\tGT\t0/0\nchr1\t40\trs2\tC\t.\t20\tPASS\tAN=2\tGT:AD\t0/0:3\nchr2\t5\t.\tGTA\tGTAA,CTA\t.\tPASS\tAC=1,1;AN=2\tGT\t1|2\nchr2\t50\t.\tA\t.\t.\t.\tAN=2\tGT\t0/0\n"),
    ("-c 1", "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\nchr1\t10\t.\tA\tC,G\t50\tPASS\tDP=9;AF=0.5,0.1;AC=3,1;AN=6\tGT:AD:PL\t0/1:3,2,0:10,0,20,30,40,50\t1/2:0,2,1:9,8,7,6,5,4\t0|1:4,1,0:1,2,3,4,5,6\nchr1\t20\trs1\tAT\tA\t30\tq10\tDP=5;AC=2;AN=4\tGT:AD:PL\t0/0:5,0:0,10,20\t./.:.:.\t1|1:0,4:30,10,0\nchr1\t40\trs2\tC\tT\t20\tPASS\tAC=1;AN=6\tGT:AD\t0/1:2,2\t0/0:3,0\t0/0:6,0\nchr2\t5\t.\tGTA\tG,GTAA,CTA\t.\tPASS\tAC=3,1,1;AN=6\tGT\t0/1\t2|3\t1/1\n"),
    ("-v snps", "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\nchr1\t10\t.\tA\tC,G\t50\tPASS\tDP=9;AF=0.5,0.1;AC=3,1;AN=6\tGT:AD:PL\t0/1:3,2,0:10,0,20,30,40,50\t1/2:0,2,1:9,8,7,6,5,4\t0|1:4,1,0:1,2,3,4,5,6\nchr1\t40\trs2\tC\tT\t20\tPASS\tAC=1;AN=6\tGT:AD\t0/1:2,2\t0/0:3,0\t0/0:6,0\nchr2\t5\t.\tGTA\tG,GTAA,CTA\t.\tPASS\t.\tGT\t0/1\t2|3\t1/1\n"),
    ("-V indels -m2 -M2", "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\nchr1\t40\trs2\tC\tT\t20\tPASS\tAC=1;AN=6\tGT:AD\t0/1:2,2\t0/0:3,0\t0/0:6,0\nchr2\t50\t.\tA\t<*>\t.\t.\t.\tGT\t0/0\t0/0\t./.\n"),
    ("-c 1:minor", "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\nchr1\t10\t.\tA\tC,G\t50\tPASS\tDP=9;AF=0.5,0.1;AC=3,1;AN=6\tGT:AD:PL\t0/1:3,2,0:10,0,20,30,40,50\t1/2:0,2,1:9,8,7,6,5,4\t0|1:4,1,0:1,2,3,4,5,6\nchr1\t20\trs1\tAT\tA\t30\tq10\tDP=5;AC=2;AN=4\tGT:AD:PL\t0/0:5,0:0,10,20\t./.:.:.\t1|1:0,4:30,10,0\nchr1\t30\t.\tG\t.\t.\t.\tAN=5\tGT\t0/0\t0/0\t0\nchr1\t40\trs2\tC\tT\t20\tPASS\tAC=1;AN=6\tGT:AD\t0/1:2,2\t0/0:3,0\t0/0:6,0\nchr2\t5\t.\tGTA\tG,GTAA,CTA\t.\tPASS\tAC=3,1,1;AN=6\tGT\t0/1\t2|3\t1/1\n"),
    ("-q 0.5:major", "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\nchr1\t10\t.\tA\tC,G\t50\tPASS\tDP=9;AF=0.5,0.1;AC=3,1;AN=6\tGT:AD:PL\t0/1:3,2,0:10,0,20,30,40,50\t1/2:0,2,1:9,8,7,6,5,4\t0|1:4,1,0:1,2,3,4,5,6\nchr1\t20\trs1\tAT\tA\t30\tq10\tDP=5;AC=2;AN=4\tGT:AD:PL\t0/0:5,0:0,10,20\t./.:.:.\t1|1:0,4:30,10,0\nchr1\t30\t.\tG\t.\t.\t.\tAN=5\tGT\t0/0\t0/0\t0\nchr1\t40\trs2\tC\tT\t20\tPASS\tAC=1;AN=6\tGT:AD\t0/1:2,2\t0/0:3,0\t0/0:6,0\nchr2\t5\t.\tGTA\tG,GTAA,CTA\t.\tPASS\tAC=3,1,1;AN=6\tGT\t0/1\t2|3\t1/1\nchr2\t50\t.\tA\t<*>\t.\t.\tAC=0;AN=4\tGT\t0/0\t0/0\t./.\n"),
    ("-k", "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\nchr1\t20\trs1\tAT\tA\t30\tq10\tDP=5\tGT:AD:PL\t0/0:5,0:0,10,20\t./.:.:.\t1|1:0,4:30,10,0\nchr1\t40\trs2\tC\tT\t20\tPASS\tAC=1;AN=6\tGT:AD\t0/1:2,2\t0/0:3,0\t0/0:6,0\n"),
    ("-n", "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\nchr1\t10\t.\tA\tC,G\t50\tPASS\tDP=9;AF=0.5,0.1;AC=3,1;AN=6\tGT:AD:PL\t0/1:3,2,0:10,0,20,30,40,50\t1/2:0,2,1:9,8,7,6,5,4\t0|1:4,1,0:1,2,3,4,5,6\nchr1\t30\t.\tG\t.\t.\t.\t.\tGT\t0/0\t0/0\t0\nchr2\t5\t.\tGTA\tG,GTAA,CTA\t.\tPASS\t.\tGT\t0/1\t2|3\t1/1\nchr2\t50\t.\tA\t<*>\t.\t.\t.\tGT\t0/0\t0/0\t./.\n"),
    ("-P", "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\nchr1\t10\t.\tA\tC,G\t50\tPASS\tDP=9;AF=0.5,0.1;AC=3,1;AN=6\tGT:AD:PL\t0/1:3,2,0:10,0,20,30,40,50\t1/2:0,2,1:9,8,7,6,5,4\t0|1:4,1,0:1,2,3,4,5,6\nchr1\t20\trs1\tAT\tA\t30\tq10\tDP=5\tGT:AD:PL\t0/0:5,0:0,10,20\t./.:.:.\t1|1:0,4:30,10,0\nchr1\t30\t.\tG\t.\t.\t.\t.\tGT\t0/0\t0/0\t0\nchr1\t40\trs2\tC\tT\t20\tPASS\tAC=1;AN=6\tGT:AD\t0/1:2,2\t0/0:3,0\t0/0:6,0\nchr2\t5\t.\tGTA\tG,GTAA,CTA\t.\tPASS\t.\tGT\t0/1\t2|3\t1/1\nchr2\t50\t.\tA\t<*>\t.\t.\t.\tGT\t0/0\t0/0\t./.\n"),
    ("-g het", "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\nchr1\t10\t.\tA\tC,G\t50\tPASS\tDP=9;AF=0.5,0.1;AC=3,1;AN=6\tGT:AD:PL\t0/1:3,2,0:10,0,20,30,40,50\t1/2:0,2,1:9,8,7,6,5,4\t0|1:4,1,0:1,2,3,4,5,6\nchr1\t40\trs2\tC\tT\t20\tPASS\tAC=1;AN=6\tGT:AD\t0/1:2,2\t0/0:3,0\t0/0:6,0\nchr2\t5\t.\tGTA\tG,GTAA,CTA\t.\tPASS\t.\tGT\t0/1\t2|3\t1/1\n"),
    ("-g ^miss", "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\nchr1\t10\t.\tA\tC,G\t50\tPASS\tDP=9;AF=0.5,0.1;AC=3,1;AN=6\tGT:AD:PL\t0/1:3,2,0:10,0,20,30,40,50\t1/2:0,2,1:9,8,7,6,5,4\t0|1:4,1,0:1,2,3,4,5,6\nchr1\t30\t.\tG\t.\t.\t.\t.\tGT\t0/0\t0/0\t0\nchr1\t40\trs2\tC\tT\t20\tPASS\tAC=1;AN=6\tGT:AD\t0/1:2,2\t0/0:3,0\t0/0:6,0\nchr2\t5\t.\tGTA\tG,GTAA,CTA\t.\tPASS\t.\tGT\t0/1\t2|3\t1/1\n"),
    ("-U", "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\nchr1\t10\t.\tA\tC,G\t50\tPASS\tDP=9;AF=0.5,0.1;AC=3,1;AN=6\tGT:AD:PL\t0/1:3,2,0:10,0,20,30,40,50\t1/2:0,2,1:9,8,7,6,5,4\t0|1:4,1,0:1,2,3,4,5,6\nchr1\t20\trs1\tAT\tA\t30\tq10\tDP=5;AC=2;AN=4\tGT:AD:PL\t0/0:5,0:0,10,20\t./.:.:.\t1|1:0,4:30,10,0\nchr1\t30\t.\tG\t.\t.\t.\tAN=5\tGT\t0/0\t0/0\t0\nchr1\t40\trs2\tC\tT\t20\tPASS\tAC=1;AN=6\tGT:AD\t0/1:2,2\t0/0:3,0\t0/0:6,0\nchr2\t5\t.\tGTA\tG,GTAA,CTA\t.\tPASS\tAC=3,1,1;AN=6\tGT\t0/1\t2|3\t1/1\nchr2\t50\t.\tA\t<*>\t.\t.\tAC=0;AN=4\tGT\t0/0\t0/0\t./.\n"),
    ("-x -s A", "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\nchr1\t40\trs2\tC\tT\t20\tPASS\tAC=1;AN=2\tGT:AD\t0/1:2,2\n"),
    ("-X -s C", "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tC\nchr1\t10\t.\tA\tC,G\t50\tPASS\tDP=9;AF=0.5,0.1;AC=1,0;AN=2\tGT:AD:PL\t0|1:4,1,0:1,2,3,4,5,6\nchr1\t30\t.\tG\t.\t.\t.\tAN=1\tGT\t0\nchr1\t40\trs2\tC\tT\t20\tPASS\tAC=0;AN=2\tGT:AD\t0/0:6,0\nchr2\t5\t.\tGTA\tG,GTAA,CTA\t.\tPASS\tAC=2,0,0;AN=2\tGT\t1/1\nchr2\t50\t.\tA\t<*>\t.\t.\tAC=0;AN=0\tGT\t./.\n"),
    ("-f PASS", "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\nchr1\t10\t.\tA\tC,G\t50\tPASS\tDP=9;AF=0.5,0.1;AC=3,1;AN=6\tGT:AD:PL\t0/1:3,2,0:10,0,20,30,40,50\t1/2:0,2,1:9,8,7,6,5,4\t0|1:4,1,0:1,2,3,4,5,6\nchr1\t40\trs2\tC\tT\t20\tPASS\tAC=1;AN=6\tGT:AD\t0/1:2,2\t0/0:3,0\t0/0:6,0\nchr2\t5\t.\tGTA\tG,GTAA,CTA\t.\tPASS\t.\tGT\t0/1\t2|3\t1/1\n"),
    ("-f .", "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\nchr1\t30\t.\tG\t.\t.\t.\t.\tGT\t0/0\t0/0\t0\nchr2\t50\t.\tA\t<*>\t.\t.\t.\tGT\t0/0\t0/0\t./.\n"),
    ("-t chr1:15-35", "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\nchr1\t20\trs1\tAT\tA\t30\tq10\tDP=5\tGT:AD:PL\t0/0:5,0:0,10,20\t./.:.:.\t1|1:0,4:30,10,0\nchr1\t30\t.\tG\t.\t.\t.\t.\tGT\t0/0\t0/0\t0\n"),
    ("-t ^chr1", "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\nchr2\t5\t.\tGTA\tG,GTAA,CTA\t.\tPASS\t.\tGT\t0/1\t2|3\t1/1\nchr2\t50\t.\tA\t<*>\t.\t.\t.\tGT\t0/0\t0/0\t./.\n"),
    ("-t chr1:20 --targets-overlap 2", "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\n"),
    ("-t chr1:21 --targets-overlap 0", "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\n"),
    ("-t chr1:21 --targets-overlap record", "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\nchr1\t20\trs1\tAT\tA\t30\tq10\tDP=5\tGT:AD:PL\t0/0:5,0:0,10,20\t./.:.:.\t1|1:0,4:30,10,0\n"),
    ("-t chr1:21 --targets-overlap variant", "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\nchr1\t20\trs1\tAT\tA\t30\tq10\tDP=5\tGT:AD:PL\t0/0:5,0:0,10,20\t./.:.:.\t1|1:0,4:30,10,0\n"),
    ("-AA", "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\nchr1\t10\t.\tA\tC,G\t50\tPASS\tDP=9;AF=0.5,0.1;AC=3,1;AN=6\tGT:AD:PL\t0/1:3,2,0:10,0,20,30,40,50\t1/2:0,2,1:9,8,7,6,5,4\t0|1:4,1,0:1,2,3,4,5,6\nchr1\t20\trs1\tAT\tA\t30\tq10\tDP=5\tGT:AD:PL\t0/0:5,0:0,10,20\t./.:.:.\t1|1:0,4:30,10,0\nchr1\t30\t.\tG\t.\t.\t.\t.\tGT\t0/0\t0/0\t0\nchr1\t40\trs2\tC\tT\t20\tPASS\tAC=1;AN=6\tGT:AD\t0/1:2,2\t0/0:3,0\t0/0:6,0\nchr2\t5\t.\tGTA\tG,GTAA,CTA\t.\tPASS\t.\tGT\t0/1\t2|3\t1/1\nchr2\t50\t.\tA\t.\t.\t.\t.\tGT\t0/0\t0/0\t./.\n"),
    ("-s A -I", "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\nchr1\t10\t.\tA\tC,G\t50\tPASS\tDP=9;AF=0.5,0.1;AC=3,1;AN=6\tGT:AD:PL\t0/1:3,2,0:10,0,20,30,40,50\nchr1\t20\trs1\tAT\tA\t30\tq10\tDP=5\tGT:AD:PL\t0/0:5,0:0,10,20\nchr1\t30\t.\tG\t.\t.\t.\t.\tGT\t0/0\nchr1\t40\trs2\tC\tT\t20\tPASS\tAC=1;AN=6\tGT:AD\t0/1:2,2\nchr2\t5\t.\tGTA\tG,GTAA,CTA\t.\tPASS\t.\tGT\t0/1\nchr2\t50\t.\tA\t<*>\t.\t.\t.\tGT\t0/0\n"),
    ("-s C -c 1 -a", "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tC\nchr1\t10\t.\tA\tC\t50\tPASS\tDP=9;AF=0.5;AC=1;AN=2\tGT:AD:PL\t0|1:4,1:1,2,3\nchr1\t20\trs1\tAT\tA\t30\tq10\tDP=5;AC=2;AN=2\tGT:AD:PL\t1|1:0,4:30,10,0\nchr2\t5\t.\tGTA\tG\t.\tPASS\tAC=2;AN=2\tGT\t1/1\n"),
];

#[test]
fn view_options_write_what_bcftools_writes() {
    let vcf = write("view-fixture.vcf", FIXTURE);
    let bcf = tmp("view-fixture.bcf");
    let o = mmvt().args(["view", "--quiet", "--no-provenance", "-Ou", "-o"]).arg(&bcf).arg(&vcf).output().unwrap();
    assert!(o.status.success(), "{}", text(&o.stderr));
    for (opts, want) in CASES {
        let args: Vec<&str> = opts.split(' ').collect();
        for input in [&vcf, &bcf] {
            for threads in [&["-j", "1"][..], &["-j", "3", "--chunk-bytes", "64"][..]] {
                let mut a = args.clone();
                a.extend_from_slice(threads);
                let o = run(&a, input);
                assert!(o.status.success(), "{opts} {threads:?}: {}", text(&o.stderr));
                assert_eq!(body(&o.stdout), *want, "{opts} {threads:?} on {}", input.display());
            }
        }
        // BCF out reads back to the same VCF
        let out = tmp("view-case.bcf");
        let mut a = args.clone();
        a.extend_from_slice(&["-Ob", "-o", out.to_str().unwrap()]);
        assert!(run(&a, &vcf).status.success(), "{opts} -Ob");
        let o = run(&[], &out);
        assert_eq!(body(&o.stdout), *want, "{opts} through BCF");
    }
    for f in [vcf, bcf, tmp("view-case.bcf")] {
        std::fs::remove_file(f).unwrap();
    }
}

#[test]
fn view_headers_as_bcftools() {
    let vcf = write("view-header.vcf", FIXTURE);
    // -G: no FORMAT lines, no FORMAT column
    let o = run(&["-G"], &vcf);
    let h = text(&o.stdout);
    assert!(!h.contains("##FORMAT") && h.contains("##INFO=<ID=DP"));
    assert!(h.contains("\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"));
    // AC and AN not declared: -s adds them after the other ## lines, and
    // AN is changed in place, AC added at the end
    let undeclared = FIXTURE
        .lines()
        .filter(|l| !l.contains("ID=AC,") && !l.contains("ID=AN,"))
        .map(|l| format!("{}\n", l.replace("AC=3,1;AN=6", "AN=6").replace("AC=1;AN=6", "AN=6")))
        .collect::<String>();
    let vcf2 = write("view-header2.vcf", &undeclared);
    let o = run(&["-s", "B"], &vcf2);
    let h = text(&o.stdout);
    assert!(h.contains(concat!(
        "##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"Likelihoods\">\n",
        "##INFO=<ID=AC,Number=A,Type=Integer,Description=\"Allele count in genotypes\">\n",
        "##INFO=<ID=AN,Number=1,Type=Integer,Description=\"Total number of alleles in called genotypes\">\n",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tB\n",
        "chr1\t10\t.\tA\tC,G\t50\tPASS\tDP=9;AF=0.5,0.1;AN=2;AC=1,1\tGT:AD:PL\t1/2:0,2,1:9,8,7,6,5,4\n"
    )), "{h}");
    std::fs::remove_file(vcf).unwrap();
    std::fs::remove_file(vcf2).unwrap();
}

#[test]
fn view_sample_lists_as_bcftools() {
    let vcf = write("view-samples.vcf", FIXTURE);
    // unknown names: an error, or a warning with --force-samples
    let o = run(&["-s", "nosuch"], &vcf);
    assert_eq!(o.status.code(), Some(1));
    let o = run(&["-s", "^nosuch"], &vcf);
    assert_eq!(o.status.code(), Some(1));
    let o = mmvt().args(["view", "--no-provenance", "--force-samples", "-s", "nosuch,A"]).arg(&vcf).output().unwrap();
    assert!(o.status.success());
    assert!(text(&o.stderr).contains("nosuch"), "{}", text(&o.stderr));
    assert!(body(&o.stdout).starts_with("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\n"));
    // all removed: sites only, AC and AN from every sample
    let o = run(&["--force-samples", "-s", "nosuch"], &vcf);
    assert!(o.status.success());
    assert!(body(&o.stdout).ends_with("chr2\t5\t.\tGTA\tG,GTAA,CTA\t.\tPASS\tAC=3,1,1;AN=6\nchr2\t50\t.\tA\t<*>\t.\t.\tAC=0;AN=4\n"));
    // a name twice is an error
    assert_eq!(run(&["-s", "A,A"], &vcf).status.code(), Some(1));
    // -S: one name a line, CRLF and empty lines allowed, ^ excludes
    let list = write("view-samples.txt", "C\r\n\nA\n");
    let o = run(&["-S", list.to_str().unwrap()], &vcf);
    assert!(body(&o.stdout).starts_with("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tC\tA\n"));
    let o = run(&["-S", &format!("^{}", list.display())], &vcf);
    assert!(body(&o.stdout).starts_with("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tB\n"));
    // -s and -S together: refused (bcftools reads -s as a file then)
    assert_eq!(run(&["-s", "A", "-S", list.to_str().unwrap()], &vcf).status.code(), Some(2));
    std::fs::remove_file(vcf).unwrap();
    std::fs::remove_file(list).unwrap();
}

#[test]
fn view_option_errors() {
    let vcf = write("view-errors.vcf", FIXTURE);
    for bad in [&["-v", "snp,foo"][..], &["-c", "1:foo"], &["-m", "2x"], &["-g", "hets"], &["--targets-overlap", "3"], &["-t", "chr1:x"]] {
        let o = run(bad, &vcf);
        assert_eq!(o.status.code(), Some(1), "{bad:?}");
        assert!(text(&o.stderr).contains("mmvt: error:"), "{bad:?}");
    }
    // bcftools errors on the first four; with -t and -T it reads the last
    // value given, as a file once -T is given; mmvt refuses (docs/view.md)
    for clash in [&["-v", "snps", "-V", "indels"][..], &["-p", "-P"], &["-u", "-U"], &["-x", "-X"], &["-t", "chr1", "-T", "x.txt"]] {
        assert_eq!(run(clash, &vcf).status.code(), Some(2), "{clash:?}");
    }
    std::fs::remove_file(vcf).unwrap();
}

/// view's -q is bcftools' --min-af; --quiet is quiet. norm keeps -q.
#[test]
fn view_q_is_min_af() {
    let vcf = write("view-q.vcf", FIXTURE);
    let o = mmvt().args(["view", "--no-provenance", "-q", "0.5:major"]).arg(&vcf).output().unwrap();
    assert!(o.status.success());
    assert_eq!(body(&o.stdout), CASES.iter().find(|c| c.0 == "-q 0.5:major").unwrap().1);
    assert!(text(&o.stderr).contains("records written"), "not quiet: {}", text(&o.stderr));
    let o = mmvt().args(["view", "--quiet", "--no-provenance", "-q", "0.5:major"]).arg(&vcf).output().unwrap();
    assert!(o.stderr.is_empty(), "{}", text(&o.stderr));
    let o = mmvt().args(["--quiet", "view", "--no-provenance"]).arg(&vcf).output().unwrap();
    assert!(o.status.success() && o.stderr.is_empty(), "{}", text(&o.stderr));
    std::fs::remove_file(vcf).unwrap();
}

#[test]
fn view_targets_files() {
    let vcf = write("view-targets.vcf", FIXTURE);
    // CHROM POS END, 1-based; BED, 0-based starts; CHROM POS
    for (name, content) in [("view-t.txt", "chr1\t15\t35\n"), ("view-t.bed", "chr1\t14\t35\n"), ("view-t2.txt", "chr1\t20\nchr1\t30\n")] {
        let t = write(name, content);
        let o = run(&["-T", t.to_str().unwrap()], &vcf);
        assert_eq!(body(&o.stdout), CASES.iter().find(|c| c.0 == "-t chr1:15-35").unwrap().1, "{name}");
        std::fs::remove_file(t).unwrap();
    }
    // a targets file with an index beside it is refused
    let t = write("view-t3.txt.gz", "x");
    let idx = write("view-t3.txt.gz.tbi", "x");
    let o = run(&["-T", t.to_str().unwrap()], &vcf);
    assert_eq!(o.status.code(), Some(1));
    for f in [t, idx, vcf] {
        std::fs::remove_file(f).unwrap();
    }
}

/// BCF-08: bcftools' -g reads as many samples as the input has from the
/// subset record (past the samples kept), so `-s A -g het` keeps a record
/// where A is 0/0. mmvt reads the samples kept.
#[test]
fn bcf_08_genotype_filter_reads_the_samples_kept() {
    let vcf = write(
        "view-bcf08.vcf",
        "##fileformat=VCFv4.2\n##contig=<ID=chr1>\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\n\
chr1\t10\t.\tA\tG\t.\t.\t.\tGT:DP\t0/0:5\t0/0:6\t0/0:7\n",
    );
    // bcftools 1.25 writes the record for -s A -g het, and nothing for -s A -g ^het
    let o = run(&["-s", "A", "-g", "het"], &vcf);
    assert!(o.status.success());
    assert_eq!(body(&o.stdout), "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\n");
    let o = run(&["-s", "A", "-g", "^het"], &vcf);
    assert_eq!(body(&o.stdout).lines().count(), 2);
    std::fs::remove_file(vcf).unwrap();
}

/// BCF-09: bcftools' -A after -s removes the allele with the input's
/// header, reads genotypes past the samples kept and stops ("Problem
/// updating genotypes"). mmvt removes it from the samples kept.
#[test]
fn bcf_09_trim_unseen_allele_after_subsetting() {
    let vcf = write(
        "view-bcf09.vcf",
        "##fileformat=VCFv4.2\n##contig=<ID=chr1>\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Depths\">\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\n\
chr1\t10\t.\tA\tG,<*>\t.\t.\t.\tGT:AD\t0/1:1,2,0\t1/1:0,3,0\t0/0:5,0,0\n",
    );
    let o = run(&["-s", "A", "-A"], &vcf);
    assert!(o.status.success(), "{}", text(&o.stderr));
    assert!(body(&o.stdout).ends_with("chr1\t10\t.\tA\tG\t.\t.\tAC=1;AN=2\tGT:AD\t0/1:1,2\n"), "{}", body(&o.stdout));
    // without -s, bcftools 1.25's output
    let o = run(&["-A"], &vcf);
    assert!(body(&o.stdout).ends_with("chr1\t10\t.\tA\tG\t.\t.\t.\tGT:AD\t0/1:1,2\t1/1:0,3\t0/0:5,0\n"));
    std::fs::remove_file(vcf).unwrap();
}
