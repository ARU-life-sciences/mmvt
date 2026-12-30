//! `mmvt query` against bcftools query 1.25: fixed fields, INFO, FORMAT,
//! sample lists, header lines, the `%_..._TO_...` fields, on VCF and on BCF,
//! and the cases where mmvt differs on purpose (docs/query.md).
#![cfg(feature = "cli")]

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

fn mmvt() -> Command {
    let mut c = Command::new(env!("CARGO_BIN_EXE_mmvt"));
    c.env_remove("MM_LOG").env("MM_PROGRESS", "never").arg("--quiet");
    c
}

fn tmp(name: &str) -> PathBuf {
    Path::new(env!("CARGO_TARGET_TMPDIR")).join("query").join(name)
}

const SAMPLES: &str = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT";

/// The fixtures' header: VCF `version`, with FORMAT/FS if `fs`.
fn header(version: &str, fs: bool, samples: &[&str]) -> String {
    let mut h = format!("##fileformat=VCFv{version}\n");
    h += "##contig=<ID=chr1,length=1000>\n##FILTER=<ID=q10,Description=\"Quality below 10\">\n";
    h += "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n";
    h += "##INFO=<ID=AF,Number=A,Type=Float,Description=\"Frequency\">\n";
    h += "##INFO=<ID=S,Number=.,Type=String,Description=\"Strings\">\n";
    h += "##INFO=<ID=FL,Number=0,Type=Flag,Description=\"Flag\">\n";
    h += "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n";
    h += "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n";
    h += "##FORMAT=<ID=FT,Number=1,Type=String,Description=\"Filter\">\n";
    if fs {
        h += "##FORMAT=<ID=FS,Number=1,Type=String,Description=\"String\">\n";
    }
    h += "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allele depths\">\n";
    h += "##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"Likelihoods\">\n";
    h += "##FORMAT=<ID=GP,Number=G,Type=Float,Description=\"Probabilities\">\n";
    h + SAMPLES + &samples.iter().map(|s| format!("\t{s}")).collect::<String>() + "\n"
}

const Q: &[&str] = &[
    "chr1\t5\trs1;rs2\tA\tG,T\t.\tPASS\tDP=7;AF=0.50,1e-5;S=x,y;FL;END=9\tGT:FT:AD:PL\t0/1:PASS:1,2,0:0,10,100,20,30,40\t1|1:.:3,4,5:.\t./.:q10:.:5,0,50,7,8,9",
    "chr1\t6\t.\tAC\tA\t30\tq10\tDP;FL=1;S=;AF=.;DP=4\tGT:AD:GP\t0:.:0.1,0.9\t1/0:5,1:0.2,0.3,0.5\t.:1,2:.",
    "chr1\t7\trs99\tA\t.\t1e3\t.\tS=a;DP=\tGT:AD\t0|0:10\t0/0:3\t0:7",
    "chr1\t10\t.\tACGT\tA,ACGTT\t50\tPASS\t.\tGT:AD:PL\t0/2:4,0,9:0,1,2,3,4,5\t1|2:1,8,8:9,8,7,6,5,4\t2/2:.,.,3:.",
    "chr1\t12\trs7\tC\tT\t.\tPASS\tDP=3\tGT:AD:GP\t0|1:5,5:0,1,0\t1/1:0,12:0.1,0.1,0.8\t0/1:9,1:.",
];
const V44: &[&str] = &[
    "chr1\t5\t.\tA\tC\t.\tPASS\t.\tGT:AD\t|0/1:3,4\t0|1:2,2\t/1:5,0",
    "chr1\t6\t.\tA\tG,T\t.\tPASS\t.\tGT:AD\t0/1:1,1,0\t/0|1:2,2,0\t|.:0,0,0",
];
const E: &[&str] = &[
    "chr1\t5\t.\tA\tC\t.\tPASS\t.\tGT:FT:FS\t0/1:PASS:\t0/0::xyz\t1/1::",
    "chr1\t6\t.\tA\tC\t.\tPASS\t.\tAD:GT\t1\t2:0|1\t3",
];
const P: &[&str] = &[
    "chr1\t3\t.\tA\tG\t.\tPASS\t.\tGT:PL:GP\t0/1:20,0,30:0.01,0.98,0.01\t1/1:90,30,0:0,0.1,0.9",
    "chr1\t4\t.\tA\tG,C\t.\tPASS\t.\tGT:PL:GP\t0/2:20,10,30,0,5,9:0.1,0.2,0.3,0.1,0.2,0.1\t./.:.:.",
    "chr1\t8\t.\tA\tT\t.\tPASS\t.\tGT:PL:GP\t1:40,0:0.2,0.8\t0:0,40:1,0",
];


/// Writes fixture `name` as VCF and as BCF (mmvt view, which writes what
/// bcftools view -Ob writes), returning both paths; `tag` keeps each
/// test's files apart (tests run at once).
fn fixture(name: &str, tag: &str) -> [PathBuf; 2] {
    let (h, r) = match name {
        "q" => (header("4.3", false, &["s1", "s2", "s3"]), Q),
        "v44" => (header("4.4", false, &["s1", "s2", "s3"]), V44),
        "e" => (header("4.3", true, &["s1", "s2", "s3"]), E),
        "p" => (header("4.2", false, &["a", "b"]), P),
        _ => unreachable!(),
    };
    std::fs::create_dir_all(tmp("")).unwrap();
    let vcf = tmp(&format!("{tag}-{name}.vcf"));
    let bcf = tmp(&format!("{tag}-{name}.bcf"));
    std::fs::write(&vcf, h + &r.iter().map(|l| format!("{l}\n")).collect::<String>()).unwrap();
    let o = mmvt().args(["view", "--no-provenance", "-Ob", "-o"]).arg(&bcf).arg(&vcf).output().unwrap();
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    [vcf, bcf]
}

fn query(f: &Path, args: &[&str]) -> Output {
    mmvt().arg("query").args(args).arg(f).output().unwrap()
}

fn out(f: &Path, args: &[&str]) -> String {
    let o = query(f, args);
    assert!(o.status.success(), "{args:?} {f:?}: {}", String::from_utf8_lossy(&o.stderr));
    String::from_utf8(o.stdout).unwrap()
}

// expected outputs made by bcftools 1.25 (query on the VCF, and on the BCF
// bcftools view -Ob writes from it)
const CASES: &[(&str, &[&str], &str)] = &[
    ("q", &["-f", "%CHROM\\t%POS\\t%POS0\\t%END\\t%END0\\t%ID\\t%REF\\t%ALT\\t%FIRST_ALT\\t%ALT{1}\\t%QUAL\\t%FILTER\\t%TYPE\\t%IS_TS\\t%_CHROM_POS_ID\\n"], "chr1\t5\t4\t9\t8\trs1;rs2\tA\tG,T\tG\tT\t.\tPASS\tSNP\t1\trs1;rs2\nchr1\t6\t5\t7\t6\t.\tAC\tA\tA\t.\t30\tq10\tINDEL\t0\tchr1:6\nchr1\t7\t6\t7\t6\trs99\tA\t.\t.\t.\t1000\t.\tREF\t0\trs99\nchr1\t10\t9\t13\t12\t.\tACGT\tA,ACGTT\tA\tACGTT\t50\tPASS\tINDEL\t0\tchr1:10\nchr1\t12\t11\t12\t11\trs7\tC\tT\tT\t.\t.\tPASS\tSNP\t1\trs7\n"),
    ("q", &["-f", "%DP %INFO/AF %AF{1} %S %S{1} %FL %END|%INFO\\n"], "7 0.5,1e-05 1e-05 x,y y 1 9|DP=7;AF=0.5,1e-05;S=x,y;FL;END=9\n1 . . 1 1 1 7|DP;FL=1;S;AF=.;DP=4\n. . . a a . 7|S=a;DP=.\n. . . . . . 13|.\n3 . . . . . 12|DP=3\n"),
    ("q", &["-f", "%POS[\\t%SAMPLE=%GT:%TGT:%IUPACGT:%FT:%AD:%AD{1}:%PL{2}]\\n"], "5\ts1=0/1:A/G:R:PASS:1,2,0:2:100\ts2=1|1:G|G:G:.:3,4,5:4:.\ts3=./.:./.:./.:q10:.:.:50\n6\ts1=0:AC:AC:.:.:.:.\ts2=1/0:A/AC:A/AC:.:5,1:1:.\ts3=.:.:.:.:1,2:2:.\n7\ts1=0|0:A|A:A:.:10:.:.\ts2=0/0:A/A:A:.:3:.:.\ts3=0:A:A:.:7:.:.\n10\ts1=0/2:ACGT/ACGTT:ACGT/ACGTT:.:4,0,9:0:2\ts2=1|2:A|ACGTT:A|ACGTT:.:1,8,8:8:7\ts3=2/2:ACGTT/ACGTT:ACGTT/ACGTT:.:.,.,3:.:.\n12\ts1=0|1:C|T:Y:.:5,5:5:.\ts2=1/1:T/T:T:.:0,12:12:.\ts3=0/1:C/T:Y:.:9,1:1:.\n"),
    ("q", &["-f", "%POS %FORMAT\\n"], "5 GT:FT:AD:PL\t0/1:PASS:1,2,0:0,10,100,20,30,40\t1|1:.:3,4,5:.\t./.:q10:.:5,0,50,7,8,9\n6 GT:AD:GP\t0:.:0.1,0.9\t1/0:5,1:0.2,0.3,0.5\t.:1,2:.\n7 GT:AD\t0|0:10\t0/0:3\t0:7\n10 GT:AD:PL\t0/2:4,0,9:0,1,2,3,4,5\t1|2:1,8,8:9,8,7,6,5,4\t2/2:.,.,3:.\n12 GT:AD:GP\t0|1:5,5:0,1,0\t1/1:0,12:0.1,0.1,0.8\t0/1:9,1:.\n"),
    ("q", &["-f", "%LINE"], "chr1\t5\trs1;rs2\tA\tG,T\t.\tPASS\tDP=7;AF=0.5,1e-05;S=x,y;FL;END=9\tGT:FT:AD:PL\t0/1:PASS:1,2,0:0,10,100,20,30,40\t1|1:.:3,4,5:.\t./.:q10:.:5,0,50,7,8,9\nchr1\t6\t.\tAC\tA\t30\tq10\tDP;FL=1;S;AF=.;DP=4\tGT:AD:GP\t0:.:0.1,0.9\t1/0:5,1:0.2,0.3,0.5\t.:1,2:.\nchr1\t7\trs99\tA\t.\t1000\t.\tS=a;DP=.\tGT:AD\t0|0:10\t0/0:3\t0:7\nchr1\t10\t.\tACGT\tA,ACGTT\t50\tPASS\t.\tGT:AD:PL\t0/2:4,0,9:0,1,2,3,4,5\t1|2:1,8,8:9,8,7,6,5,4\t2/2:.,.,3:.\nchr1\t12\trs7\tC\tT\t.\tPASS\tDP=3\tGT:AD:GP\t0|1:5,5:0,1,0\t1/1:0,12:0.1,0.1,0.8\t0/1:9,1:.\n"),
    ("q", &["-H", "-f", "%CHROM\\t%POS[\\t%GT\\t%AD]\\n"], "#[1]CHROM\t[2]POS\t[3]s1:GT\t[4]s1:AD\t[5]s2:GT\t[6]s2:AD\t[7]s3:GT\t[8]s3:AD\nchr1\t5\t0/1\t1,2,0\t1|1\t3,4,5\t./.\t.\nchr1\t6\t0\t.\t1/0\t5,1\t.\t1,2\nchr1\t7\t0|0\t10\t0/0\t3\t0\t7\nchr1\t10\t0/2\t4,0,9\t1|2\t1,8,8\t2/2\t.,.,3\nchr1\t12\t0|1\t5,5\t1/1\t0,12\t0/1\t9,1\n"),
    ("q", &["-HH", "-f", "%CHROM %INFO/DP[ %SAMPLE]\\n"], "#CHROM DP s1:SAMPLE s2:SAMPLE s3:SAMPLE\nchr1 7 s1 s2 s3\nchr1 1 s1 s2 s3\nchr1 . s1 s2 s3\nchr1 . s1 s2 s3\nchr1 3 s1 s2 s3\n"),
    ("q", &["-H", "-f", "[%SAMPLE\\t%GT\\n]"], "#[1]SAMPLE\t[2]GT\ns1\t0/1\ns2\t1|1\ns3\t./.\ns1\t0\ns2\t1/0\ns3\t.\ns1\t0|0\ns2\t0/0\ns3\t0\ns1\t0/2\ns2\t1|2\ns3\t2/2\ns1\t0|1\ns2\t1/1\ns3\t0/1\n"),
    ("q", &["-s", "s3,s1", "-f", "%POS[ %SAMPLE=%GT]%FORMAT\\n"], "5 s3=./. s1=0/1GT:FT:AD:PL\t./.:q10:.:5,0,50,7,8,9\t0/1:PASS:1,2,0:0,10,100,20,30,40\n6 s3=. s1=0GT:AD:GP\t.:1,2:.\t0:.:0.1,0.9\n7 s3=0 s1=0|0GT:AD\t0:7\t0|0:10\n10 s3=2/2 s1=0/2GT:AD:PL\t2/2:.,.,3:.\t0/2:4,0,9:0,1,2,3,4,5\n12 s3=0/1 s1=0|1GT:AD:GP\t0/1:9,1:.\t0|1:5,5:0,1,0\n"),
    ("q", &["-s", "^s2", "-f", "%POS[ %SAMPLE=%GT] %LINE\\n"], "5 s1=0/1 s3=./. chr1\t5\trs1;rs2\tA\tG,T\t.\tPASS\tDP=7;AF=0.5,1e-05;S=x,y;FL;END=9\tGT:FT:AD:PL\t0/1:PASS:1,2,0:0,10,100,20,30,40\t./.:q10:.:5,0,50,7,8,9\n6 s1=0 s3=. chr1\t6\t.\tAC\tA\t30\tq10\tDP;FL=1;S;AF=.;DP=4\tGT:AD:GP\t0:.:0.1,0.9\t.:1,2:.\n7 s1=0|0 s3=0 chr1\t7\trs99\tA\t.\t1000\t.\tS=a;DP=.\tGT:AD\t0|0:10\t0:7\n10 s1=0/2 s3=2/2 chr1\t10\t.\tACGT\tA,ACGTT\t50\tPASS\t.\tGT:AD:PL\t0/2:4,0,9:0,1,2,3,4,5\t2/2:.,.,3:.\n12 s1=0|1 s3=0/1 chr1\t12\trs7\tC\tT\t.\tPASS\tDP=3\tGT:AD:GP\t0|1:5,5:0,1,0\t0/1:9,1:.\n"),
    ("q", &["-s", "s1,nosuch", "--force-samples", "-f", "%POS[ %SAMPLE]\\n"], "5 s1\n6 s1\n7 s1\n10 s1\n12 s1\n"),
    ("q", &["-f", "%POS[ %PBINOM(AD)]\\n"], "5 4.82164e-15 0 .\n6 . 6.60052 .\n7 0 0 .\n10 5.7374 0 0\n12 0 0 16.6788\n"),
    ("q", &["-f", "%POS %_GT_TO_HAP2 %_GT_TO_PROB3 [%GT]\\n"], "5 0* 1* 1 1 ? ?  0 1 0 0 0 1 0.33 0.33 0.33 0/11|1./.\n6 0 0 1* 0* ? ?  1 0 0 0 1 0 0.5 0.0 0.5 01/0.\n7 0 0 0* 0* 0 0  1 0 0 1 0 0 1 0 0 0|00/00\n10 0* 2* 1 2 2* 2*  0 1 0 0 1 0 1 0 0 0/21|22/2\n12 0 1 1* 1* 0* 1*  0 1 0 0 0 1 0 1 0 0|11/10/1\n"),
    ("q", &["-u", "-f", "%POS %XX[ %YY]\\n"], "5 . . . .\n6 . . . .\n7 . . . .\n10 . . . .\n12 . . . .\n"),
    ("q", &["-N", "-f", "%POS,"], "5,6,7,10,12,"),
    ("v44", &["-f", "%LINE\\n"], "chr1\t5\t.\tA\tC\t.\tPASS\t.\tGT:AD\t|0/1:3,4\t0|1:2,2\t/1:5,0\nchr1\t6\t.\tA\tG,T\t.\tPASS\t.\tGT:AD\t0/1:1,1,0\t/0|1:2,2,0\t|.:0,0,0\n"),
];

#[test]
fn query_prints_what_bcftools_query_prints() {
    for (name, args, want) in CASES {
        for f in fixture(name, "query_prints_what_bcftools_query_prints") {
            for j in ["1", "3"] {
                let mut a = args.to_vec();
                a.extend(["-j", j, "--chunk-bytes", "300"]);
                assert_eq!(out(&f, &a), *want, "{args:?} on {f:?} -j {j}");
            }
        }
    }
}

/// bcftools 1.25 refuses `%_GT_TO_PROB3`, `%_PL_TO_PROB3` and
/// `%_GP_TO_PROB3` on VCF unless the format also has a FORMAT field
/// (BCF-22: htslib then does not read FORMAT); mmvt prints them as
/// bcftools does from BCF.
#[test]
fn bcf22_probabilities_from_vcf() {
    let want = "3 0 1 0 0 0 1 | 0.009891 0.989120 0.000989 0.000000 0.000999 0.999001 | 0.010000 0.980000 0.010000 0.000000 0.100000 0.900000\n\
                4 0 1 0 0.33 0.33 0.33 | 0.006439 0.064387 0.000644 -nan -nan -nan | 0.100000 0.200000 0.300000 0.000000 nan nan\n\
                8 0 0 1 1 0 0 | 0.000100 0 0.999900 0.999900 0 0.000100 | 0.200000 0.000000 0.800000 1.000000 0.000000 0.000000\n";
    for f in fixture("p", "bcf22_probabilities_from_vcf") {
        assert_eq!(out(&f, &["-f", "%POS%_GT_TO_PROB3 |%_PL_TO_PROB3 |%_GP_TO_PROB3\\n"]), want, "{f:?}");
    }
}

/// A GT a sample leaves out (BCF-04): from VCF, bcftools query prints `-65`
/// in %GT (`6 -65 0|1 -65`) and with `-s s1,s2` leaves s1 out of %TGT
/// (`6 A|C`); from BCF it prints `.` as mmvt does.
#[test]
fn bcf04_a_left_out_gt_prints_a_dot() {
    for f in fixture("e", "bcf04_a_left_out_gt_prints_a_dot") {
        assert_eq!(out(&f, &["-f", "%POS[ %GT]\\n"]), "5 0/1 0/0 1/1\n6 . 0|1 .\n", "{f:?}");
        assert_eq!(out(&f, &["-f", "%POS[ %TGT]\\n", "-s", "s1,s2"]), "5 A/C A/A\n6 . A|C\n", "{f:?}");
    }
}

/// An empty FORMAT String (BCF-06): bcftools query leaves out the whole
/// sample from the block (`5` alone on the first line); mmvt prints `.`.
#[test]
fn bcf06_an_empty_format_string_keeps_the_sample() {
    for f in fixture("e", "bcf06_an_empty_format_string_keeps_the_sample") {
        let got = out(&f, &["-f", "%POS[ %SAMPLE=%FT=%FS]\\n"]);
        assert_eq!(got.lines().next(), Some("5 s1=PASS=. s2=.=xyz s3=.=."), "{f:?}");
    }
}

/// VCFv4.4 GTs (BCF-07): bcftools query drops the leading phase that
/// bcftools view writes (`5 0/1 A/C M 0|1 A|C M 1 C C`); mmvt prints it in
/// %GT, %TGT, %IUPACGT (but for an IUPAC code) and %FORMAT, as view does.
#[test]
fn bcf07_vcf44_gt_keeps_its_leading_phase() {
    for f in fixture("v44", "bcf07_vcf44_gt_keeps_its_leading_phase") {
        assert_eq!(
            out(&f, &["-f", "%POS[ %GT %TGT %IUPACGT]\\n"]),
            "5 |0/1 |A/C M 0|1 A|C M /1 /C /C\n6 0/1 A/G R /0|1 /A|G R |. |. |.\n",
            "{f:?}"
        );
        assert_eq!(
            out(&f, &["-f", "%POS %FORMAT\\n"]),
            "5 GT:AD\t|0/1:3,4\t0|1:2,2\t/1:5,0\n6 GT:AD\t0/1:1,1,0\t/0|1:2,2,0\t|.:0,0,0\n",
            "{f:?}"
        );
    }
}

/// -H with %LINE (BCF-20): the header line is empty and bcftools fails
/// ("cannot write to standard output", nothing printed); mmvt prints the
/// records without a header line.
#[test]
fn bcf20_print_header_with_line_prints_the_records() {
    for f in fixture("v44", "bcf20_print_header_with_line_prints_the_records") {
        let got = out(&f, &["-H", "-f", "%LINE\\n"]);
        assert_eq!(got.lines().count(), 2, "{f:?}: {got}");
        assert!(got.starts_with("chr1\t5\t.\tA\tC\t"), "{f:?}: {got}");
    }
}

/// -s keeping no sample (BCF-21): after a record that makes htslib add a
/// header line for an undefined tag, bcftools query brings every sample
/// back (`6 GT|chr1 6 . A G . q10 . GT 0/0 0/1`); mmvt leaves them out.
#[test]
fn bcf21_samples_stay_out_when_none_is_kept() {
    let vcf = tmp("rep9.vcf");
    std::fs::create_dir_all(tmp("")).unwrap();
    let h = "##fileformat=VCFv4.3\n##contig=<ID=chr1,length=1000>\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n";
    let r = "chr1\t5\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\t1/1\nchr1\t6\t.\tA\tG\t.\tq10\t.\tGT\t0/0\t0/1\nchr1\t7\t.\tA\tG\t.\tPASS\t.\tGT\t1/1\t0/0\n";
    std::fs::write(&vcf, format!("{h}{SAMPLES}\ts1\ts2\n{r}")).unwrap();
    assert_eq!(
        out(&vcf, &["-s", "^s1,s2", "-f", "%POS %FORMAT|%LINE\\n"]),
        "5 \t.|chr1\t5\t.\tA\tG\t.\tPASS\t.\n6 \t.|chr1\t6\t.\tA\tG\t.\tq10\t.\n7 \t.|chr1\t7\t.\tA\tG\t.\tPASS\t.\n"
    );
}

#[test]
fn list_samples() {
    let [vcf, bcf] = fixture("q", "list_samples");
    for f in [&vcf, &bcf] {
        assert_eq!(out(f, &["-l"]), "s1\ns2\ns3\n");
        assert_eq!(out(f, &["-l", "-s", "s3,s1"]), "s1\ns3\n");
        assert_eq!(out(f, &["-l", "-s", "^s1"]), "s2\ns3\n");
        let o = query(f, &["-l", "-s", "s1,x"]);
        assert_eq!(o.status.code(), Some(1));
        assert_eq!(out(f, &["-l", "-s", "s1,x", "--force-samples"]), "s1\n");
    }
    let list = tmp("list_samples.txt");
    std::fs::write(&list, "s3\r\n\ns2 alias\n").unwrap();
    // -S: one name a line; bcftools orders them as listed, by the first word
    assert_eq!(out(&vcf, &["-S", list.to_str().unwrap(), "--force-samples", "-f", "[%SAMPLE ]\\n"]).lines().next(), Some("s3 "));
}

#[test]
fn refusals_exit_1_with_a_message() {
    let [vcf, _] = fixture("q", "refusals_exit_1_with_a_message");
    let cases: [(&[&str], &str); 7] = [
        (&["-f", "%POS %XX\\n"], "INFO/XX is not defined"),
        (&["-f", "%POS %AD\\n"], "square brackets"),
        (&["-f", "%POS[ %YY]\\n"], "FORMAT/YY"),
        (&["-f", "%POS[ %GT"], "]"),
        (&["-f", "%POS[ %SAMPLE]\\n", "-s", "s1,x"], "--force-samples"),
        (&["-f", "[%TBCSQ]\\n"], "not supported"),
        (&["-i", "perl:x.pl", "-f", "%POS\\n"], "not supported"),
    ];
    for (args, says) in cases {
        let o = query(&vcf, args);
        assert_eq!(o.status.code(), Some(1), "{args:?}");
        let e = String::from_utf8_lossy(&o.stderr);
        assert!(e.contains("mmvt: error:") && e.contains(says), "{args:?}: {e}");
    }
    let o = mmvt().args(["query"]).arg(&vcf).output().unwrap();
    assert_eq!(o.status.code(), Some(1), "no -f");
}

#[test]
fn output_file_and_stdin() {
    let [vcf, bcf] = fixture("q", "output_file_and_stdin");
    let o = tmp("output_file_and_stdin.txt");
    let a = ["-f", "%CHROM:%POS[ %GT]\\n", "-o", o.to_str().unwrap()];
    assert_eq!(out(&vcf, &a), "");
    let want = "chr1:5 0/1 1|1 ./.\nchr1:6 0 1/0 .\nchr1:7 0|0 0/0 0\nchr1:10 0/2 1|2 2/2\nchr1:12 0|1 1/1 0/1\n";
    assert_eq!(std::fs::read_to_string(&o).unwrap(), want);
    let o = mmvt()
        .args(["query", "-f", "%CHROM:%POS[ %GT]\\n", "-"])
        .stdin(std::fs::File::open(&bcf).unwrap())
        .output()
        .unwrap();
    assert_eq!(String::from_utf8(o.stdout).unwrap(), want);
}

/// Writes `body` (records) under a header with GT, DP, AD, FS, LEN and GL and
/// samples `samples`, as `name`.vcf.
fn small_vcf(name: &str, version: &str, samples: &[&str], body: &str) -> PathBuf {
    std::fs::create_dir_all(tmp("")).unwrap();
    let mut h = format!("##fileformat=VCFv{version}\n##contig=<ID=chr1,length=1000>\n");
    h += "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n";
    h += "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n";
    h += "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allele depths\">\n";
    h += "##FORMAT=<ID=FS,Number=1,Type=String,Description=\"String\">\n";
    h += "##FORMAT=<ID=LEN,Number=1,Type=Integer,Description=\"Length\">\n";
    h += "##FORMAT=<ID=GL,Number=G,Type=Float,Description=\"Likelihoods\">\n";
    let p = tmp(&format!("{name}.vcf"));
    let cols: String = samples.iter().map(|s| format!("\t{s}")).collect();
    std::fs::write(&p, format!("{h}{SAMPLES}{cols}\n{body}")).unwrap();
    p
}

/// htslib reads FORMAT only for a format that prints a FORMAT field, and
/// from a VCF line only the columns of the samples -s keeps: a line short
/// of columns (an empty last column counts as none) prints where bcftools
/// 1.25 does, and fails where it fails.
#[test]
fn columns_htslib_does_not_read_are_not_checked() {
    let body = "chr1\t7\t.\tA\tG\t.\tPASS\t.\tAD:FS\t1,2:x\t\t3,4:yy\nchr1\t11\t.\tA\tG\t.\tPASS\t.\tFS:AD\tx:0\t\t\n";
    let f = small_vcf("columns", "4.3", &["a", "b", "c"], body);
    assert_eq!(out(&f, &["-f", "%POS [%SAMPLE ]\\n"]), "7 a b c \n11 a b c \n");
    assert_eq!(out(&f, &["-s", "a", "-f", "%POS [%SAMPLE=%AD ]\\n"]), "7 a=1,2 \n11 a=0 \n");
    assert_eq!(out(&f, &["-s", "b", "-f", "%POS [%SAMPLE=%AD ]\\n"]), "7 b=. \n11 b=. \n");
    for s in ["a,b,c", "c"] {
        let o = query(&f, &["-s", s, "-f", "%POS [%SAMPLE=%AD ]\\n"]);
        assert_eq!(o.status.code(), Some(1), "-s {s}");
        assert!(String::from_utf8_lossy(&o.stderr).contains("chr1:11: 2 sample columns"), "-s {s}");
    }
}

/// htslib takes a gVCF record's length from FORMAT/LEN only when it reads
/// FORMAT, so %END depends on whether the format prints a FORMAT field.
#[test]
fn end_reads_format_len_only_with_format_fields() {
    let body = "chr1\t5\t.\tA\t<*>\t.\t.\t.\tGT:LEN\t0/0:10\t0/0:20\nchr1\t50\t.\tA\tC,<*>\t.\t.\t.\tGT:LEN\t0/1:.\t0/0:7\n";
    let f = small_vcf("gvcf_len", "4.5", &["a", "b"], body);
    assert_eq!(out(&f, &["-f", "%POS %END\\n"]), "5 5\n50 50\n");
    assert_eq!(out(&f, &["-f", "%POS %END [%GT]\\n"]), "5 24 0/00/0\n50 56 0/10/0\n");
}

/// BCF-23, copied: at a site where every GT is haploid, bcftools'
/// %_GT_TO_HAP2 reads each sample's second allele from the next sample's
/// GT, and the last sample's from the byte after the GT values (the next
/// FORMAT key's type byte, 0x11, read as a phased allele 7).
#[test]
fn bcf23_hap2_at_haploid_sites_copies_bcftools() {
    let body = "chr1\t5\t.\tA\tG\t.\tPASS\t.\tGT:DP\t0:5\t1:6\t0:7\n";
    let vcf = small_vcf("hap2_haploid", "4.3", &["s1", "s2", "s3"], body);
    let bcf = tmp("hap2_haploid.bcf");
    let o = mmvt().args(["view", "--no-provenance", "-Ob", "-o"]).arg(&bcf).arg(&vcf).output().unwrap();
    assert!(o.status.success());
    for f in [&vcf, &bcf] {
        assert_eq!(out(f, &["-f", "%_GT_TO_HAP2\\n"]), "0 1 1 0 0 7\n", "{f:?}");
        assert_eq!(out(f, &["-s", "s1", "-f", "%_GT_TO_HAP2\\n"]), "0 7\n", "{f:?}");
        assert_eq!(out(f, &["-s", "s2,s3", "-f", "%_GT_TO_HAP2\\n"]), "1 0 0 7\n", "{f:?}");
    }
}

/// BCF FORMAT values are printed from the record's bytes: int8, int16 and
/// int32 storage and their edges, missing values, samples with fewer
/// values (vector ends), haploid, triploid and missing GTs, and floats.
/// Outputs made by bcftools 1.25 (the same from the VCF and the BCF).
#[test]
fn bcf_values_print_as_bcftools_prints_them() {
    let body = "chr1\t5\t.\tA\tG\t.\tPASS\t.\tGT:DP:AD:GL\t0/1:0:1,2:-0.5,0,-1.25\t1|1:99:.,7:.\t./.:.:.:0.001,.,123456\n\
                chr1\t6\t.\tA\tG,T\t.\tPASS\t.\tGT:DP:AD\t0:300:100,200,300\t1/2:-5:70000,.,1\t2|.:70000:.\n\
                chr1\t7\t.\tA\tG\t.\tPASS\t.\tGT:AD\t0/1/1:3\t.:4,5\t1:.\n\
                chr1\t8\t.\tA\tC\t.\tPASS\t.\tGT:DP\t.|1:-120\t0/0:-121\t1/0:127\n";
    let vcf = small_vcf("bcf_values", "4.3", &["a", "b", "c"], body);
    let bcf = tmp("bcf_values.bcf");
    let o = mmvt().args(["view", "--no-provenance", "-Ob", "-o"]).arg(&bcf).arg(&vcf).output().unwrap();
    assert!(o.status.success());
    let all = "5_0/1:0:1,2:-0.5,0,-1.25_1|1:99:.,7:._./.:.:.:0.001,.,123456\n\
               6_0:300:100,200,300:._1/2:-5:70000,.,1:._2|.:70000:.:.\n\
               7_0/1/1:.:3:._.:.:4,5:._1:.:.:.\n\
               8_.|1:-120:.:._0/0:-121:.:._1/0:127:.:.\n";
    let sub = "5_c=./.:.:0.001,.,123456_a=0/1:1,2:-0.5,0,-1.25\n6_c=2|.:.:._a=0:100,200,300:.\n7_c=1:.:._a=0/1/1:3:.\n8_c=1/0:.:._a=.|1:.:.\n";
    for f in [&vcf, &bcf] {
        for j in ["1", "2"] {
            assert_eq!(out(f, &["-j", j, "-f", "%POS[_%GT:%DP:%AD:%GL]\\n"]), all, "{f:?}");
            assert_eq!(out(f, &["-j", j, "-s", "c,a", "-f", "%POS[_%SAMPLE=%GT:%AD:%GL]\\n"]), sub, "{f:?}");
        }
    }
}
