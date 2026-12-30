//! Where htslib's synced reader reads the input: `query` on several files,
//! with `-r/-R`, `-t/-T` or `-v`, and `concat -a` with `-d/-D`, `-r` and
//! `-G`. Expected outputs are bcftools 1.25's. The inputs in
//! tests/data/synced overlap: a.vcf.gz (tabix) and b.bcf (CSI, its contigs
//! in the other order) share records at chr1:100, 200, 300 and chr2:50,
//! with others of their own. Also the bcftools bugs BCF-70 to BCF-75
//! (notes/bcftools_repros.md).
#![cfg(feature = "cli")]

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

fn mmvt() -> Command {
    let mut c = Command::new(env!("CARGO_BIN_EXE_mmvt"));
    c.env_remove("MM_NO_PROVENANCE").env_remove("MM_LOG").env("MM_PROGRESS", "never");
    c
}

fn data() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/synced")
}

fn tmp(name: &str) -> PathBuf {
    let d = Path::new(env!("CARGO_TARGET_TMPDIR")).join(name);
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

fn text(b: &[u8]) -> String {
    String::from_utf8_lossy(b).into_owned()
}

fn run(dir: &Path, cmd: &str, args: &[&str]) -> Output {
    let mut c = mmvt();
    c.current_dir(dir).args([cmd, "--quiet"]);
    if cmd != "query" {
        c.arg("--no-provenance");
    }
    c.args(args).output().unwrap()
}

fn ok(dir: &Path, cmd: &str, args: &[&str]) -> String {
    let o = run(dir, cmd, args);
    assert!(o.status.success(), "{cmd} {args:?} failed: {}", text(&o.stderr));
    text(&o.stdout)
}

/// `query` in tests/data/synced, the records as `CHROM:POS DP` lines.
fn query(args: &[&str]) -> String {
    let mut a = vec!["-f", "%CHROM:%POS %DP\\n"];
    a.extend_from_slice(args);
    ok(&data(), "query", &a)
}

/// `concat` in tests/data/synced, each record as `POS REF ALT INFO`.
fn concat(args: &[&str]) -> String {
    let out = ok(&data(), "concat", args);
    let mut s = String::new();
    for l in out.lines().filter(|l| !l.starts_with('#')) {
        let c: Vec<&str> = l.split('\t').collect();
        s += &format!("{}:{} {} {} {}|", c[0], c[1], c[3], c[4], c[7]);
    }
    s
}

#[test]
fn several_files_print_the_first_files_records_in_synced_order() {
    assert_eq!(
        query(&["a.vcf.gz", "b.bcf"]),
        "chr1:100 1\nchr1:200 2\nchr1:300 3\nchr1:350 4\nchr2:50 5\nchr2:100 6\nchr2:100 7\n"
    );
    // b's contigs come in its BCF header's order; at chr1:100 the A>G that
    // pairs with a's record comes before b's A>C, which the file has first
    assert_eq!(
        query(&["b.bcf", "a.vcf.gz"]),
        "chr2:50 16\nchr2:60 17\nchr2:100 18\nchr2:100 19\nchr1:100 11\nchr1:100 12\nchr1:200 13\nchr1:250 14\nchr1:300 15\n"
    );
    // %MASK prints nothing in bcftools query (its readers are never set)
    assert_eq!(ok(&data(), "query", &["-f", "%POS[%MASK]\\n", "-r", "chr1:100", "a.vcf.gz", "b.bcf"]), "100\n");
}

#[test]
fn regions_and_targets_pick_records_as_bcftools_does() {
    // -r: the record overlap by default, so the <DEL> at 300 (END=400)
    assert_eq!(query(&["-r", "chr1:350", "a.vcf.gz", "b.bcf"]), "chr1:300 3\nchr1:350 4\n");
    assert_eq!(query(&["-r", "chr1:350", "--regions-overlap", "0", "a.vcf.gz", "b.bcf"]), "chr1:350 4\n");
    assert_eq!(query(&["-r", "chr1:350", "a.vcf.gz"]), "chr1:300 3\nchr1:350 4\n");
    // -t: POS by default; on one file too
    assert_eq!(query(&["-t", "chr1:150-310", "b.bcf", "a.vcf.gz"]), "chr1:200 13\nchr1:250 14\nchr1:300 15\n");
    assert_eq!(
        query(&["-t", "^chr1:100", "--targets-overlap", "1", "a.vcf.gz"]),
        "chr1:200 2\nchr1:300 3\nchr1:350 4\nchr2:50 5\nchr2:100 6\nchr2:100 7\n"
    );
    // -r and -t keep the last given, -R and -T read it as a file
    let d = tmp("synced-regions-file");
    std::fs::write(d.join("r.txt"), "chr1\t340\t360\n").unwrap();
    let r = d.join("r.txt");
    assert_eq!(query(&["-r", "chr2", "-R", r.to_str().unwrap(), "a.vcf.gz"]), "chr1:300 3\nchr1:350 4\n");
    assert_eq!(query(&["-t", "chr2", "-T", r.to_str().unwrap(), "a.vcf.gz"]), "chr1:350 4\n");
}

#[test]
fn a_vcf_list_reads_each_file_with_the_others() {
    let d = tmp("synced-vcf-list");
    let dd = data();
    std::fs::write(d.join("l.txt"), format!("{}\n{}\n", dd.join("a.vcf.gz").display(), dd.join("b.bcf").display())).unwrap();
    let l = d.join("l.txt");
    let l = l.to_str().unwrap();
    assert_eq!(
        query(&["-v", l]),
        "chr1:100 1\nchr1:200 2\nchr1:300 3\nchr1:350 4\nchr2:50 5\nchr2:100 6\nchr2:100 7\n\
chr2:50 16\nchr2:60 17\nchr2:100 18\nchr2:100 19\nchr1:100 12\nchr1:100 11\nchr1:200 13\nchr1:250 14\nchr1:300 15\n"
    );
    // (b alone: its records in file order; with a beside it, paired)
    std::fs::write(d.join("b.txt"), format!("{}\n", dd.join("b.bcf").display())).unwrap();
    let b = d.join("b.txt");
    assert_eq!(
        query(&["-v", b.to_str().unwrap(), "a.vcf.gz"]),
        "chr2:50 16\nchr2:60 17\nchr2:100 18\nchr2:100 19\nchr1:100 11\nchr1:100 12\nchr1:200 13\nchr1:250 14\nchr1:300 15\n"
    );
}

#[test]
fn bcf_70_a_vcf_list_takes_no_overlap_options() {
    // bcftools sets up the -v readers without --regions-overlap, so the
    // <DEL> at 300 overlaps chr1:350 though 0 (POS) was asked for
    let d = tmp("synced-bcf70");
    let dd = data();
    std::fs::write(d.join("l.txt"), format!("{}\n{}\n", dd.join("a.vcf.gz").display(), dd.join("b.bcf").display())).unwrap();
    let l = d.join("l.txt");
    assert_eq!(
        query(&["-r", "chr1:350", "--regions-overlap", "0", "-v", l.to_str().unwrap()]),
        "chr1:300 3\nchr1:350 4\nchr1:300 15\n"
    );
}

#[test]
fn bcf_72_disable_automatic_newline_takes_no_value() {
    // bcftools' long option takes an argument (here it would eat -f)
    let out = ok(&data(), "query", &["--disable-automatic-newline", "-f", "%POS,", "-r", "chr1", "a.vcf.gz"]);
    assert_eq!(out, "100,200,300,350,");
}

#[test]
fn bcf_73_a_record_at_pos_0_is_in_every_target_on_its_sequence() {
    let d = tmp("synced-bcf73");
    std::fs::write(
        d.join("p0.vcf"),
        "##fileformat=VCFv4.2\n##contig=<ID=1,length=1000>\n##contig=<ID=2,length=1000>\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
1\t0\t.\tN\tA\t.\t.\t.\n1\t5\t.\tC\tA\t.\t.\t.\n2\t0\t.\tN\tA\t.\t.\t.\n2\t7\t.\tG\tA\t.\t.\t.\n",
    )
    .unwrap();
    let q = |t: &str| ok(&d, "query", &["-f", "%CHROM:%POS", "-t", t, "p0.vcf"]);
    assert_eq!(q("1:500-600"), "1:0\n");
    assert_eq!(q("^1:500-600"), "1:5\n2:0\n2:7\n");
    assert_eq!(q("2"), "2:0\n2:7\n");
    let v = ok(&d, "view", &["-t", "1:500-600", "p0.vcf"]);
    assert!(v.ends_with("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n1\t0\t.\tN\tA\t.\t.\t.\n"), "{v}");
}

const TBCSQ: &str = "##fileformat=VCFv4.2\n##contig=<ID=1,length=1000>\n\
##INFO=<ID=BCSQ,Number=.,Type=String,Description=\"csq\">\n\
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"gt\">\n\
##FORMAT=<ID=BCSQ,Number=.,Type=Integer,Description=\"bits\">\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\n\
1\t10\t.\tA\tG\t.\t.\tBCSQ=a,b,c,d\tGT:BCSQ\t0|1:2\t1|1:3\t0|0:0\n\
1\t20\t.\tA\tG\t.\t.\tBCSQ=a,b,c,d\tGT:BCSQ\t0|1:1\t1|1:5\t0|0:4\n";

#[test]
fn tbcsq_prints_the_consequences_each_haplotype_has() {
    let d = tmp("synced-tbcsq");
    std::fs::write(d.join("t.vcf"), TBCSQ).unwrap();
    let q = |f: &str| ok(&d, "query", &["-f", f, "t.vcf"]);
    // a sample without consequences prints nothing at all in [...]
    assert_eq!(q("[%SAMPLE %TBCSQ\\n]"), "A .\ta\nB a\ta\nA a\t.\nB a,b\t.\nC b\t.\n");
    assert_eq!(q("[%SAMPLE %TBCSQ{*};]\\n"), "A a;B a;\nA a;B a,b;C b;\n");
    assert_eq!(q("%POS[ %TBCSQ{0}]\\n"), "10 a\n20 a a,b b\n");
    assert_eq!(q("%POS[ %TBCSQ{1}]\\n"), "10 a a\n20\n");
    let h = ok(&d, "query", &["-H", "-f", "[%TBCSQ ]\\n", "-s", "B", "t.vcf"]);
    assert_eq!(h.lines().next(), Some("#[1]B:BCSQ "));
}

#[test]
fn bcf_74_tbcsq_counts_a_missing_value_as_bits() {
    let d = tmp("synced-bcf74");
    // `.` is int8 0x80: bit 7, the second haplotype's fourth consequence;
    // past the list bcftools reads garbage, mmvt prints nothing for it
    std::fs::write(d.join("t.vcf"), TBCSQ.replace("0|1:1\t", "0|1:.\t").replace("0|0:0\n", "0|0:16\n").replace("a,b,c,d\tGT:BCSQ\t0|1:2", "a\tGT:BCSQ\t0|1:2")).unwrap();
    let out = ok(&d, "query", &["-f", "[%SAMPLE %TBCSQ\\n]", "t.vcf"]);
    assert_eq!(out, "A .\ta\nB a\ta\nC .\t.\nA .\td\nB a,b\t.\nC b\t.\n");
}

#[test]
fn bcf_75_a_paired_record_dropped_by_targets_is_an_error() {
    // at chr2:100 the deletions overlap chr2:102 and the insertions not;
    // bcftools fails an assertion in bcf_sr_sort_next
    let o = run(&data(), "query", &["-f", "%POS\\n", "-t", "^chr2:102", "--targets-overlap", "1", "a.vcf.gz", "b.bcf"]);
    assert!(!o.status.success());
    assert!(text(&o.stderr).contains("bcftools fails an assertion here"), "{}", text(&o.stderr));
    // by POS they all match, and the records come out
    assert!(query(&["-t", "^chr2:102", "a.vcf.gz", "b.bcf"]).ends_with("chr2:100 6\nchr2:100 7\n"));
}

#[test]
fn concat_allow_overlaps_writes_records_in_synced_order() {
    assert_eq!(
        concat(&["-a", "a.vcf.gz", "b.bcf"]),
        "chr1:100 A G DP=1|chr1:100 A G DP=11|chr1:100 A C DP=12|chr1:200 AT A DP=2|chr1:200 AT A DP=13|\
chr1:250 G A DP=14|chr1:300 C <DEL> END=400;DP=3|chr1:300 C <DEL> END=450;DP=15|chr1:350 G T DP=4|\
chr2:50 T C DP=5|chr2:50 T C DP=16|chr2:60 A AT DP=17|chr2:100 G GC DP=6|chr2:100 GATAC G DP=7|\
chr2:100 G GT DP=18|chr2:100 GATAC A DP=19|"
    );
}

#[test]
fn concat_rm_dups_keeps_the_first_files_record_of_a_pair() {
    let exact = "chr1:100 A G DP=1|chr1:100 A C DP=12|chr1:200 AT A DP=2|chr1:250 G A DP=14|\
chr1:300 C <DEL> END=400;DP=3|chr1:300 C <DEL> END=450;DP=15|chr1:350 G T DP=4|chr2:50 T C DP=5|\
chr2:60 A AT DP=17|chr2:100 G GC DP=6|chr2:100 GATAC G DP=7|chr2:100 G GT DP=18|chr2:100 GATAC A DP=19|";
    assert_eq!(concat(&["-a", "-D", "a.vcf.gz", "b.bcf"]), exact);
    assert_eq!(concat(&["-a", "-d", "exact", "a.vcf.gz", "b.bcf"]), exact);
    // `none` is not "keep them all": the pairs are exact ones
    assert_eq!(concat(&["-a", "-d", "none", "a.vcf.gz", "b.bcf"]), exact);
    // indels pair whatever their alleles
    assert_eq!(
        concat(&["-a", "-d", "indels", "a.vcf.gz", "b.bcf"]),
        "chr1:100 A G DP=1|chr1:100 A C DP=12|chr1:200 AT A DP=2|chr1:250 G A DP=14|\
chr1:300 C <DEL> END=400;DP=3|chr1:300 C <DEL> END=450;DP=15|chr1:350 G T DP=4|chr2:50 T C DP=5|\
chr2:60 A AT DP=17|chr2:100 G GC DP=6|chr2:100 GATAC G DP=7|chr2:100 GATAC A DP=19|"
    );
    assert_eq!(
        concat(&["-a", "-d", "snps", "b.bcf", "a.vcf.gz"]),
        "chr2:50 T C DP=16|chr2:60 A AT DP=17|chr2:100 G GT DP=18|chr2:100 GATAC A DP=19|chr2:100 G GC DP=6|\
chr2:100 GATAC G DP=7|chr1:100 A G DP=11|chr1:100 A C DP=12|chr1:200 AT A DP=13|chr1:250 G A DP=14|\
chr1:300 C <DEL> END=450;DP=15|chr1:300 C <DEL> END=400;DP=3|chr1:350 G T DP=4|"
    );
}

#[test]
fn concat_drop_genotypes_writes_sites_only() {
    let out = ok(&data(), "concat", &["-a", "-G", "-r", "chr2:50", "a.vcf.gz", "b.bcf"]);
    assert!(!out.contains("##FORMAT"), "{out}");
    assert!(
        out.ends_with("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr2\t50\t.\tT\tC\t.\t.\tDP=5\nchr2\t50\t.\tT\tC\t.\t.\tDP=16\n"),
        "{out}"
    );
}

#[test]
fn bcf_71_concat_regions_overlap_defaults_to_pos() {
    // the usage says 1 (record) is the default; bcftools 1.25 uses 0
    assert_eq!(concat(&["-a", "-r", "chr1:350", "a.vcf.gz", "b.bcf"]), "chr1:350 G T DP=4|");
    assert_eq!(
        concat(&["-a", "-r", "chr1:350", "--regions-overlap", "1", "a.vcf.gz", "b.bcf"]),
        "chr1:300 C <DEL> END=400;DP=3|chr1:300 C <DEL> END=450;DP=15|chr1:350 G T DP=4|"
    );
}

#[test]
fn concat_options_bcftools_refuses_together_are_refused() {
    for args in [
        &["-d", "snps", "a.vcf.gz", "b.bcf"][..],
        &["-D", "a.vcf.gz", "b.bcf"],
        &["-r", "chr1", "a.vcf.gz", "b.bcf"],
        &["-a", "-n", "a.vcf.gz", "b.bcf"],
        &["-a", "-d", "some", "a.vcf.gz", "b.bcf"],
    ] {
        let o = run(&data(), "concat", args);
        assert_eq!(o.status.code(), Some(2), "{args:?}: {}", text(&o.stderr));
    }
}

#[test]
fn threads_do_not_change_the_output() {
    let one = ok(&data(), "concat", &["-a", "-j", "1", "a.vcf.gz", "b.bcf"]);
    let four = ok(&data(), "concat", &["-a", "-j", "4", "--chunk-bytes", "100", "a.vcf.gz", "b.bcf"]);
    assert_eq!(one, four);
    let one = ok(&data(), "query", &["-f", "%LINE", "-j", "1", "-t", "chr1", "b.bcf", "a.vcf.gz"]);
    let four = ok(&data(), "query", &["-f", "%LINE", "-j", "4", "--chunk-bytes", "100", "-t", "chr1", "b.bcf", "a.vcf.gz"]);
    assert_eq!(one, four);
}
