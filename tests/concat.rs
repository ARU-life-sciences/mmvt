//! `mmvt concat`: files joined as bcftools concat 1.25 joins them (expected
//! outputs from it), its checks, `--naive`, and the three places where mmvt
//! does what bcftools means to (BCF-40, BCF-41, BCF-42 in
//! notes/bcftools_repros.md).
#![cfg(feature = "cli")]

use std::io::Read;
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

fn run(d: &Path, args: &[&str]) -> Output {
    mmvt().current_dir(d).args(["concat", "--quiet", "--no-provenance"]).args(args).output().unwrap()
}

fn ok(d: &Path, args: &[&str]) -> String {
    let o = run(d, args);
    assert!(o.status.success(), "concat {args:?} failed: {}", text(&o.stderr));
    text(&o.stdout)
}

fn fails(d: &Path, args: &[&str]) -> String {
    let o = run(d, args);
    assert!(!o.status.success(), "concat {args:?} should fail; wrote {}", text(&o.stdout));
    text(&o.stderr)
}

/// A file's bytes after decompression (BGZF or not).
fn unbgzf(p: &Path) -> Vec<u8> {
    let (mut r, _) = mmft::io::input::open(p, 1).unwrap();
    let mut v = Vec::new();
    r.read_to_end(&mut v).unwrap();
    v
}

/// `mmvt view` of a file, as VCF text.
fn view(p: &Path) -> String {
    let o = mmvt().args(["view", "--quiet", "--no-provenance"]).arg(p).output().unwrap();
    assert!(o.status.success(), "view {}: {}", p.display(), text(&o.stderr));
    text(&o.stdout)
}

/// Writes `src` (in `d`) as `to` with mmvt view (`-O` from the name).
fn convert(d: &Path, src: &str, to: &str) {
    let o = mmvt().current_dir(d).args(["view", "--quiet", "--no-provenance", src, "-o", to]).output().unwrap();
    assert!(o.status.success(), "view {src} -o {to}: {}", text(&o.stderr));
}

const A: &str = "##fileformat=VCFv4.2\n##FILTER=<ID=PASS,Description=\"All filters passed\">\n\
##contig=<ID=chr1,length=1000>\n##contig=<ID=chr2,length=1000>\n\
##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n\
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n\
chr1\t5\trs1\tA\tG\t50\tPASS\tDP=05\tGT\t0/1\t1|1\n\
chr1\t9\t.\tC\tT,A\t.\t.\tDP=7\tGT\t0/2\t./.\n";

/// Another header: a later version, a FILTER, contig and INFO line A
/// lacks, the contigs in another order, DP of another Type.
const B: &str = "##fileformat=VCFv4.3\n##FILTER=<ID=PASS,Description=\"All filters passed\">\n\
##FILTER=<ID=q10,Description=\"Quality below 10\">\n\
##contig=<ID=chr3,length=500>\n##contig=<ID=chr2,length=1000>\n##contig=<ID=chr1,length=1000>\n\
##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele frequency\">\n\
##INFO=<ID=DP,Number=1,Type=String,Description=\"Depth\">\n\
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n\
chr1\t20\t.\tG\tA\t3.5\tq10\tAF=0.25;DP=4\tGT\t1/1\t0/0\n\
chr2\t3\t.\tT\tC\t.\tPASS\tAF=1.0\tGT\t0|1\t1|0\n\
chr3\t7\t.\tA\tT\t.\tq10\t.\tGT\t.\t0/1\n";

/// The merged header, as bcftools concat 1.25 writes it.
const MERGED: &str = "##fileformat=VCFv4.3\n##FILTER=<ID=PASS,Description=\"All filters passed\">\n\
##contig=<ID=chr1,length=1000>\n##contig=<ID=chr2,length=1000>\n\
##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n\
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
##FILTER=<ID=q10,Description=\"Quality below 10\">\n##contig=<ID=chr3,length=500>\n\
##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele frequency\">\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n";

/// The records as bcftools concat 1.25 writes them VCF to VCF (copied).
const COPIED: &str = "chr1\t5\trs1\tA\tG\t50\tPASS\tDP=05\tGT\t0/1\t1|1\n\
chr1\t9\t.\tC\tT,A\t.\t.\tDP=7\tGT\t0/2\t./.\n\
chr1\t20\t.\tG\tA\t3.5\tq10\tAF=0.25;DP=4\tGT\t1/1\t0/0\n\
chr2\t3\t.\tT\tC\t.\tPASS\tAF=1.0\tGT\t0|1\t1|0\n\
chr3\t7\t.\tA\tT\t.\tq10\t.\tGT\t.\t0/1\n";

/// The records as bcftools concat 1.25 writes them from BCF (formatted).
const FORMATTED: &str = "chr1\t5\trs1\tA\tG\t50\tPASS\tDP=5\tGT\t0/1\t1|1\n\
chr1\t9\t.\tC\tT,A\t.\t.\tDP=7\tGT\t0/2\t./.\n\
chr1\t20\t.\tG\tA\t3.5\tq10\tAF=0.25;DP=4\tGT\t1/1\t0/0\n\
chr2\t3\t.\tT\tC\t.\tPASS\tAF=1\tGT\t0|1\t1|0\n\
chr3\t7\t.\tA\tT\t.\tq10\t.\tGT\t.\t0/1\n";

fn ab(name: &str) -> PathBuf {
    let d = dir(name);
    std::fs::write(d.join("a.vcf"), A).unwrap();
    std::fs::write(d.join("b.vcf"), B).unwrap();
    d
}

#[test]
fn headers_are_merged_and_records_joined_as_bcftools_does() {
    let d = ab("concat-merge");
    convert(&d, "a.vcf", "a.bcf");
    convert(&d, "b.vcf", "b.bcf");
    // VCF to VCF: the lines copied; any other way, records formatted (file
    // by file: A has DP=05, B AF=1.0)
    let lines = |s: &str, r: std::ops::Range<usize>| s.lines().skip(r.start).take(r.len()).map(|l| format!("{l}\n")).collect::<String>();
    for threads in ["1", "3"] {
        assert_eq!(ok(&d, &["-j", threads, "a.vcf", "b.vcf"]), format!("{MERGED}{COPIED}"));
        assert_eq!(ok(&d, &["-j", threads, "a.bcf", "b.bcf"]), format!("{MERGED}{FORMATTED}"));
        assert_eq!(ok(&d, &["-j", threads, "a.vcf", "b.bcf"]), format!("{MERGED}{}{}", lines(COPIED, 0..2), lines(FORMATTED, 2..5)));
        assert_eq!(ok(&d, &["-j", threads, "a.bcf", "b.vcf"]), format!("{MERGED}{}{}", lines(FORMATTED, 0..2), lines(COPIED, 2..5)));
        ok(&d, &["-j", threads, "-Ou", "a.vcf", "b.vcf", "-o", "vv.bcf"]);
        ok(&d, &["-j", threads, "-Ob", "a.bcf", "b.vcf", "-o", "bv.bcf"]);
        assert_eq!(view(&d.join("vv.bcf")), format!("{MERGED}{FORMATTED}"));
        assert_eq!(unbgzf(&d.join("vv.bcf")), unbgzf(&d.join("bv.bcf")));
    }
    // a file list, its empty lines passed over, as htslib's hts_readlines
    std::fs::write(d.join("list.txt"), "a.vcf\n\nb.vcf\n").unwrap();
    assert_eq!(ok(&d, &["-f", "list.txt"]), format!("{MERGED}{COPIED}"));
    // htslib's warning on DP, and the first definition kept
    let o = mmvt().current_dir(&d).args(["concat", "--no-provenance", "a.vcf", "b.vcf"]).output().unwrap();
    assert!(text(&o.stderr).contains("Trying to combine \"DP\" tag definitions of different types"), "{}", text(&o.stderr));
    // the provenance line goes in a file written with -o, before #CHROM
    ok(&d, &["a.vcf", "b.vcf", "-o", "out.vcf"]);
    let o = mmvt().current_dir(&d).args(["concat", "--quiet", "a.vcf", "b.vcf", "-o", "prov.vcf"]).output().unwrap();
    assert!(o.status.success());
    let prov = std::fs::read_to_string(d.join("prov.vcf")).unwrap();
    let mm: Vec<&str> = prov.lines().filter(|l| l.starts_with("##mm=")).collect();
    assert_eq!(mm.len(), 1, "{prov}");
    assert_eq!(prov.replace(&format!("{}\n", mm[0]), ""), format!("{MERGED}{COPIED}"));
}

#[test]
fn files_bcftools_refuses_to_join_are_refused() {
    let d = ab("concat-refuse");
    let head: String = A.lines().filter(|l| l.starts_with('#')).map(|l| format!("{l}\n")).collect();
    let rec = |chrom: &str, pos: &str| format!("{chrom}\t{pos}\t.\tA\tG\t.\tPASS\tDP=5\tGT\t0/1\t1/1\n");
    let write = |name: &str, body: String| std::fs::write(d.join(name), body).unwrap();
    write("c2.vcf", format!("{head}{}", rec("chr2", "8")));
    write("c1.vcf", format!("{head}{}", rec("chr1", "500")));
    write("blank.vcf", format!("{head}{}\n{}", rec("chr1", "20"), rec("chr1", "30")));
    write("nocontig.vcf", format!("{head}{}", rec("chr9", "20")));
    write("neg.vcf", format!("{head}{}", rec("chr1", "-3")));
    write("three.vcf", head.replace("\tS2\n", "\tS2\tS3\n"));
    write("other.vcf", head.replace("\tS2\n", "\tS3\n"));
    // a contig in two blocks
    assert!(fails(&d, &["a.vcf", "c2.vcf", "c1.vcf"]).contains("chromosome block chr1 is not contiguous"));
    assert!(fails(&d, &["-Ou", "a.vcf", "c2.vcf", "c1.vcf"]).contains("not contiguous"));
    // VCF to VCF: an empty line names the contig "" (as bcftools), and
    // CHROM must be in a header
    assert!(fails(&d, &["a.vcf", "blank.vcf"]).contains("the sequence \"\" is not defined"));
    assert!(fails(&d, &["a.vcf", "nocontig.vcf"]).contains("\"chr9\" is not defined"));
    assert!(fails(&d, &["-Ou", "a.vcf", "nocontig.vcf"]).contains("contig chr9 is not in the header"));
    // bcftools' order check compares with -1 (BCF-42): a negative POS fails
    assert!(fails(&d, &["a.vcf", "neg.vcf"]).contains("not sorted"));
    // samples: their number and names
    assert!(fails(&d, &["a.vcf", "three.vcf"]).contains("3 samples"));
    assert!(fails(&d, &["a.vcf", "other.vcf"]).contains("other sample names"));
    // stdin can't be read twice
    assert!(fails(&d, &["a.vcf", "-"]).contains("can't read stdin"));
    assert!(fails(&d, &["a.vcf", "missing.vcf"]).contains("missing.vcf"));
}

/// BCF-42: bcftools 1.25 never keeps the last position, so records out of
/// order within a contig pass; mmvt writes them too, and warns.
#[test]
fn bcf_42_records_out_of_order_pass_as_in_bcftools() {
    let d = ab("concat-bcf10");
    let head: String = A.lines().filter(|l| l.starts_with('#')).map(|l| format!("{l}\n")).collect();
    let back = "chr1\t30\t.\tC\tT\t.\tPASS\t.\tGT\t0/1\t0/1\nchr1\t20\t.\tG\tA\t.\tPASS\t.\tGT\t0/1\t0/1\n";
    std::fs::write(d.join("back.vcf"), format!("{head}{back}")).unwrap();
    let want = format!("{head}{}{back}", A.lines().filter(|l| !l.starts_with('#')).map(|l| format!("{l}\n")).collect::<String>());
    assert_eq!(ok(&d, &["a.vcf", "back.vcf"]), want);
    let o = mmvt().current_dir(&d).args(["concat", "--no-provenance", "-Ou", "a.vcf", "back.vcf", "-o", "back.bcf"]).output().unwrap();
    assert!(o.status.success());
    assert!(text(&o.stderr).contains("records out of order within a contig: 1 (the first at chr1:20 in back.vcf)"), "{}", text(&o.stderr));
}

/// BCF-40: VCF in, a `.bcf` name and no `-O`: bcftools writes VCF lines
/// after a BCF header; mmvt writes the BCF `-O b` writes.
#[test]
fn bcf_40_vcf_written_to_a_bcf_name_is_bcf() {
    let d = ab("concat-bcf08");
    ok(&d, &["a.vcf", "b.vcf", "-o", "out.bcf"]);
    ok(&d, &["-Ob", "a.vcf", "b.vcf", "-o", "ob.bcf"]);
    let raw = unbgzf(&d.join("out.bcf"));
    assert_eq!(&raw[..5], b"BCF\x02\x02");
    assert_eq!(raw, unbgzf(&d.join("ob.bcf")));
    assert_eq!(view(&d.join("out.bcf")), format!("{MERGED}{FORMATTED}"));
}

/// BCF-41: bcftools stops reading a file at a record it can't read, in
/// silence (exit 0), when it reads records (BCF output or BCF input); mmvt
/// refuses the record. VCF to VCF, POS is read as strtol reads it, so
/// `2O` passes (as 2) and the line is copied.
#[test]
fn bcf_41_a_record_that_cannot_be_read_is_an_error() {
    let d = ab("concat-bcf09");
    let head: String = A.lines().filter(|l| l.starts_with('#')).map(|l| format!("{l}\n")).collect();
    let bad = "chr1\t10\t.\tC\tT\t.\tPASS\t.\tGT\t0/1\t0/1\nchr1\t2O\t.\tC\tT\t.\tPASS\t.\tGT\t0/1\t0/1\n\
               chr1\t30\t.\tG\tA\t.\tPASS\t.\tGT\t0/1\t0/1\n";
    std::fs::write(d.join("bad.vcf"), format!("{head}{bad}")).unwrap();
    let e = fails(&d, &["-Ou", "a.vcf", "bad.vcf", "-o", "out.bcf"]);
    assert!(e.contains("bad.vcf, chr1:2O"), "{e}");
    let got = ok(&d, &["a.vcf", "bad.vcf"]);
    assert!(got.ends_with(bad), "{got}");
    // a BCF whose last BGZF block is damaged
    std::fs::write(d.join("c.vcf"), format!("{head}chr2\t10\t.\tC\tT\t.\tPASS\t.\tGT\t0/1\t0/1\n")).unwrap();
    convert(&d, "c.vcf", "c.bcf");
    let full = std::fs::read(d.join("c.bcf")).unwrap();
    std::fs::write(d.join("cut.bcf"), &full[..full.len() - 28 - 5]).unwrap();
    fails(&d, &["a.vcf", "cut.bcf"]);
    fails(&d, &["-Ou", "a.vcf", "cut.bcf"]);
}

#[test]
fn naive_joins_bgzf_blocks_after_checking_the_headers() {
    let d = ab("concat-naive");
    // the same header, other records
    let a2: String = A.replace("chr1\t5\t", "chr2\t5\t").replace("chr1\t9\t", "chr2\t9\t");
    std::fs::write(d.join("a2.vcf"), a2).unwrap();
    for (src, to) in [("a.vcf", "a.vcf.gz"), ("a2.vcf", "a2.vcf.gz"), ("b.vcf", "b.vcf.gz"), ("a.vcf", "a.bcf"), ("a2.vcf", "a2.bcf"), ("b.vcf", "b.bcf")] {
        convert(&d, src, to);
    }
    let plain = ok(&d, &["a.vcf.gz", "a2.vcf.gz"]);
    for (threads, nv) in [("1", "-n"), ("4", "--naive-force")] {
        ok(&d, &["-j", threads, nv, "a.vcf.gz", "a2.vcf.gz", "-o", "n.vcf.gz"]);
        assert_eq!(text(&unbgzf(&d.join("n.vcf.gz"))), plain);
        ok(&d, &["-j", threads, nv, "a.bcf", "a2.bcf", "-o", "n.bcf"]);
        assert_eq!(view(&d.join("n.bcf")), plain);
        let raw = std::fs::read(d.join("n.bcf")).unwrap();
        assert_eq!(&raw[raw.len() - 28..], mmio::bgzf::EOF, "one EOF block, at the end");
    }
    // headers that number tags otherwise: refused, unless forced
    assert!(fails(&d, &["-n", "a.bcf", "b.bcf", "-o", "x.bcf"]).contains("--naive-force"));
    ok(&d, &["--naive-force", "a.bcf", "b.bcf", "-o", "x.bcf"]);
    // only BGZF, of one type, and -O must say the inputs' type
    assert!(fails(&d, &["-n", "a.vcf", "a2.vcf", "-o", "x.vcf"]).contains("only BGZF"));
    assert!(fails(&d, &["-n", "a.bcf", "a2.vcf.gz", "-o", "x.bcf"]).contains("one type"));
    assert!(fails(&d, &["-n", "-Ob", "a.vcf.gz", "a2.vcf.gz", "-o", "x.bcf"]).contains("-O z"));
    assert!(fails(&d, &["-n", "-Ou", "a.bcf", "a2.bcf", "-o", "x.bcf"]).contains("-O b"));
    ok(&d, &["-n", "-Oz", "a.vcf.gz", "a2.vcf.gz", "-o", "x.vcf.gz"]);
}

/// Found by fuzzing (dev/golden/fuzz_sort_concat.py, LSF job 861350: every
/// task over its 2 GB limit): a BGZF block whose footer claims gigabytes
/// made `-n` allocate them. htslib allows 64 KiB and checks the CRC32.
#[test]
fn naive_refuses_a_bgzf_block_that_claims_more_than_64_kib() {
    let d = ab("concat-naive-damaged");
    convert(&d, "a.vcf", "a.vcf.gz");
    let good = std::fs::read(d.join("a.vcf.gz")).unwrap();
    let first = u16::from_le_bytes([good[16], good[17]]) as usize + 1;
    for (at, what) in [(first - 4, "ISIZE"), (first - 8, "CRC32")] {
        let mut bad = good.clone();
        bad[at..at + 4].copy_from_slice(&0xffff_fff0u32.to_le_bytes());
        std::fs::write(d.join("bad.vcf.gz"), &bad).unwrap();
        let e = fails(&d, &["--naive-force", "a.vcf.gz", "bad.vcf.gz", "-o", "x.vcf.gz"]);
        assert!(e.contains("damaged BGZF block"), "{what}: {e}");
    }
}
