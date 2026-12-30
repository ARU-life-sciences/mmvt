//! `norm -m`, `-d` and `--old-rec-tag` against bcftools 1.25, byte for byte,
//! without bcftools: the expected files were written by
//! `bcftools norm --no-version OPTIONS in.vcf` (1.25), the .bcf ones with
//! `-O b` (from in.bcf, `bcftools view -Ob in.vcf`, or from in.vcf for
//! `.vcfin.bcf`).
//!
//! - tests/data/normops: one or a few records per case. Multiallelic SNPs,
//!   indels and mixed records with INFO and FORMAT fields of Number A, R
//!   and G of every type, a haploid sample among diploid ones, phased and
//!   missing GTs; indels in repeats that move past other records when
//!   split and realigned; groups at one position to join (SNPs, an
//!   insertion, an MNP, a REF-only record); duplicates exact, in another
//!   case, multiallelic in another order, and symbolic ones told apart by
//!   SVLEN; `*` and a symbolic ALT among others; two contigs.
//! - tests/data/normops-gen7: seed 7 of examples/gen_multi (120 records,
//!   2 samples; dev/golden/norm_m.sh runs hundreds of seeds).
//! - tests/data/atomize: for `-a`, `-c s`, `-N`, `-S lex`, regions and
//!   targets (input in.vcf.gz, indexed, and in.bcf): MNPs, an SNV next to
//!   a deletion, ALTs sharing an atom or equal to REF, '*' and `<DEL>`,
//!   lowercase ALTs, INFO and FORMAT fields of Number A, R (AD and QS
//!   summed), G, 2, . and 0, haploid and triploid GTs, String fields too
//!   narrow for what -a writes (BCF-65); REFs that differ from the
//!   reference (swapped with an ALT, set from it, N and IUPAC codes, `.`),
//!   records at one position in another order than `-S lex`'s.
//!
//! Each case runs at 1 and 3 threads with 4 KiB chunks. BCF is compared
//! after decompression. The regression tests at the end are named after
//! what they caught, or after the bcftools bug (notes/bcftools_repros.md)
//! where mmvt does not copy bcftools.

use mmvt::region::Regions;
use mmvt::view::Targets;
use mmvt::{AlleleCase, CheckRef, Collapse, Multiallelics, NormOps, NormOpts, RmDup, normalise_ops};
use std::path::{Path, PathBuf};
use std::sync::Arc;

fn data(p: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data").join(p)
}

fn tmp(name: &str) -> PathBuf {
    Path::new(env!("CARGO_TARGET_TMPDIR")).join(name)
}

const W: CheckRef = CheckRef::Lenient { warn: true, exclude: false };

/// A BCF's bytes after decompression (any BCF: BGZF or not).
fn unbgzf(p: &Path) -> Vec<u8> {
    use std::io::Read;
    let (mut r, _) = mmft::io::input::open(p, 1).unwrap();
    let mut v = Vec::new();
    r.read_to_end(&mut v).unwrap();
    v
}

fn first_difference(got: &[u8], want: &[u8]) -> String {
    let i = got.iter().zip(want).position(|(a, b)| a != b).unwrap_or(got.len().min(want.len()));
    let line = got[..i].iter().filter(|&&b| b == b'\n').count() + 1;
    let show = |v: &[u8]| {
        let s = v[..i.min(v.len())].iter().rposition(|&b| b == b'\n').map_or(0, |p| p + 1);
        let e = v[s..].iter().position(|&b| b == b'\n').map_or(v.len(), |p| s + p);
        String::from_utf8_lossy(&v[s..e]).into_owned()
    };
    format!("line {line}:\n mmvt     {}\n bcftools {}", show(got), show(want))
}

/// Runs `normalise_ops` on DIR/INPUT (with DIR/ref.fa if `reference`) and
/// returns what it wrote (decompressed for BCF, when EXPECTED is a .bcf).
fn run(dir: &str, input: &str, expected: &str, reference: bool, opts: &NormOpts, ops: &NormOps) -> anyhow::Result<Vec<u8>> {
    let bcf = expected.ends_with(".bcf");
    let d = data(dir);
    let r = if reference {
        Some(Arc::new(mmft::Indexed::open_or_build(d.join("ref.fa"), 1)?.expect("plain FASTA")))
    } else {
        None
    };
    // one name per test case: the tests run in parallel
    let out = tmp(&format!("normops-{dir}-{input}-{expected}-{}", opts.threads));
    let mut o = opts.clone();
    if bcf {
        o.bcf = Some(true);
        o.bgzf = Some(true);
    }
    let res = normalise_ops(&d.join(input), r, &out, &o, ops);
    let got = if bcf { Ok(unbgzf(&out)) } else { std::fs::read(&out) };
    let _ = std::fs::remove_file(&out);
    res?;
    Ok(got?)
}

fn split(c: Collapse) -> Option<Multiallelics> {
    Some(Multiallelics::Split(c))
}

fn join(c: Collapse) -> Option<Multiallelics> {
    Some(Multiallelics::Join(c))
}

/// DIR/INPUT normalised with these options is DIR/EXPECTED, at 1 and 3
/// threads.
fn same(dir: &str, input: &str, expected: &str, reference: bool, opts: NormOpts, ops: NormOps) {
    let bcf = expected.ends_with(".bcf");
    let want = if bcf { unbgzf(&data(dir).join(expected)) } else { std::fs::read(data(dir).join(expected)).unwrap() };
    for threads in [1, 3] {
        let o = NormOpts { threads, chunk: 4096, ..opts.clone() };
        let got = run(dir, input, expected, reference, &o, &ops).unwrap();
        assert!(got == want, "{dir}/{expected} at {threads} threads differs at {}", first_difference(&got, &want));
    }
}

fn plain() -> NormOpts {
    NormOpts::default()
}

fn lenient() -> NormOpts {
    NormOpts { check_ref: W, ..NormOpts::default() }
}

#[test]
fn split_multiallelics() {
    let ops = NormOps { multiallelics: split(Collapse::Both), ..NormOps::default() };
    same("normops", "in.vcf", "expected.split.vcf", false, plain(), ops.clone());
    same("normops", "in.bcf", "expected.split.vcf", false, plain(), ops);
}

#[test]
fn split_with_other_alts_missing_or_ad_summed() {
    let ops = NormOps { multiallelics: split(Collapse::Both), multi_overlaps_missing: true, ..NormOps::default() };
    same("normops", "in.vcf", "expected.split.overlaps-missing.vcf", false, plain(), ops);
    let ops = NormOps { multiallelics: split(Collapse::Both), keep_sum_ad: true, ..NormOps::default() };
    same("normops", "in.vcf", "expected.split.keep-sum.vcf", false, plain(), ops);
}

#[test]
fn split_and_realign() {
    let ops = NormOps { multiallelics: split(Collapse::Any), ..NormOps::default() };
    same("normops", "in.vcf", "expected.split-any.f.vcf", true, lenient(), ops.clone());
    same("normops", "in.bcf", "expected.split-any.f.vcf", true, lenient(), ops.clone());
    same("normops", "in.bcf", "expected.split-any.f.bcf", true, lenient(), ops.clone());
    same("normops-gen7", "in.vcf", "expected.split-any.f.vcf", true, lenient(), ops);
}

#[test]
fn split_records_from_vcf_keep_their_gt_phase_bits() {
    // htslib marks a GT's first allele phased as it reads BCF (VCFv4.3 and
    // before), so a haploid `.` in a diploid-width GT reads as phased from
    // BCF but not from VCF; bcftools' split records keep what was read, and
    // mmvt patched them as records read from BCF
    let ops = NormOps { multiallelics: split(Collapse::Any), ..NormOps::default() };
    same("normops", "in.vcf", "expected.split-any.f.vcfin.bcf", true, lenient(), ops);
}

#[test]
fn split_snps_with_the_old_record_tag() {
    let ops = NormOps { multiallelics: split(Collapse::Snps), old_rec_tag: Some("OR".into()), ..NormOps::default() };
    same("normops", "in.vcf", "expected.split-snps.f.tag.vcf", true, lenient(), ops);
}

#[test]
fn join_biallelics() {
    let ops = NormOps { multiallelics: join(Collapse::Both), ..NormOps::default() };
    same("normops", "in.vcf", "expected.join.vcf", false, plain(), ops.clone());
    same("normops", "in.bcf", "expected.join.vcf", false, plain(), ops);
    let ops = NormOps { multiallelics: join(Collapse::Both), no_update_ac: true, ..NormOps::default() };
    same("normops", "in.vcf", "expected.join.no-update-ac.vcf", false, plain(), ops);
    let ops = NormOps { multiallelics: join(Collapse::Both), strict_filter: true, ..NormOps::default() };
    same("normops", "in.vcf", "expected.join.strict.vcf", false, plain(), ops);
}

#[test]
fn join_after_realigning() {
    let ops = NormOps { multiallelics: join(Collapse::Any), ..NormOps::default() };
    same("normops", "in.vcf", "expected.join-any.f.vcf", true, lenient(), ops.clone());
    same("normops", "in.bcf", "expected.join-any.f.bcf", true, lenient(), ops.clone());
    same("normops-gen7", "in.vcf", "expected.join-any.f.vcf", true, lenient(), ops);
    let ops = NormOps { multiallelics: join(Collapse::Both), ..NormOps::default() };
    same("normops-gen7", "in.vcf", "expected.join.f.w10.vcf", true, NormOpts { site_window: 10, ..lenient() }, ops);
}

#[test]
fn join_in_uppercase_without_a_reference() {
    let ops = NormOps { multiallelics: join(Collapse::Any), ..NormOps::default() };
    same("normops", "in.vcf", "expected.join-any.upper.vcf", false, NormOpts { allele_case: AlleleCase::Upper, ..plain() }, ops);
}

#[test]
fn remove_duplicates() {
    for (kind, file) in [(RmDup::Exact, "expected.rmdup-exact.vcf"), (RmDup::All, "expected.rmdup-all.vcf"), (RmDup::Both, "expected.rmdup-both.vcf")] {
        let ops = NormOps { rm_dup: Some(kind), ..NormOps::default() };
        same("normops", "in.vcf", file, false, plain(), ops.clone());
        same("normops", "in.bcf", file, false, plain(), ops);
    }
    let ops = NormOps { rm_dup: Some(RmDup::Exact), ..NormOps::default() };
    same("normops-gen7", "in.vcf", "expected.rmdup-exact.f.vcf", true, lenient(), ops);
}

// --- -a, -c s, -N, -S lex, regions and targets ------------------------------

/// `-c s` alone: no error, warning or record left out on a bad REF.
fn fix_only() -> NormOpts {
    NormOpts { check_ref: CheckRef::Lenient { warn: false, exclude: false }, ..NormOpts::default() }
}

fn atomize() -> NormOps {
    NormOps { atomize: true, ..NormOps::default() }
}

#[test]
fn atomize_records() {
    same("atomize", "in.vcf.gz", "expected.a.vcf", false, plain(), atomize());
    same("atomize", "in.bcf", "expected.a.vcf", false, plain(), atomize());
}

#[test]
fn atomize_with_overlaps_missing_and_the_old_record_tag() {
    let ops = NormOps { atom_overlaps_missing: true, old_rec_tag: Some("OR".into()), ..atomize() };
    same("atomize", "in.vcf.gz", "expected.a.dot.tag.vcf", false, plain(), ops.clone());
    same("atomize", "in.bcf", "expected.a.dot.tag.vcf", false, plain(), ops);
}

#[test]
fn atomize_split_and_realign() {
    let ops = NormOps { multiallelics: split(Collapse::Any), force: true, old_rec_tag: Some("OR".into()), ..atomize() };
    same("atomize", "in.vcf.gz", "expected.a.split-any.f.tag.vcf", true, lenient(), ops.clone());
    same("atomize", "in.bcf", "expected.a.split-any.f.tag.vcf", true, lenient(), ops);
}

#[test]
fn atomize_and_realign_bcf() {
    same("atomize", "in.bcf", "expected.a.f.bcf", true, lenient(), atomize());
}

#[test]
fn set_ref_from_the_reference() {
    let ops = NormOps { fix_ref: true, old_rec_tag: Some("OR".into()), ..NormOps::default() };
    same("atomize", "in.vcf.gz", "expected.s.tag.vcf", true, fix_only(), ops.clone());
    same("atomize", "in.bcf", "expected.s.tag.vcf", true, fix_only(), ops);
    let ops = NormOps { fix_ref: true, ..NormOps::default() };
    same("atomize", "in.bcf", "expected.s.bcf", true, fix_only(), ops);
}

#[test]
fn set_ref_atomize_split_and_sort_by_alleles() {
    let ops = NormOps { fix_ref: true, multiallelics: split(Collapse::Any), force: true, sort_lex: true, ..atomize() };
    same("atomize", "in.vcf.gz", "expected.ws.a.split-any.lex.vcf", true, lenient(), ops.clone());
    same("atomize", "in.bcf", "expected.ws.a.split-any.lex.vcf", true, lenient(), ops);
}

#[test]
fn realign_only_records_shorter_than_n() {
    let ops = NormOps { realign_below: Some(2), ..NormOps::default() };
    same("atomize", "in.vcf.gz", "expected.w.N2.vcf", true, lenient(), ops.clone());
    same("atomize", "in.bcf", "expected.w.N2.vcf", true, lenient(), ops);
}

#[test]
fn atomize_in_regions_but_not_in_targets() {
    let ops = NormOps {
        regions: Some(Regions::parse("chr1:20-60,chr2").unwrap()),
        targets: Some(Targets::parse("^chr1:50-52").unwrap()),
        ..atomize()
    };
    same("atomize", "in.vcf.gz", "expected.a.regions.vcf", false, plain(), ops);
}

#[test]
fn set_ref_needs_the_reference() {
    let ops = NormOps { fix_ref: true, ..NormOps::default() };
    let e = run("atomize", "in.vcf.gz", "x.vcf", false, &fix_only(), &ops).unwrap_err();
    assert!(format!("{e:#}").contains("-c s needs a reference"), "{e:#}");
}

// --- regressions, and where mmvt does not copy bcftools ---------------------

/// Writes a VCF (and a reference, if given) to a fresh directory.
fn case(name: &str, vcf: &str, fasta: Option<&str>) -> PathBuf {
    let d = tmp(&format!("normops-case-{name}"));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    std::fs::write(d.join("in.vcf"), vcf).unwrap();
    if let Some(f) = fasta {
        std::fs::write(d.join("ref.fa"), f).unwrap();
    }
    d
}

fn run_case(d: &Path, reference: bool, ops: &NormOps) -> anyhow::Result<String> {
    let r = if reference {
        Some(Arc::new(mmft::Indexed::open_or_build(d.join("ref.fa"), 1)?.expect("plain FASTA")))
    } else {
        None
    };
    let out = d.join("out.vcf");
    let res = normalise_ops(&d.join("in.vcf"), r, &out, &lenient(), ops);
    let got = std::fs::read_to_string(&out);
    res?;
    Ok(got?.lines().filter(|l| !l.starts_with("##")).collect::<Vec<_>>().join("\n"))
}

const HDR_PL: &str = "##fileformat=VCFv4.2\n##contig=<ID=1,length=100>\n\
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"Likelihoods\">\n\
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n";

#[test]
fn bcf_13_a_haploid_g_field_of_one_value_joins_as_missing() {
    // bcftools 1.25 reads two values from the second record's PL, which has
    // one: it writes `2:.,10,` then whatever its buffer held (22009 in the
    // repro). mmvt copies the first (the REF value taken from the `.`) and
    // writes missing for the rest
    let d = case(
        "bcf09",
        &format!("{HDR_PL}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n1\t10\t.\tG\tA\t.\t.\t.\tGT:PL\t0:0,10\n1\t10\t.\tG\tC\t.\t.\t.\tGT:PL\t1:.\n"),
        None,
    );
    let ops = NormOps { multiallelics: join(Collapse::Both), ..NormOps::default() };
    let got = run_case(&d, false, &ops).unwrap();
    assert!(got.ends_with("1\t10\t.\tG\tA,C\t.\t.\t.\tGT:PL\t2:.,10,."), "{got}");
}

#[test]
fn bcf_12_joining_a_record_without_gt_among_few_samples_is_an_error() {
    // bcftools 1.25 writes before its GT buffer here (and dies of it, often
    // after writing everything); with 4 or more samples it does not, and
    // neither record's GT changes
    let d = case(
        "bcf08",
        &format!("{HDR_PL}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n1\t10\t.\tG\tA\t.\t.\t.\tGT:DP\t0/1:5\n1\t10\t.\tG\tC\t.\t.\t.\tDP\t7\n"),
        None,
    );
    let ops = NormOps { multiallelics: join(Collapse::Both), ..NormOps::default() };
    let e = run_case(&d, false, &ops).unwrap_err();
    assert!(format!("{e:#}").contains("no FORMAT/GT"), "{e:#}");
}

#[test]
fn bcf_14_records_with_the_old_record_tag_are_joined() {
    // bcftools 1.25 crashes (it adds the tag's header line to the input
    // header without syncing it, then looks the tag up there)
    let d = case(
        "bcf10",
        "##fileformat=VCFv4.2\n##contig=<ID=1,length=70>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n1\t11\t.\tA\tACA\t.\t.\t.\n1\t11\t.\tA\tACACA\t.\t.\t.\n",
        Some(">1\nTTTTGCACACACAGTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTT\n"),
    );
    let ops = NormOps { multiallelics: join(Collapse::Both), old_rec_tag: Some("OR".into()), ..NormOps::default() };
    let got = run_case(&d, true, &ops).unwrap();
    assert!(got.ends_with("1\t5\t.\tG\tGCA,GCACA\t.\t.\tOR=1|11|A|ACA"), "{got}");
}

#[test]
fn a_ref_only_record_trimmed_is_not_tagged_or_counted_as_realigned() {
    // bcftools trims REF of a record with no ALT to one base without
    // calling it realigned, so --old-rec-tag leaves it alone
    let d = case(
        "refonly",
        "##fileformat=VCFv4.2\n##contig=<ID=1,length=20>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n1\t3\t.\tGTA\t.\t.\t.\t.\n",
        Some(">1\nACGTACGTACGTACGTACGT\n"),
    );
    let ops = NormOps { old_rec_tag: Some("OR".into()), ..NormOps::default() };
    let got = run_case(&d, true, &ops).unwrap();
    assert!(got.ends_with("1\t3\t.\tG\t.\t.\t.\t."), "{got}");
}

#[test]
fn split_g_fields_with_a_wrong_count_stop_unless_forced() {
    let vcf = format!("{HDR_PL}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n1\t10\t.\tG\tA,C\t.\t.\t.\tGT:PL\t0/1:1,2,3,4\n");
    let d = case("force", &vcf, None);
    let ops = NormOps { multiallelics: split(Collapse::Both), ..NormOps::default() };
    let e = run_case(&d, false, &ops).unwrap_err();
    assert!(format!("{e:#}").contains("--force"), "{e:#}");
    let ops = NormOps { multiallelics: split(Collapse::Both), force: true, ..NormOps::default() };
    let got = run_case(&d, false, &ops).unwrap();
    assert!(got.ends_with("1\t10\t.\tG\tA\t.\t.\t.\tGT\t0/1\n1\t10\t.\tG\tC\t.\t.\t.\tGT\t0/0"), "{got}");
}

#[test]
fn a_realigned_bcf_record_whose_end_keeps_its_value_takes_its_length_from_end() {
    // found by norm_m.sh (seeds 651 and 726): GCAATT>GCAAAT at 10 with
    // END=14 is realigned to T>A at 14, END=14 still; bcftools sets END
    // again, so rlen is 1, where mmvt 0.1.1 kept END - old POS (5) in BCF
    // written from BCF. Plain `norm -f`, so the existing path too.
    let d = data("normops");
    let r = Arc::new(mmft::Indexed::open_or_build(d.join("ref.fa"), 1).unwrap().expect("plain FASTA"));
    let want = unbgzf(&d.join("expected.end.bcf"));
    for threads in [1, 3] {
        let out = tmp(&format!("normops-end-{threads}.bcf"));
        let o = NormOpts { threads, chunk: 4096, bcf: Some(true), bgzf: Some(true), ..NormOpts::default() };
        mmvt::normalise_file(&d.join("end.bcf"), r.clone(), &out, &o).unwrap();
        let got = unbgzf(&out);
        let _ = std::fs::remove_file(&out);
        assert!(got == want, "at {threads} threads");
        // and through normalise_ops, with nothing else to do
        let got = run("normops", "end.bcf", "expected.end.bcf", true, &o, &NormOps::default()).unwrap();
        assert!(got == want, "normalise_ops at {threads} threads");
    }
}

const HDR_ATOM: &str = "##fileformat=VCFv4.2\n##contig=<ID=1,length=100>\n\
##INFO=<ID=AD,Number=R,Type=Integer,Description=\"Depth per allele\">\n\
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Depth per allele\">\n\
##FORMAT=<ID=XR,Number=R,Type=String,Description=\"Per allele\">\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n";

#[test]
fn bcf_65_a_string_value_too_long_for_its_bytes_is_cut_as_bcftools_cuts_it() {
    // -a writes `.,.` for a Number=R String value of `.`, in the two bytes
    // htslib gave the value: bcftools runs one byte into the next sample's
    // bytes, which that sample writes over, so each value is cut to `.,`
    let d = case("bcf65cut", &format!("{HDR_ATOM}1\t1\t.\tACG\tTCA\t.\t.\t.\tGT:XR\t0/1:.\t0/1:.\n"), None);
    let got = run_case(&d, false, &atomize()).unwrap();
    assert!(got.ends_with("1\t1\t.\tA\tT\t.\t.\t.\tGT:XR\t0/1:.,\t0/1:.,\n1\t3\t.\tG\tA\t.\t.\t.\tGT:XR\t0/1:.,\t0/1:.,"), "{got}");
}

#[test]
fn bcf_65_a_string_value_bcftools_would_realloc_is_an_error() {
    // `abc,.` needs more than the four bytes of the second sample: htslib
    // reallocs a pointer into bcftools' buffer and aborts
    // ("realloc(): invalid pointer")
    let d = case("bcf65abort", &format!("{HDR_ATOM}1\t1\t.\tACG\tTCA\t.\t.\t.\tGT:XR\t0/1:abc\t0/1:abc\n"), None);
    let e = run_case(&d, false, &atomize()).unwrap_err();
    assert!(format!("{e:#}").contains("BCF-65") && format!("{e:#}").contains("sample 2"), "{e:#}");
    // in the first sample bcftools gets away with it, and cuts the value
    let d = case("bcf65first", &format!("{HDR_ATOM}1\t1\t.\tACG\tTCA\t.\t.\t.\tGT:XR\t0/1:abc\t0/1:a,b\n"), None);
    let got = run_case(&d, false, &atomize()).unwrap();
    assert!(got.ends_with("GT:XR\t0/1:abc,\t0/1:a,b"), "{got}");
}

#[test]
fn bcf_66_ad_is_summed_as_bcftools_sums_it() {
    // T at 1 is in both ALTs, so -a adds the second ALT's AD to the
    // first's: bcftools adds missing (INT32_MIN) and vector-end values as
    // numbers, and wraps
    let d = case("bcf66", &format!("{HDR_ATOM}1\t1\t.\tACG\tTCA,TCG\t.\t.\tAD=1,.,3\tGT:AD\t0/1:5,.,7\t1/2:1,2,.\n"), None);
    let got = run_case(&d, false, &atomize()).unwrap();
    assert!(
        got.ends_with(
            "1\t1\t.\tA\tT,*\t.\t.\tAD=1,-2147483645,.\tGT:AD\t0/1:5,-2147483641,.\t1/1:1,-2147483646,.\n\
             1\t3\t.\tG\tA\t.\t.\tAD=1,.\tGT:AD\t0/1:5,.\t1/0:1,2"
        ),
        "{got}"
    );
}

#[test]
fn bcf_67_haploid_g_fields_of_a_starred_record_are_written_in_full() {
    // A>CGTC gives A>C and A>AGTC, which overlap, so each gets '*': six PL
    // values a sample, in bcftools' buffer of five a sample (all samples
    // haploid in a biallelic record), so bcftools writes past it and aborts
    // with two samples. mmvt writes what bcftools writes for one sample.
    let hdr = "##fileformat=VCFv4.2\n##contig=<ID=1,length=100>\n\
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"Likelihoods\">\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n";
    let d = case("bcf67", &format!("{hdr}1\t10\t.\tA\tCGTC\t.\t.\t.\tGT:PL\t1:10,0\t1:20,0\n"), None);
    let got = run_case(&d, false, &atomize()).unwrap();
    assert!(
        got.ends_with(
            "1\t10\t.\tA\tAGTC,*\t.\t.\t.\tGT:PL\t1:10,0,.\t1:20,0,.\n\
             1\t10\t.\tA\tC,*\t.\t.\t.\tGT:PL\t1:10,0,.\t1:20,0,."
        ),
        "{got}"
    );
}
