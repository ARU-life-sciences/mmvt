//! Region queries (`mmvt view -r/-R`, `Reader::query`) against what
//! bcftools 1.25 writes for the same queries: `tests/data/region/expected.txt`,
//! made by `dev/region/expected.sh` from the fixtures there (a VCF with a
//! tabix index and with a CSI, the BCF with a CSI, and a sequence of 2^30
//! bases that only a CSI holds).

use mmvt::region::{Overlap, Regions};
use mmvt::{Reader, ReaderOpts};
use std::path::{Path, PathBuf};

fn data(f: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/region").join(f)
}

/// One query and what bcftools wrote for it.
struct Case {
    file: String,
    overlap: String,
    option: String,
    arg: String,
    /// "ok", or bcftools' exit status
    status: String,
    records: Vec<String>,
}

impl Case {
    fn ok(&self) -> bool {
        self.status == "ok"
    }
    /// The IDs of the records written (each record's ID is unique).
    fn ids(&self) -> Vec<String> {
        self.records.iter().map(|l| l.split('\t').nth(2).unwrap().to_string()).collect()
    }
    fn regions(&self) -> anyhow::Result<Regions> {
        let r = match self.option.as_str() {
            "-r" => Regions::parse(&self.arg)?,
            _ => Regions::from_file(data(&self.arg))?,
        };
        Ok(r.with_overlap(Overlap::parse(&self.overlap).unwrap()))
    }
}

/// The cases, and each file's header as bcftools writes it.
fn expected() -> (Vec<Case>, Vec<(String, String)>) {
    let text = std::fs::read_to_string(data("expected.txt")).unwrap();
    let (mut cases, mut headers): (Vec<Case>, Vec<(String, String)>) = (Vec::new(), Vec::new());
    for line in text.lines().filter(|l| !l.starts_with("# made")) {
        if let Some(h) = line.strip_prefix(">header\t") {
            headers.push((h.to_string(), String::new()));
        } else if let Some(c) = line.strip_prefix('>') {
            let f: Vec<&str> = c.split('\t').collect();
            cases.push(Case {
                file: f[0].into(),
                overlap: f[1].into(),
                option: f[2].into(),
                arg: f[3].into(),
                status: f[4].into(),
                records: Vec::new(),
            });
        } else if line.starts_with('#') {
            let h = &mut headers.last_mut().unwrap().1;
            h.push_str(line);
            h.push('\n');
        } else {
            cases.last_mut().unwrap().records.push(line.to_string());
        }
    }
    assert!(cases.len() > 400, "{} cases", cases.len());
    (cases, headers)
}

/// The IDs `Reader::query_regions` gives, and whether it ended in an error.
fn query_ids(file: &str, regions: &Regions, threads: usize) -> (Vec<String>, bool) {
    let opts = ReaderOpts { threads, ..ReaderOpts::default() };
    let mut r = Reader::open(data(file), &opts).unwrap();
    r.query_regions(regions).unwrap();
    let mut ids = Vec::new();
    loop {
        match r.next() {
            Ok(Some(rec)) => ids.push(String::from_utf8_lossy(rec.id()).into_owned()),
            Ok(None) => return (ids, false),
            Err(_) => return (ids, true),
        }
    }
}

#[test]
fn reader_queries_give_what_bcftools_writes() {
    let (cases, _) = expected();
    let mut checked = 0;
    for c in &cases {
        let what = format!("{} --regions-overlap {} {} {:?}", c.file, c.overlap, c.option, c.arg);
        let regions = match c.regions() {
            Ok(r) => r,
            Err(e) => {
                // bcftools: "Failed to read the regions", before any output
                assert_eq!(c.status, "255", "{what}: {e:#}");
                assert!(c.records.is_empty(), "{what}");
                continue;
            }
        };
        for threads in [1, 3] {
            let (ids, failed) = query_ids(&c.file, &regions, threads);
            assert_eq!(ids, c.ids(), "{what} on {threads} threads");
            assert_eq!(failed, !c.ok(), "{what} on {threads} threads: status {}", c.status);
        }
        checked += 1;
    }
    assert!(checked > 380, "{checked}");
}

#[test]
fn a_query_is_read_in_parallel_in_order() {
    let regions = Regions::parse("chr2,chr1:150-850,{HLA:1}").unwrap();
    for file in ["r.vcf.gz", "rc.vcf.gz", "r.bcf"] {
        let (want, _) = query_ids(file, &regions, 1);
        assert_eq!(want.len(), 11, "{file}: {want:?}");
        let mut r = Reader::open(data(file), &ReaderOpts::default()).unwrap();
        r.query_regions(&regions).unwrap();
        let mut got = Vec::new();
        r.par_map(vec![(); 3], |_, rec| Ok(String::from_utf8_lossy(rec.id()).into_owned()), |id| {
            got.push(id);
            Ok(())
        })
        .unwrap();
        assert_eq!(got, want, "{file}");
    }
}

#[test]
fn queries_in_turn_and_typed_values() {
    for file in ["r.vcf.gz", "r.bcf"] {
        let mut r = Reader::open(data(file), &ReaderOpts::default()).unwrap();
        r.query_range("chr1", 550..=550).unwrap();
        let rec = r.next().unwrap().unwrap();
        assert_eq!((rec.chrom(), rec.pos(), rec.id()), (&b"chr1"[..], 500, &b"gvcf"[..]));
        assert_eq!(rec.info(b"END").and_then(|i| i.int()), Some(600));
        assert!(r.next().unwrap().is_none());
        // a second query on the same reader
        r.query("{HLA:1}").unwrap();
        assert_eq!(r.next().unwrap().unwrap().id(), b"colon");
        assert!(r.next().unwrap().is_none());
        r.query_regions(&Regions::parse("chr1:100-200").unwrap().with_overlap(Overlap::Pos)).unwrap();
        let mut ids = Vec::new();
        while let Some(rec) = r.next().unwrap() {
            ids.push(String::from_utf8_lossy(rec.id()).into_owned());
        }
        assert_eq!(ids, ["snp", "del9", "del_end"], "{file}");
        assert!(r.query_warnings().is_empty() || r.query_warnings()[0].contains("older"));
    }
}

#[test]
fn what_cannot_be_queried() {
    let e = |r: anyhow::Result<()>| format!("{:#}", r.unwrap_err());
    let mut r = Reader::from_reader(std::fs::File::open(data("r.vcf")).unwrap(), &ReaderOpts::default()).unwrap();
    assert!(e(r.query("chr1")).contains("Reader::open"));
    let mut r = Reader::open(data("r.vcf"), &ReaderOpts::default()).unwrap();
    assert!(e(r.query("chr1")).contains("not compressed with bgzip"));
    assert!(Regions::parse("").is_err());
    assert!(e(r.query("chr1:")).contains("could not parse"));
}

/// A record at POS 0 is one htslib reads at -1: it is never in a region by
/// its POS or record, not even one starting at 0 (a regions file line
/// `chr2 0`). mmvt's shortcut for records starting inside a region kept it
/// from a VCF (found by dev/region/fuzz_diff.sh, seed 2).
#[test]
fn pos0_is_not_in_a_region_starting_at_0() {
    for file in ["r.vcf.gz", "rc.vcf.gz", "r.bcf"] {
        for ov in [Overlap::Pos, Overlap::Record, Overlap::Variant] {
            let regions = Regions::from_file(data("R0.tsv")).unwrap().with_overlap(ov);
            assert_eq!(query_ids(file, &regions, 1).0, ["chr2_10"], "{file} {ov:?}");
        }
        // nor in the whole sequence
        assert_eq!(query_ids(file, &Regions::parse("chr2").unwrap(), 1).0, ["chr2_10"], "{file}");
    }
}

/// POS 0 `ACG>A` with `--regions-overlap variant`: its variant starts at
/// position 1. htslib's test for a sequence with one region rejects POS 0
/// whatever its variant; the multi-region test (two regions) keeps it.
/// mmvt used the multi-region test for both (dev/region/fuzz_diff.sh,
/// seed 1344).
#[test]
fn pos0_variant_single_and_multi_region() {
    for file in ["r.vcf.gz", "rc.vcf.gz", "r.bcf"] {
        let q = |s: &str| Regions::parse(s).unwrap().with_overlap(Overlap::Variant);
        assert_eq!(query_ids(file, &q("chr2:1-2"), 1).0, Vec::<String>::new(), "{file}");
        assert_eq!(query_ids(file, &q("chr2:1-2,chr2:10"), 1).0, ["pos0", "chr2_10"], "{file}");
    }
}

/// tabix reads `<DEL>` with SVLEN=-100 at 250 as ending at 349, htslib's
/// record length as 350 (notes/bcftools_repros.md, BCF-08): -r chr1:350
/// finds it in the BCF and not in the VCF.gz, as bcftools does.
#[test]
fn bcf_08_svlen_extent_differs_between_vcf_and_bcf() {
    let q = Regions::parse("chr1:350").unwrap();
    assert_eq!(query_ids("r.vcf.gz", &q, 1).0, Vec::<String>::new());
    assert_eq!(query_ids("r.bcf", &q, 1).0, ["del_svlen"]);
    let q = Regions::parse("chr1:349").unwrap();
    assert_eq!(query_ids("r.vcf.gz", &q, 1).0, ["del_svlen"]);
}

#[cfg(feature = "cli")]
mod cli {
    use super::*;
    use std::process::Command;

    fn mmvt() -> Command {
        let mut c = Command::new(env!("CARGO_BIN_EXE_mmvt"));
        c.env_remove("MM_NO_PROVENANCE").env_remove("MM_LOG").env("MM_PROGRESS", "never");
        c.current_dir(data(""));
        c
    }

    #[test]
    fn view_regions_writes_what_bcftools_writes() {
        let (cases, headers) = expected();
        for (i, c) in cases.iter().enumerate() {
            let threads = if i % 5 == 0 { "4" } else { "1" };
            let o = mmvt()
                .args(["view", "--no-provenance", "--quiet", "-j", threads, "--regions-overlap", &c.overlap, &c.option, &c.arg, &c.file])
                .output()
                .unwrap();
            let what = format!("view --regions-overlap {} {} {:?} {}", c.overlap, c.option, c.arg, c.file);
            assert_eq!(o.status.success(), c.ok(), "{what}: {}", String::from_utf8_lossy(&o.stderr));
            if !c.ok() && c.records.is_empty() && o.stdout.is_empty() {
                continue;
            }
            let out = String::from_utf8(o.stdout).unwrap();
            let header = &headers.iter().find(|h| h.0 == c.file).unwrap().1;
            let (h, records): (Vec<&str>, Vec<&str>) = out.lines().partition(|l| l.starts_with('#'));
            assert_eq!(h.join("\n") + "\n", *header, "{what}");
            assert_eq!(records, c.records, "{what}");
        }
    }

    #[test]
    fn compressed_and_bcf_output() {
        // -O u is compared with the BCF bcftools writes for the same query
        let tmp = Path::new(env!("CARGO_TARGET_TMPDIR"));
        for (ot, name) in [("u", "q.bcf"), ("b", "q.bcf.gz"), ("z", "q.vcf.gz")] {
            let out = tmp.join(name);
            let o = mmvt()
                .args(["view", "--no-provenance", "--quiet", "-O", ot, "-o"])
                .arg(&out)
                .args(["-r", "chr1:150-850,chr2", "r.bcf"])
                .output()
                .unwrap();
            assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
            let mut r = Reader::open(&out, &ReaderOpts::default()).unwrap();
            let mut n = 0;
            while r.next().unwrap().is_some() {
                n += 1;
            }
            assert_eq!(n, 10, "-O {ot}");
        }
    }

    #[test]
    fn errors_as_bcftools() {
        let run = |args: &[&str]| {
            let o = mmvt().args(["view", "--quiet"]).args(args).output().unwrap();
            (o.status.code(), String::from_utf8_lossy(&o.stderr).into_owned())
        };
        let (code, err) = run(&["-r", "chr1", "r.vcf"]);
        assert_eq!(code, Some(1));
        assert!(err.contains("not compressed with bgzip"), "{err}");
        let (code, err) = run(&["-r", "chr1", "big.vcf"]);
        assert_eq!(code, Some(1), "{err}");
        let (code, err) = run(&["-r", "chr1:", "r.vcf.gz"]);
        assert_eq!(code, Some(1));
        assert!(err.contains("failed to read the regions"), "{err}");
        let (code, err) = run(&["-r", "", "r.vcf.gz"]);
        assert_eq!(code, Some(1), "{err}");
        let (code, _) = run(&["--regions-overlap", "some", "r.vcf.gz"]);
        assert_eq!(code, Some(2));
        let (code, err) = run(&["-r", "chr1", "-"]);
        assert_eq!(code, Some(1));
        assert!(err.contains("could not load index"), "{err}");
        // a seek error: the records before it are written, then exit 1
        let o = mmvt().args(["view", "--quiet", "--no-provenance", "-r", "chr2,chr1:-5", "r.vcf.gz"]).output().unwrap();
        assert_eq!(o.status.code(), Some(1));
        assert!(String::from_utf8_lossy(&o.stderr).contains("could not seek: chr1:-5--5"));
        assert_eq!(String::from_utf8_lossy(&o.stdout).lines().filter(|l| !l.starts_with('#')).count(), 1);
    }

    #[test]
    fn the_last_of_r_and_big_r_counts() {
        let ids = |args: &[&str]| {
            let o = mmvt().args(["view", "--quiet", "--no-provenance"]).args(args).output().unwrap();
            assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
            String::from_utf8(o.stdout)
                .unwrap()
                .lines()
                .filter(|l| !l.starts_with('#'))
                .map(|l| l.split('\t').nth(2).unwrap().to_string())
                .collect::<Vec<_>>()
        };
        // bcftools keeps the last value, and reads it as a file if -R was
        // given at all
        assert_eq!(ids(&["-r", "chr2", "-R", "R2.tsv", "r.vcf.gz"]), ["end_before", "colon"]);
        assert_eq!(ids(&["-R", "R2.tsv", "-r", "chr1", "-r", "chr2", "-R", "R0.tsv", "r.vcf.gz"]), ["chr2_10"]);
        let o = mmvt().args(["view", "--quiet", "-R", "R2.tsv", "-r", "chr2", "r.vcf.gz"]).output().unwrap();
        assert_eq!(o.status.code(), Some(1));
        assert!(String::from_utf8_lossy(&o.stderr).contains("regions file chr2"));
        // regions after the file, when there is no -r or -R; a name with a
        // colon needs braces (HLA:1 is position 1 of HLA)
        assert_eq!(ids(&["r.vcf.gz", "chr2", "HLA:1"]), ["chr2_10"]);
        assert_eq!(ids(&["r.vcf.gz", "chr2", "{HLA:1}"]), ["chr2_10", "colon"]);
    }

    /// -r and -R pick the records, then view's subsetting and filtering
    /// options run on them; the records kept are bcftools 1.25's, on VCF.gz
    /// and BCF alike.
    #[test]
    fn regions_combine_with_filters() {
        let out = |args: &[&str]| {
            let o = mmvt().args(["view", "--quiet", "--no-provenance"]).args(args).output().unwrap();
            assert!(o.status.success(), "{args:?}: {}", String::from_utf8_lossy(&o.stderr));
            String::from_utf8(o.stdout).unwrap().lines().filter(|l| !l.starts_with('#')).map(str::to_string).collect::<Vec<_>>()
        };
        let ids = |args: &[&str]| out(args).iter().map(|l| l.split('\t').nth(2).unwrap().to_string()).collect::<Vec<_>>();
        for f in ["r.vcf.gz", "r.bcf"] {
            assert_eq!(ids(&["-r", "chr1", "-v", "snps", f]), ["snp", "snp2", "end_dot", "far"], "{f}");
            assert_eq!(ids(&["-R", "R.tsv", "-V", "indels", f]), ["snp", "del_end", "gvcf", "far", "chr2_10"], "{f}");
            assert_eq!(ids(&["-r", "chr1:100-450", "-s", "s1", "-g", "^het", f]), ["ref_only"], "{f}");
            assert!(ids(&["-r", "chr1:100-450", "--regions-overlap", "variant", "-m3", f]).is_empty(), "{f}");
            assert_eq!(
                ids(&["-r", "chr1,chr2", "-c", "1", f]),
                ["snp", "del9", "del_end", "del_svlen", "ins", "snp2", "multi", "dup", "ins_sv", "end_dot", "end_before", "far", "farther", "chr2_10"],
                "{f}"
            );
            // bcftools view -H -r chr1:600-1000 -G -a
            assert_eq!(
                out(&["-r", "chr1:600-1000", "-G", "-a", f]),
                [
                    "chr1\t500\tgvcf\tA\t.\t.\t.\tEND=600;AN=2",
                    "chr1\t700\tmulti\tACG\tA,AC\t.\t.\tAC=1,1;AN=2",
                    "chr1\t800\tdup\tA\t<DUP>\t.\t.\tSVLEN=50;AC=1;AN=2",
                    "chr1\t900\tins_sv\tA\t<INS>\t.\t.\tSVLEN=500;AC=1;AN=2",
                    "chr1\t1000\tend_dot\tA\tC\t.\t.\tEND=.;AC=1;AN=2",
                ],
                "{f}"
            );
        }
    }
}
