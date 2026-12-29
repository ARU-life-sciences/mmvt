//! The VCF reader against bcftools 1.25.
//!
//! The fixtures in tests/data/reader (made by dev/reader/make_fixtures.py)
//! have their bcftools 1.25 outputs beside them (dev/reader/expected.sh):
//! `X.view.vcf` from `bcftools view --no-version`, `X.query.tsv` from
//! `bcftools query`. Each record is copied field by field through the
//! typed accessors and written with `Record` (tests/support/reader_copy.rs),
//! which must give the view output byte for byte; the typed values printed
//! as bcftools query prints them must give the query output. Both run on
//! one thread and on three, in small chunks.
//!
//! The rest checks what bcftools refuses, where mmvt reads differently on
//! purpose, line numbers across chunks, long lines and compressed input.

#[path = "support/reader_copy.rs"]
mod copy;

use mmvt::reader::{GT_END, Genotypes, Records};
use mmvt::{Header, Reader, ReaderOpts, Record, Writer, WriterOpts};
use std::io::Cursor;
use std::path::{Path, PathBuf};

fn data(f: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/reader").join(f)
}

fn first_difference(what: &str, got: &[u8], want: &[u8]) {
    if got == want {
        return;
    }
    let g: Vec<&[u8]> = got.split(|&c| c == b'\n').collect();
    let w: Vec<&[u8]> = want.split(|&c| c == b'\n').collect();
    for i in 0..g.len().max(w.len()) {
        let (a, b) = (g.get(i), w.get(i));
        if a != b {
            panic!(
                "{what}: line {} differs\n  mmvt:     {:?}\n  bcftools: {:?}",
                i + 1,
                a.map(|x| String::from_utf8_lossy(x)),
                b.map(|x| String::from_utf8_lossy(x))
            );
        }
    }
}

/// The fixture read on `threads` threads in chunks of `chunk` bytes,
/// copied as `bcftools view` writes it.
fn view(path: &Path, threads: usize, chunk: usize) -> Vec<u8> {
    let wh = copy::writing_header(path).unwrap();
    let mut r = Reader::open(path, &ReaderOpts { threads: 1, chunk }).unwrap();
    let mut out = r.header().to_bytes();
    let states = (0..threads).map(|_| copy::Copier::new(wh.clone())).collect();
    r.par_map(
        states,
        |c, v| {
            let mut l = Vec::new();
            c.line(v, &mut l)?;
            l.push(b'\n');
            Ok(l)
        },
        |l| {
            out.extend_from_slice(&l);
            Ok(())
        },
    )
    .unwrap();
    out
}

fn query(path: &Path, threads: usize, chunk: usize) -> Vec<u8> {
    let mut r = Reader::open(path, &ReaderOpts { threads: 1, chunk }).unwrap();
    let mut out = Vec::new();
    let states = (0..threads).map(|_| (Genotypes::new(), Vec::new())).collect();
    r.par_map(
        states,
        |(g, one), v| {
            let mut l = Vec::new();
            copy::query_line(v, g, one, &mut l)?;
            Ok(l)
        },
        |l| {
            out.extend_from_slice(&l);
            Ok(())
        },
    )
    .unwrap();
    out
}

const FIXTURES: [&str; 8] = ["types", "gt43", "gt44", "sites", "crlf", "lenient", "undefined", "empty_strings"];

#[test]
fn fixtures_read_as_bcftools_reads_them() {
    let mut n = 0;
    for f in FIXTURES {
        let vcf = data(&format!("{f}.vcf"));
        let want = std::fs::read(data(&format!("{f}.view.vcf"))).unwrap();
        for (threads, chunk) in [(1, 1 << 20), (3, 1)] {
            first_difference(&format!("{f}.vcf view, {threads} threads"), &view(&vcf, threads, chunk), &want);
        }
        if let Ok(want) = std::fs::read(data(&format!("{f}.query.tsv"))) {
            for (threads, chunk) in [(1, 1 << 20), (3, 1)] {
                first_difference(&format!("{f}.vcf query, {threads} threads"), &query(&vcf, threads, chunk), &want);
            }
        }
        n += 1;
    }
    assert_eq!(n, FIXTURES.len());
}

const HEAD: &str = "##fileformat=VCFv4.3\n\
##contig=<ID=chr1,length=1000>\n\
##INFO=<ID=DP,Number=1,Type=Integer,Description=\"d\">\n\
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"d\">\n\
##FORMAT=<ID=GQ,Number=1,Type=Float,Description=\"q\">\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\n";

/// Reads `body` after HEAD, taking every field of every record (GT both
/// ways, every FORMAT value typed); the first error.
fn read_all(body: &str) -> Result<usize, String> {
    let text = format!("{HEAD}{body}");
    let mut r = Reader::from_reader(Cursor::new(text.into_bytes()), &ReaderOpts::default()).map_err(|e| format!("{e:#}"))?;
    let mut g = Genotypes::new();
    let mut one = Vec::new();
    let mut n = 0;
    let mut each = || -> anyhow::Result<bool> {
        let Some(v) = r.next()? else { return Ok(false) };
        for f in v.info_fields() {
            let _ = (f.ints().count(), f.floats().count(), f.str());
        }
        v.genotypes(&mut g)?;
        for s in v.samples()? {
            s.gt(&mut one)?;
            for k in v.format_keys() {
                let f = s.field(k.index).unwrap();
                f.ints().collect::<anyhow::Result<Vec<_>>>()?;
                f.floats().collect::<anyhow::Result<Vec<_>>>()?;
            }
        }
        Ok(true)
    };
    loop {
        match each() {
            Ok(true) => n += 1,
            Ok(false) => return Ok(n),
            Err(e) => return Err(format!("{e:#}")),
        }
    }
}

#[test]
fn refused_as_bcftools_refuses_them() {
    // each refused by bcftools 1.25 view too ("VCF parse error" or a write error)
    let cases = [
        ("chr1\t5\t.\tA\tC\t.\t.\n", "line 8: 7 columns"),
        ("chr1\t5x\t.\tA\tC\t.\t.\t.\tGT\t0\t1\n", "line 8: POS '5x'"),
        ("chr1\t-5\t.\tA\tC\t.\t.\t.\tGT\t0\t1\n", "POS '-5'"),
        ("chr1\t4611686018427387904\t.\tA\tC\t.\t.\t.\tGT\t0\t1\n", "is not a position"),
        ("chr1\t5\t.\tA\tC\t.\t.\t.\tGT:.\t0\t1\n", "FORMAT key '.'"),
        ("chr1\t5\t.\tA\tC\t.\t.\t.\tGT\t0/a\t1\n", "GT '0/a'"),
        ("chr1\t5\t.\tA\tC\t.\t.\t.\tGT\t0/1073741823\t1\n", "too large"),
        ("chr1\t5\t.\tA\tC\t.\t.\t.\tGT\t0/1x\t1\n", "after the alleles"),
        ("chr1\t5\t.\tA\tC\t.\t.\t.\tGT\t\t1\n", "GT ''"),
        ("chr1\t5\t.\tA\tC\t.\t.\t.\tGT:DP\t0:1.5\t1\n", "FORMAT/DP '1.5' is not an Integer"),
        ("chr1\t5\t.\tA\tC\t.\t.\t.\tGT:GQ\t0:1.5x\t1\n", "FORMAT/GQ '1.5x' is not a Float"),
        ("chr1\t5\t.\tA\tC\t.\t.\t.\tGT\t0/1\n", "1 sample columns, but the header has 2"),
        ("chr1\t5\t.\tA\tC\t.\t.\t.\tGT\t0/1\t\n", "1 sample columns"),
        ("chr1\t5\t.\tA\tC\t.\t.\t.\tGT\n", "no sample columns"),
        ("chr1\t5\t.\tA\tC\t.\t.\t.\n", "no FORMAT column"),
        ("chr1\t1\t.\tA\tC\t.\t.\t.\tGT\t0\t1\nchr1\t2\t.\tA\tC\t.\t.\t.\tGT\t0\n", "line 9:"),
    ];
    for (body, want) in cases {
        let e = read_all(body).expect_err(body);
        assert!(e.contains(want), "{body:?}: {e}");
    }
    // the header
    for (text, want) in [
        ("##fileformat=VCFv4.3\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\n", "FORMAT"),
        ("##fileformat=VCFv4.3\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\ta\n", "a"),
        ("##fileformat=VCFv4.3\n##contig=<ID=1>\n", "#CHROM"),
        ("##notvcf\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n", "fileformat"),
        ("#comment\n", "line 1"),
    ] {
        let e = Reader::from_reader(Cursor::new(text.as_bytes().to_vec()), &ReaderOpts::default()).err().expect(text);
        assert!(format!("{e:#}").contains(want), "{text:?}: {e:#}");
    }
}

#[test]
fn where_mmvt_reads_differently() {
    // empty lines are passed over (htslib refuses them), and still counted
    let text = format!("{HEAD}\nchr1\t1\t.\tA\tC\t.\t.\t.\tGT\t0\t1\n\r\n\nchr1\t2\t.\tA\tC\t.\t.\t.\tGT\t0\t1\n");
    let mut r = Reader::from_reader(Cursor::new(text.into_bytes()), &ReaderOpts::default()).unwrap();
    let mut seen = Vec::new();
    while let Some(v) = r.next().unwrap() {
        seen.push((v.line_no(), v.record_no(), v.pos()));
    }
    assert_eq!(seen, [(9, 1, 1), (12, 2, 2)]);

    // a GT left off the end of a sample column is missing (htslib: -65)
    let body = "chr1\t1\t.\tA\tC\t.\t.\t.\tDP:GT\t5\t6:0/1\n";
    let text = format!("{HEAD}{body}");
    let mut r = Reader::from_reader(Cursor::new(text.into_bytes()), &ReaderOpts::default()).unwrap();
    let v = r.next().unwrap().unwrap();
    let mut g = Genotypes::new();
    assert!(v.genotypes(&mut g).unwrap());
    assert_eq!(g.raw(), [0, GT_END, 2, 4]);
    assert!(g.sample(0).is_missing());

    // an empty FORMAT Float is missing (htslib: 0, except in the last column)
    let body = "chr1\t1\t.\tA\tC\t.\t.\t.\tGT:GQ:DP\t0::5\t1::\n";
    let text = format!("{HEAD}{body}");
    let mut r = Reader::from_reader(Cursor::new(text.into_bytes()), &ReaderOpts::default()).unwrap();
    let v = r.next().unwrap().unwrap();
    for s in v.samples().unwrap() {
        assert_eq!(s.get(b"GQ").unwrap().float().unwrap(), None);
    }
    // an empty field that ends the line is left out, as htslib reads it
    assert_eq!(v.sample(1).unwrap().unwrap().get(b"DP").unwrap().raw(), b".");

    // a NUL byte is an ordinary byte (htslib ends the line there)
    assert_eq!(read_all("chr1\t1\t.\tA\tC\t.\t.\tDP=1\0x\tGT\t0\t1\n"), Ok(1));
}

#[test]
fn typed_values() {
    let body = "chr1\t7\trs1;rs2\tAC\tA,<DEL>\t12.5\tq10;s50\tDP=12;XX=a%3Ab\tGT:DP:GQ\t0|1:3:.\t1/1/2:.,4:2.5\n";
    let text = format!("{HEAD}{body}");
    let mut r = Reader::from_reader(Cursor::new(text.into_bytes()), &ReaderOpts::default()).unwrap();
    let v = r.next().unwrap().unwrap();
    assert_eq!((v.chrom(), v.contig_id(), v.pos()), (&b"chr1"[..], Some(0), 7));
    assert_eq!(v.ids().collect::<Vec<_>>(), [b"rs1", b"rs2"]);
    assert_eq!(v.ref_allele(), b"AC");
    assert_eq!(v.alts().collect::<Vec<_>>(), [&b"A"[..], b"<DEL>"]);
    assert_eq!(v.n_alleles(), 3);
    assert_eq!(v.qual(), Some(12.5));
    assert!(v.has_filter(b"s50") && !v.is_pass());
    let dp = v.info(b"DP").unwrap();
    assert_eq!((dp.int(), dp.key(), dp.ty()), (Some(12), v.header().info_key("DP"), mmvt::Type::Integer));
    let xx = v.info(b"XX").unwrap();
    assert_eq!((xx.key(), xx.str()), (None, Some(&b"a%3Ab"[..])));
    assert!(v.info(b"D").is_none());
    assert_eq!(v.format_keys().map(|k| k.name).collect::<Vec<_>>(), [&b"GT"[..], b"DP", b"GQ"]);
    let s: Vec<_> = v.samples().unwrap().collect();
    assert_eq!(s[1].get(b"DP").unwrap().ints().map(|x| x.unwrap()).collect::<Vec<_>>(), [None, Some(4)]);
    assert_eq!(s[1].get(b"GQ").unwrap().float().unwrap(), Some(2.5));
    assert_eq!(s[0].get(b"GQ").unwrap().float().unwrap(), None);
    let one_pass: Vec<_> = s[1].fields().map(|f| (f.name(), f.raw())).collect();
    assert_eq!(one_pass, [(&b"GT"[..], &b"1/1/2"[..]), (b"DP", b".,4"), (b"GQ", b"2.5")]);
    let mut g = Genotypes::new();
    v.genotypes(&mut g).unwrap();
    assert_eq!((g.n_samples(), g.ploidy()), (2, 3));
    assert_eq!(g.raw(), [3, 5, GT_END, 4, 4, 6]);
    assert_eq!(g.sample(1).count(1), Some(2));
    assert!(g.sample(0).phased(1));
}

/// A record's line number, record number, POS and line length.
type Seen = (u64, u64, u64, usize);

/// A VCF of `n` records with an empty line or CRLF here and there and one
/// line of over 1 MB; with what each record should be seen as.
fn numbered(n: u64) -> (Vec<u8>, Vec<Seen>) {
    let mut text = HEAD.as_bytes().to_vec();
    let mut want = Vec::new();
    // the next line's number (HEAD has 7)
    let (mut line, mut record) = (8u64, 0u64);
    for i in 1..=n {
        if i % 97 == 0 {
            text.push(b'\n');
            line += 1;
        }
        let info = if i == n / 2 { format!("XX={}", "A".repeat(1_500_000)) } else { format!("DP={i}") };
        let l = format!("chr1\t{i}\t.\tA\tC\t.\t.\t{info}\tGT:DP\t0/1:{i}\t1|1:.");
        text.extend_from_slice(l.as_bytes());
        text.extend_from_slice(if i % 13 == 0 { b"\r\n" } else { b"\n" });
        record += 1;
        want.push((line, record, i, l.len()));
        line += 1;
    }
    text.pop(); // no final newline
    (text, want)
}

#[test]
fn line_numbers_across_chunks_and_threads() {
    let (text, want) = numbered(3000);
    for chunk in [1, 5000, 1 << 20] {
        let opts = ReaderOpts { threads: 1, chunk };
        let mut r = Reader::from_reader(Cursor::new(text.clone()), &opts).unwrap();
        let mut got = Vec::new();
        while let Some(v) = r.next().unwrap() {
            got.push((v.line_no(), v.record_no(), v.pos(), v.line().len()));
        }
        assert_eq!(got, want, "sequential, chunk {chunk}");
        for threads in [1, 4] {
            let mut r = Reader::from_reader(Cursor::new(text.clone()), &opts).unwrap();
            // a few records one at a time, then the rest in parallel
            let mut got = Vec::new();
            for _ in 0..5 {
                let v = r.next().unwrap().unwrap();
                got.push((v.line_no(), v.record_no(), v.pos(), v.line().len()));
            }
            r.par_chunks(
                vec![(); threads],
                |_, recs: &mut Records<'_>| {
                    let mut out = Vec::new();
                    while let Some(v) = recs.next()? {
                        out.push((v.line_no(), v.record_no(), v.pos(), v.line().len()));
                    }
                    Ok(out)
                },
                |o| {
                    got.extend(o);
                    Ok(())
                },
            )
            .unwrap();
            assert_eq!(got, want, "{threads} threads, chunk {chunk}");
        }
    }
}

#[test]
fn errors_carry_the_line_number_in_parallel() {
    let (mut text, _) = numbered(2000);
    // break record 1500 (line 8 + 1499, after 15 empty lines)
    let at = text.windows(9).position(|w| w == b"\t1500\t.\tA").unwrap();
    text[at + 1] = b'x';
    let mut r = Reader::from_reader(Cursor::new(text), &ReaderOpts { threads: 1, chunk: 4096 }).unwrap();
    let e = r.par_map(vec![(); 3], |_, v| Ok(v.pos()), |_| Ok(())).unwrap_err();
    assert!(format!("{e:#}").contains("line 1522: POS 'x500'"), "{e:#}");
}

#[test]
fn compressed_input() {
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join("reader_bgzf");
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("x.vcf.gz");
    let mut h = Header::new();
    let c = h.contig("chr1", Some(10_000)).unwrap();
    let dp = h.std_info("DP").unwrap();
    let gt = h.std_format("GT").unwrap();
    h.sample("a").unwrap();
    let mut w = Writer::create(&path, h, &WriterOpts::default()).unwrap();
    let mut rec = Record::new();
    for i in 1..=5000u32 {
        rec.clear();
        rec.set_pos(c, i as u64);
        rec.set_alleles(b"A", &[b"G"]).unwrap();
        rec.info_int(dp, i as i32);
        rec.set_format(&[gt]);
        rec.gt(&[Some(0), Some(i % 2)], i % 3 == 0);
        w.write(&rec).unwrap();
    }
    w.finish().unwrap();
    assert_eq!(&std::fs::read(&path).unwrap()[..4], [0x1f, 0x8b, 8, 4], "BGZF");
    let mut r = Reader::open(&path, &ReaderOpts { threads: 2, chunk: 1 << 16 }).unwrap();
    let mut g = Genotypes::new();
    let mut n = 0u32;
    while let Some(v) = r.next().unwrap() {
        n += 1;
        assert_eq!(v.info(b"DP").unwrap().int(), Some(n as i32));
        v.genotypes(&mut g).unwrap();
        assert_eq!(g.sample(0).count(1), Some(n % 2));
        assert_eq!(g.sample(0).phased(1), n.is_multiple_of(3));
    }
    assert_eq!(n, 5000);
    std::fs::remove_dir_all(&dir).unwrap();
}
