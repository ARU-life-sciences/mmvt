//! `--write-index` and `WriterOpts::write_index` against what bcftools 1.25
//! writes (tests/data/index, from dev/index/fixtures.sh), and the index
//! builder's push API.
#![cfg(feature = "cli")]

use mmvt::index::{IndexBuilder, IndexFormat};
use std::path::{Path, PathBuf};
use std::process::Command;

fn mmvt() -> Command {
    let mut c = Command::new(env!("CARGO_BIN_EXE_mmvt"));
    c.env_remove("MM_NO_PROVENANCE").env_remove("MM_LOG").env("MM_PROGRESS", "never");
    c
}

fn data(f: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/index").join(f)
}

/// A fresh directory for one test's output.
fn dir(name: &str) -> PathBuf {
    let d = Path::new(env!("CARGO_TARGET_TMPDIR")).join("index").join(name);
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

fn text(b: &[u8]) -> String {
    String::from_utf8_lossy(b).into_owned()
}

fn same(got: &Path, want: &Path) {
    let (g, w) = (std::fs::read(got).unwrap(), std::fs::read(want).unwrap());
    assert!(g == w, "{} differs from {} ({} and {} bytes)", got.display(), want.display(), g.len(), w.len());
}

/// What the BGZF blocks of `file` hold, with each block's offset in the file.
fn blocks(file: &Path) -> Vec<(u64, Vec<u8>)> {
    let b = std::fs::read(file).unwrap();
    let mut out = Vec::new();
    let mut at = 0usize;
    let mut d = libdeflater::Decompressor::new();
    while at < b.len() {
        let size = u16::from_le_bytes([b[at + 16], b[at + 17]]) as usize + 1;
        let isize = u32::from_le_bytes(b[at + size - 4..at + size].try_into().unwrap()) as usize;
        let mut plain = vec![0; isize];
        d.deflate_decompress(&b[at + 18..at + size - 8], &mut plain).unwrap();
        out.push((at as u64, plain));
        at += size;
    }
    out
}

#[test]
fn view_writes_bcftools_data_and_index_at_any_thread_count() {
    let d = dir("view");
    for x in ["rg1", "rg4", "many12", "bcf85"] {
        let input = if x == "bcf85" { data("bcf85.vcf") } else { data(&format!("{x}.vcf.gz")) };
        for (ty, fmt, ext, ix) in [("z", "csi", "vcf.gz", "csi"), ("z", "tbi", "vcf.gz", "tbi"), ("b", "csi", "bcf", "csi"), ("b", "tbi", "bcf", "csi")] {
            let want = data(&format!("{x}.out.{ext}"));
            let want_ix = data(&format!("{x}.out.{ext}.{ix}"));
            for j in ["1", "4"] {
                let out = d.join(format!("{x}.{fmt}.{j}.{ext}"));
                let o = mmvt()
                    .args(["view", "--quiet", "--no-provenance", "-j", j, "-O", ty, &format!("--write-index={fmt}"), "-o"])
                    .arg(&out)
                    .arg(&input)
                    .output()
                    .unwrap();
                let what = format!("{x} -O {ty} --write-index={fmt} -j {j}");
                let got_ix = PathBuf::from(format!("{}.{ix}", out.display()));
                if want_ix.exists() {
                    assert!(o.status.success(), "{what}: {}", text(&o.stderr));
                    same(&out, &want);
                    same(&got_ix, &want_ix);
                } else {
                    assert_eq!(o.status.code(), Some(1), "{what}: bcftools fails");
                    assert!(!got_ix.exists(), "{what}: no index");
                }
            }
        }
    }
}

/// bcftools keeps a record's rlen when `view -G` or `-s` drops the
/// sample whose FORMAT/LEN set it: the index follows it, not the text.
#[test]
fn view_keeps_a_gvcf_blocks_span_when_its_samples_go() {
    let d = dir("gvcf");
    for (fmt, ix) in [("csi", "csi"), ("tbi", "tbi")] {
        let out = d.join(format!("g.{fmt}.vcf.gz"));
        let o = mmvt().args(["view", "--quiet", "--no-provenance", "-G", "-Oz", &format!("--write-index={fmt}"), "-o"]).arg(&out).arg(data("gvcf.vcf")).output().unwrap();
        assert!(o.status.success(), "{}", text(&o.stderr));
        same(&out, &data("gvcfG.out.vcf.gz"));
        same(Path::new(&format!("{}.{ix}", out.display())), &data(&format!("gvcfG.out.vcf.gz.{ix}")));
    }
}

/// gvcfG.bcf is gvcf.vcf through `bcftools view -G -Ob`: its gVCF block keeps
/// the rlen of a FORMAT/LEN it no longer has. bcftools indexes a record it
/// leaves alone by the rlen it read, so view, `norm -d`, `norm -m-` and
/// `norm -f` of it all write gvcfG.out.vcf.gz's index, not the text's.
#[test]
fn norm_indexes_a_bcf_record_by_the_rlen_it_was_read_with() {
    let d = dir("gvcf-bcf");
    let reference = d.join("ref.fa");
    let mut fa = b">chr1\n".to_vec();
    for _ in 0..200_001 / 60 + 1 {
        fa.extend_from_slice(&[b'A'; 60]);
        fa.push(b'\n');
    }
    std::fs::write(&reference, fa).unwrap();
    let r = reference.to_str().unwrap();
    for (name, args) in [("view", vec!["view"]), ("d", vec!["norm", "-d", "exact"]), ("m", vec!["norm", "-m-"]), ("f", vec!["norm", "-f", r])] {
        let out = d.join(format!("{name}.vcf.gz"));
        let o = mmvt().args(&args).args(["--quiet", "--no-provenance", "-Oz", "-W", "-o"]).arg(&out).arg(data("gvcfG.bcf")).output().unwrap();
        assert!(o.status.success(), "{name}: {}", text(&o.stderr));
        same(&out, &data("gvcfG.out.vcf.gz"));
        same(Path::new(&format!("{}.csi", out.display())), &data("gvcfG.out.vcf.gz.csi"));
    }
}

/// `concat -a` reads records with their samples: with -G a gVCF block keeps
/// the rlen of the FORMAT/LEN it loses, and the index follows it (as for
/// BCF input); plain concat reads a VCF's first eight columns, so the
/// text's rlen. The data are the same.
#[test]
fn concat_g_indexes_by_the_rlen_read_before_the_samples_go() {
    let d = dir("concat-g");
    let (vz, vb) = (d.join("g.vcf.gz"), d.join("g.bcf"));
    for (out, ty) in [(&vz, "z"), (&vb, "b")] {
        let o = mmvt().args(["view", "--quiet", "--no-provenance", "-W", "-O", ty, "-o"]).arg(out).arg(data("gvcf.vcf")).output().unwrap();
        assert!(o.status.success(), "{}", text(&o.stderr));
    }
    let a: &[&str] = &["-a", "-D", "-G"];
    let g: &[&str] = &["-G"];
    let cases: [(&str, &[&str], Vec<&PathBuf>, &str); 4] = [
        ("a", a, vec![&vz, &vz], "gvcfGa.out.vcf.gz.csi"),
        ("ab", a, vec![&vb, &vb], "gvcfGa.out.vcf.gz.csi"),
        ("plain", g, vec![&vz], "gvcfGc.out.vcf.gz.csi"),
        ("plainb", g, vec![&vb], "gvcfGa.out.vcf.gz.csi"),
    ];
    for (name, args, inputs, want) in cases {
        for j in ["1", "3"] {
            let out = d.join(format!("{name}.{j}.vcf.gz"));
            let o = mmvt().arg("concat").args(args).args(["--quiet", "--no-provenance", "-j", j, "-Oz", "-W", "-o"]).arg(&out).args(inputs.iter()).output().unwrap();
            assert!(o.status.success(), "{name}: {}", text(&o.stderr));
            same(&out, &data("gvcfGa.out.vcf.gz"));
            same(Path::new(&format!("{}.csi", out.display())), &data(want));
        }
    }
}

/// The BGZF blocks of a BCF file after its header's (which ends a block).
fn record_blocks(file: &Path) -> Vec<u8> {
    let b = std::fs::read(file).unwrap();
    let bl = blocks(file);
    let mut plain = Vec::new();
    for (i, (_, p)) in bl.iter().enumerate() {
        plain.extend_from_slice(p);
        if plain.len() >= 9 && plain.len() >= 9 + u32::from_le_bytes(plain[5..9].try_into().unwrap()) as usize {
            return b[bl.get(i + 1).map_or(b.len(), |x| x.0 as usize)..].to_vec();
        }
    }
    panic!("{}: no header end", file.display())
}

/// undecl.vcf uses an INFO name and a contig its header lacks (BCF-03's
/// case). `bcftools norm -Ob -W` writes the header it started with, mmvt
/// the same records under a header with htslib's lines for them, written
/// again at the end: the index is bcftools' with every offset moved by the
/// header's growth, which is what `bcftools index` makes of mmvt's file.
/// Where bcftools refuses (view to BCF, norm to VCF) and mmvt writes, the
/// index is what `bcftools index` and `tabix` make of mmvt's file.
#[test]
fn an_index_follows_the_header_names_missing_from_it_make() {
    let d = dir("undeclared");
    let cases: [(&str, &[&str], &str, &str); 5] = [
        ("norm.bcf", &["norm", "-m-", "-Ob", "-W"], "bcf.csi", "undecl.norm.bcf.csi"),
        ("view.bcf", &["view", "-Ob", "-W"], "bcf.csi", "undecl.view.bcf.csi"),
        ("normz.vcf.gz", &["norm", "-m-", "-Oz", "-W"], "vcf.gz.csi", "undecl.normz.vcf.gz.csi"),
        ("normt.vcf.gz", &["norm", "-m-", "-Oz", "--write-index=tbi"], "vcf.gz.tbi", "undecl.normz.vcf.gz.tbi"),
        ("normb.bcf", &["norm", "-m-", "-Ob", "--write-index=tbi"], "bcf.csi", "undecl.norm.bcf.csi"),
    ];
    for (name, args, ix, want) in cases {
        for j in ["1", "3"] {
            let out = d.join(format!("{j}.{name}"));
            let o = mmvt().args(args).args(["--quiet", "--no-provenance", "-j", j, "-o"]).arg(&out).arg(data("undecl.vcf")).output().unwrap();
            assert!(o.status.success(), "{name}: {}", text(&o.stderr));
            let ext = ix.rsplit('.').next().unwrap();
            same(Path::new(&format!("{}.{ext}", out.display())), &data(want));
            if name.starts_with("norm") && name.ends_with(".bcf") {
                // the records are bcftools', block for block, after a longer header
                assert_eq!(record_blocks(&out), record_blocks(&data("undecl.norm.b.bcf")), "{name}");
                assert!(std::fs::metadata(&out).unwrap().len() > std::fs::metadata(data("undecl.norm.b.bcf")).unwrap().len());
            }
        }
    }
}

#[test]
fn sort_concat_and_convert_index_as_view_does() {
    let d = dir("others");
    let input = data("rg1.vcf.gz");
    for (ty, ext) in [("z", "vcf.gz"), ("b", "bcf")] {
        let want = data(&format!("rg1.out.{ext}"));
        let want_ix = data(&format!("rg1.out.{ext}.csi"));
        let out = d.join(format!("concat.{ext}"));
        let o = mmvt().args(["concat", "--quiet", "--no-provenance", "-j", "3", "-O", ty, "-W", "-o"]).arg(&out).arg(&input).output().unwrap();
        assert!(o.status.success(), "concat: {}", text(&o.stderr));
        same(&out, &want);
        same(Path::new(&format!("{}.csi", out.display())), &want_ix);
        // sort breaks ties of position in its own order: its index is the
        // one view writes for the same records
        let out = d.join(format!("sort.{ext}"));
        let o = mmvt().args(["sort", "--quiet", "--no-provenance", "-j", "3", "-O", ty, "-W", "-o"]).arg(&out).arg(&input).output().unwrap();
        assert!(o.status.success(), "sort: {}", text(&o.stderr));
        let again = d.join(format!("sort.view.{ext}"));
        let o = mmvt().args(["view", "--quiet", "--no-provenance", "-O", ty, "-W", "-o"]).arg(&again).arg(&out).output().unwrap();
        assert!(o.status.success(), "view: {}", text(&o.stderr));
        same(&out, &again);
        same(Path::new(&format!("{}.csi", out.display())), Path::new(&format!("{}.csi", again.display())));
        // the library's conversion
        let out = d.join(format!("lib.{ext}"));
        let opts = mmvt::NormOpts {
            threads: 2,
            bcf: Some(ty == "b"),
            bgzf: Some(true),
            level: mmvt::bcf::htslib_level(6),
            write_index: Some(IndexFormat::Csi),
            ..mmvt::NormOpts::default()
        };
        mmvt::convert_file(&input, &out, &opts).unwrap();
        same(&out, &want);
        same(Path::new(&format!("{}.csi", out.display())), &want_ix);
    }
}

#[test]
fn the_writer_indexes_what_it_writes_as_view_does() {
    let d = dir("writer");
    let mut h = mmvt::Header::new();
    for (name, len) in [("chr1", 3_000_000u64), ("chr2", 50_000), ("chrM", 16_569)] {
        h.contig(name, Some(len)).unwrap();
    }
    let ids: Vec<_> = ["chr1", "chr2", "chrM"].iter().map(|c| h.contig_id(c).unwrap()).collect();
    for (bcf, ext) in [(false, "vcf.gz"), (true, "bcf")] {
        for fmt in [IndexFormat::Csi, IndexFormat::Tbi] {
            // (htslib's default level, as the command's; the Writer's is libdeflate's 6)
            let level = mmvt::bcf::htslib_level(6);
            let opts = mmvt::WriterOpts { bcf: Some(bcf), write_index: Some(fmt), threads: 3, level, ..mmvt::WriterOpts::default() };
            let out = d.join(format!("w.{}.{ext}", fmt.ext()));
            let plain = d.join(format!("w.{}.{ext}.vcf", fmt.ext()));
            let mut w = mmvt::Writer::create(&out, h.clone(), &opts).unwrap();
            let mut p = mmvt::Writer::create(&plain, h.clone(), &mmvt::WriterOpts::default()).unwrap();
            let mut r = mmvt::Record::new();
            for (i, &c) in ids.iter().enumerate() {
                for k in 0..4000u64 {
                    r.clear();
                    r.set_pos(c, 1 + k * 37 * (i as u64 + 1));
                    let long = vec![b'A'; 1 + (k as usize * 7) % 30];
                    r.set_alleles(&long, &[b"T"]).unwrap();
                    w.write(&r).unwrap();
                    p.write(&r).unwrap();
                }
            }
            w.finish().unwrap();
            p.finish().unwrap();
            // the same records through `mmvt view --write-index`
            let again = d.join(format!("v.{}.{ext}", fmt.ext()));
            let ty = if bcf { "b" } else { "z" };
            let o = mmvt()
                .args(["view", "--quiet", "--no-provenance", "-O", ty, &format!("--write-index={}", fmt.ext()), "-o"])
                .arg(&again)
                .arg(&plain)
                .output()
                .unwrap();
            assert!(o.status.success(), "{}", text(&o.stderr));
            same(&out, &again);
            let ix = if bcf { "csi" } else { fmt.ext() };
            same(Path::new(&format!("{}.{ix}", out.display())), Path::new(&format!("{}.{ix}", again.display())));
        }
    }
    // a writer to a stream can't index
    let opts = mmvt::WriterOpts { write_index: Some(IndexFormat::Csi), ..mmvt::WriterOpts::default() };
    assert!(mmvt::Writer::to_writer(Box::new(std::io::sink()), true, h, &opts).is_err());
}

/// The push API alone gives bcftools' index from the records' offsets in
/// bcftools' file: many sequences, lines longer than a block.
#[test]
fn the_builder_rebuilds_bcftools_index_from_offsets() {
    let file = data("many12.out.vcf.gz");
    let bl = blocks(&file);
    let text_of = |b: &[(u64, Vec<u8>)]| b.iter().flat_map(|(_, p)| p.clone()).collect::<Vec<u8>>();
    let all = text_of(&bl);
    // the header's lengths, for the CSI's depth
    let lengths: Vec<u64> = all
        .split(|&c| c == b'\n')
        .take_while(|l| l.starts_with(b"##"))
        .filter_map(|l| {
            let l = std::str::from_utf8(l).ok()?.strip_prefix("##contig=<")?;
            l.split(',').find_map(|f| f.strip_prefix("length="))?.trim_end_matches('>').parse().ok()
        })
        .collect();
    // a virtual offset for every byte boundary of the data: a line that ends
    // at the end of a block ends at the start of the next
    let mut voff_at = Vec::with_capacity(all.len() + 1);
    for (k, (coff, plain)) in bl.iter().enumerate() {
        for i in 0..plain.len() {
            voff_at.push(if i == 0 && k > 0 { coff << 16 } else { (coff << 16) | i as u64 });
        }
    }
    voff_at.push(bl.last().unwrap().0 << 16);
    let header_len = all.split(|&c| c == b'\n').take_while(|l| l.starts_with(b"#")).map(|l| l.len() + 1).sum::<usize>();
    for (fmt, depth) in [(IndexFormat::Csi, mmvt::index::build::vcf_csi_settings(lengths.iter().copied()).1), (IndexFormat::Tbi, 5)] {
        let mut b = IndexBuilder::new(fmt, 14, depth, voff_at[header_len]).tabix(mmvt::index::build::vcf_tabix_conf());
        let mut at = header_len;
        for line in all[header_len..].split(|&c| c == b'\n').filter(|l| !l.is_empty()) {
            let f: Vec<&[u8]> = line.splitn(5, |&c| c == b'\t').collect();
            let pos: i64 = text(f[1]).parse::<i64>().unwrap() - 1;
            let info_end = line.split(|&c| c == b'\t').nth(7).and_then(|i| text(i).strip_prefix("END=").map(|e| e.parse::<i64>().unwrap()));
            // htslib's rlen: INFO/END when past POS, else the length of REF
            let end = match info_end {
                Some(e) if e > pos => e,
                _ => pos + f[3].len() as i64,
            };
            at += line.len() + 1;
            b.push_name(f[0], pos, end, voff_at[at]).unwrap();
        }
        let got = mmvt::index::build::compress(&b.finish(voff_at[at]));
        let want = std::fs::read(data(&format!("many12.out.vcf.gz.{}", fmt.ext()))).unwrap();
        assert!(got == want, "{fmt:?} index differs ({} and {} bytes)", got.len(), want.len());
    }
}

/// BCF from VCF to a pipe holds its header back (32 chunks) until it knows
/// the names missing from it; with -W to a FIFO the header goes out in the
/// middle of the run, and the data and index are those written to a file.
#[cfg(unix)]
#[test]
fn bcf_held_back_for_a_pipe_is_indexed_as_the_file_is() {
    use std::fmt::Write as _;
    let d = dir("held");
    let mut vcf = String::from("##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000000>\n");
    vcf.push_str("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n");
    for i in 1..=10_000u32 {
        let info = if i % 5000 == 50 { "EARLY=1" } else { "." };
        let alt = if i % 7 == 0 { "C,G" } else { "C" };
        writeln!(vcf, "chr1\t{}\t.\tA\t{alt}\t50\tPASS\t{info}", i * 10).unwrap();
    }
    let input = d.join("in.vcf");
    std::fs::write(&input, vcf).unwrap();
    for args in [&["view"][..], &["norm", "-m-"]] {
        let file = d.join("file.bcf");
        let o = mmvt().args(args).args(["--quiet", "--no-provenance", "-Ob", "-W", "-o"]).arg(&file).arg(&input).output().unwrap();
        assert!(o.status.success(), "{args:?}: {}", text(&o.stderr));
        let fifo = d.join("fifo.bcf");
        let _ = std::fs::remove_file(&fifo);
        let _ = std::fs::remove_file(d.join("fifo.bcf.csi"));
        assert!(Command::new("mkfifo").arg(&fifo).status().unwrap().success());
        let reader = {
            let fifo = fifo.clone();
            std::thread::spawn(move || std::fs::read(fifo).unwrap())
        };
        let o = mmvt()
            .args(args)
            .args(["--quiet", "--no-provenance", "-j", "3", "--chunk-bytes", "4096", "-Ob", "-W", "-o"])
            .arg(&fifo)
            .arg(&input)
            .output()
            .unwrap();
        let got = reader.join().unwrap();
        assert!(o.status.success(), "{args:?}: {}", text(&o.stderr));
        assert!(got == std::fs::read(&file).unwrap(), "{args:?}: the FIFO's data differ from the file's");
        same(&d.join("fifo.bcf.csi"), &d.join("file.bcf.csi"));
    }
}

#[test]
fn bcf_85_a_contig_that_comes_back_is_indexed_twice_with_a_warning() {
    let d = dir("bcf85");
    let out = d.join("o.vcf.gz");
    let o = mmvt().args(["view", "--no-provenance", "-Oz", "-W", "-o"]).arg(&out).arg(data("bcf85.vcf")).output().unwrap();
    assert!(o.status.success(), "{}", text(&o.stderr));
    assert!(text(&o.stderr).contains("chr1 comes back after other sequences") && text(&o.stderr).contains("(BCF-85)"), "{}", text(&o.stderr));
    same(&out, &data("bcf85.out.vcf.gz"));
    same(Path::new(&format!("{}.csi", out.display())), &data("bcf85.out.vcf.gz.csi"));
    // a query through it finds only chr1's first block, as bcftools' does
    let o = mmvt().args(["view", "--quiet", "--no-provenance", "-r", "chr1"]).arg(&out).output().unwrap();
    assert!(o.status.success(), "{}", text(&o.stderr));
    let recs: Vec<String> = text(&o.stdout).lines().filter(|l| !l.starts_with('#')).map(str::to_string).collect();
    assert_eq!(recs, ["chr1\t300\t.\tA\tC\t.\t.\t."]);
    // BCF: refused, as htslib refuses it
    let o = mmvt().args(["view", "--quiet", "-Ob", "-W", "-o"]).arg(d.join("o.bcf")).arg(data("bcf85.vcf")).output().unwrap();
    assert_eq!(o.status.code(), Some(1));
    assert!(text(&o.stderr).contains("Chromosome blocks not continuous"), "{}", text(&o.stderr));
    assert!(!d.join("o.bcf.csi").exists());
}

#[test]
fn what_cannot_be_indexed_is_refused_before_writing() {
    let d = dir("refused");
    let input = data("rg1.vcf.gz");
    let cases: [(&[&str], &str, &str); 6] = [
        (&["view", "-Oz", "-W"], "", "not stdout"),
        (&["view", "-Ov", "-W", "-o"], "a.vcf", "compressed output"),
        (&["view", "-Ou", "-W", "-o"], "a.bcf", "compressed output"),
        (&["sort", "-W", "-o"], "a.vcf", "compressed output"),
        (&["norm", "-d", "exact", "-W", "-o"], "a.txt", "compressed output"),
        (&["concat", "-n", "-Oz", "-W", "-o"], "a.vcf.gz", "cannot --write-index in the --naive mode"),
    ];
    for (args, out, says) in cases {
        let mut c = mmvt();
        c.args(args);
        if !out.is_empty() {
            c.arg(d.join(out));
        }
        let o = c.arg(&input).output().unwrap();
        assert_eq!(o.status.code(), Some(2), "{args:?}: {}", text(&o.stderr));
        assert!(text(&o.stderr).contains(says), "{args:?}: {}", text(&o.stderr));
        assert!(out.is_empty() || !d.join(out).exists(), "{args:?}: nothing written");
    }
    let o = mmvt().args(["view", "-Oz", "--write-index=bai", "-o"]).arg(d.join("b.vcf.gz")).arg(&input).output().unwrap();
    assert_eq!(o.status.code(), Some(2));
    // -W takes its format only after '=': `-W tbi` is a file name
    let o = mmvt().args(["view", "-Oz", "-W", "tbi", "-o"]).arg(d.join("c.vcf.gz")).output().unwrap();
    assert_ne!(o.status.code(), Some(0));
    // unsorted: htslib's message, no index
    let unsorted = d.join("u.vcf");
    std::fs::write(
        &unsorted,
        "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
         chr1\t300\t.\tA\tC\t.\t.\t.\nchr1\t200\t.\tA\tC\t.\t.\t.\n",
    )
    .unwrap();
    for (ty, ext) in [("z", "vcf.gz"), ("b", "bcf")] {
        let out = d.join(format!("u.{ext}"));
        let o = mmvt().args(["view", "--quiet", "-O", ty, "-W", "-o"]).arg(&out).arg(&unsorted).output().unwrap();
        assert_eq!(o.status.code(), Some(1));
        assert!(text(&o.stderr).contains("Unsorted positions on sequence #1: 300 followed by 200"), "{}", text(&o.stderr));
        assert!(!Path::new(&format!("{}.csi", out.display())).exists());
    }
}

#[test]
fn idx_names_place_the_index_as_htslib_does() {
    let d = dir("idx");
    let input = data("rg1.vcf.gz");
    // ##idx## with a .tbi name: tabix for VCF, CSI for BCF
    let o = mmvt().args(["view", "--quiet", "--no-provenance", "-Oz", "-W", "-o"]).arg(format!("{}##idx##{}", d.join("a.vcf.gz").display(), d.join("a.tbi").display())).arg(&input).output().unwrap();
    assert!(o.status.success(), "{}", text(&o.stderr));
    same(&d.join("a.vcf.gz"), &data("rg1.out.vcf.gz"));
    same(&d.join("a.tbi"), &data("rg1.out.vcf.gz.tbi"));
    let o = mmvt().args(["view", "--quiet", "--no-provenance", "-Ob", "-W", "-o"]).arg(format!("{}##idx##{}", d.join("b.bcf").display(), d.join("b.tbi").display())).arg(&input).output().unwrap();
    assert!(o.status.success(), "{}", text(&o.stderr));
    same(&d.join("b.tbi"), &data("rg1.out.bcf.csi"));
    // a name not ending .tbi keeps the format asked for: tabix in c.csi, as bcftools writes it
    let o = mmvt().args(["view", "--quiet", "--no-provenance", "-Oz", "--write-index=tbi", "-o"]).arg(format!("{}##idx##{}", d.join("c.vcf.gz").display(), d.join("c.csi").display())).arg(&input).output().unwrap();
    assert!(o.status.success(), "{}", text(&o.stderr));
    same(&d.join("c.csi"), &data("rg1.out.vcf.gz.tbi"));
}
