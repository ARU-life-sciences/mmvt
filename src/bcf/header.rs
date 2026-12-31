//! The header of a BCF (or of a VCF on its way into BCF) as htslib 1.25
//! builds it: its lines, parsed and kept in order with duplicates dropped,
//! the dictionaries that BCF records refer to by number (FILTER, INFO and
//! FORMAT names share one; contigs have their own), the samples, and the
//! VCF version. A port of `bcf_hdr_parse` and the functions it calls.

use anyhow::{Result, bail};
use std::collections::{HashMap, HashSet};
use std::hash::{BuildHasherDefault, Hasher};

pub(crate) const HL_FLT: u32 = 0;
pub(crate) const HL_INFO: u32 = 1;
pub(crate) const HL_FMT: u32 = 2;
const HL_CTG: u32 = 3;
const HL_STR: u32 = 4;
const HL_GEN: u32 = 5;

/// htslib's `VCF44`: VCFv4.4 as a number.
pub(crate) const VCF44: u32 = 4_004_000;
/// What htslib assumes when there is no usable `##fileformat` line.
const VCF_DEF: u32 = 4_002_000;

/// The type of an INFO or FORMAT field, as its header line declares it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum TagType {
    /// `Type=Flag`
    Flag,
    /// `Type=Integer`
    Integer,
    /// `Type=Float`
    Float,
    /// `Type=String` or `Type=Character` (or a type htslib doesn't know)
    String,
}

/// How many values an INFO or FORMAT field has, as its header line
/// declares it (`Number=`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum TagNumber {
    /// a number
    Fixed(u32),
    /// `.`
    Var,
    /// one per ALT allele
    A,
    /// one per genotype
    G,
    /// one per allele
    R,
    /// FORMAT only (VCF 4.4 and later): `P`, `LA`, `LG`, `LR`, `M`
    P,
    /// `LA`
    LA,
    /// `LG`
    LG,
    /// `LR`
    LR,
    /// `M`
    M,
}

/// An INFO or FORMAT declaration.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct TagDef {
    pub ty: TagType,
    pub number: TagNumber,
}

impl TagDef {
    /// From htslib's packed info word (`num << 12 | var << 8 | type << 4 | hl`).
    fn from_word(w: u32) -> TagDef {
        let ty = match (w >> 4) & 0xf {
            0 => TagType::Flag,
            1 => TagType::Integer,
            2 => TagType::Float,
            _ => TagType::String,
        };
        let number = match (w >> 8) & 0xf {
            0 => TagNumber::Fixed(w >> 12),
            2 => TagNumber::A,
            3 => TagNumber::G,
            4 => TagNumber::R,
            5 => TagNumber::P,
            6 => TagNumber::LA,
            7 => TagNumber::LG,
            8 => TagNumber::LR,
            9 => TagNumber::M,
            _ => TagNumber::Var,
        };
        TagDef { ty, number }
    }
}

/// One header line (htslib's `bcf_hrec_t`).
#[derive(Clone, Debug)]
struct Hrec {
    kind: u32,
    key: Vec<u8>,
    /// a generic line's value (`##key=value`); None for a structured line
    value: Option<Vec<u8>>,
    keys: Vec<Vec<u8>>,
    /// values as written, quotes kept
    vals: Vec<Vec<u8>>,
}

impl Hrec {
    fn set_kind(&mut self) {
        self.kind = match self.key.as_slice() {
            b"contig" => HL_CTG,
            b"INFO" => HL_INFO,
            b"FILTER" => HL_FLT,
            b"FORMAT" => HL_FMT,
            _ if !self.keys.is_empty() => HL_STR,
            _ => HL_GEN,
        };
    }

    /// `bcf_hrec_find_key`: ignores case.
    fn find_key(&self, k: &[u8]) -> Option<usize> {
        self.keys.iter().position(|x| x.eq_ignore_ascii_case(k))
    }

    fn add_idx(&mut self, id: usize) {
        self.keys.push(b"IDX".to_vec());
        self.vals.push(id.to_string().into_bytes());
    }

    /// `_bcf_hrec_format`: IDX left out unless for BCF.
    fn format(&self, is_bcf: bool, out: &mut Vec<u8>) {
        out.extend_from_slice(b"##");
        out.extend_from_slice(&self.key);
        out.push(b'=');
        match &self.value {
            Some(v) => out.extend_from_slice(v),
            None => {
                out.push(b'<');
                let mut n = 0;
                for (k, v) in self.keys.iter().zip(&self.vals) {
                    if !is_bcf && k == b"IDX" {
                        continue;
                    }
                    if n > 0 {
                        out.push(b',');
                    }
                    out.extend_from_slice(k);
                    out.push(b'=');
                    out.extend_from_slice(v);
                    n += 1;
                }
                out.push(b'>');
            }
        }
        out.push(b'\n');
    }
}

/// An entry of the FILTER/INFO/FORMAT dictionary.
#[derive(Clone, Debug)]
struct IdEntry {
    name: Vec<u8>,
    /// htslib's info words for FILTER, INFO and FORMAT (15 when not declared as that)
    info: [u32; 3],
}

#[derive(Clone, Debug)]
struct Contig {
    name: Vec<u8>,
    len: u64,
}

/// rustc's FxHash: fast on short keys such as tag and contig names, which
/// are looked up for every field of every record encoded.
#[derive(Default, Clone, Copy)]
pub(crate) struct FxHasher(u64);

const FX_K: u64 = 0x517c_c1b7_2722_0a95;

impl FxHasher {
    #[inline]
    fn add(&mut self, w: u64) {
        self.0 = (self.0.rotate_left(5) ^ w).wrapping_mul(FX_K);
    }
}

impl Hasher for FxHasher {
    #[inline]
    fn write(&mut self, mut b: &[u8]) {
        while b.len() >= 8 {
            self.add(u64::from_le_bytes([b[0], b[1], b[2], b[3], b[4], b[5], b[6], b[7]]));
            b = &b[8..];
        }
        if b.len() >= 4 {
            self.add(u32::from_le_bytes([b[0], b[1], b[2], b[3]]) as u64);
            b = &b[4..];
        }
        for &x in b {
            self.add(x as u64);
        }
    }
    #[inline]
    fn write_usize(&mut self, i: usize) {
        self.add(i as u64);
    }
    #[inline]
    fn finish(&self) -> u64 {
        self.0
    }
}

type FxMap<K, V> = HashMap<K, V, BuildHasherDefault<FxHasher>>;

/// A BCF header. See the [module docs](crate::bcf).
#[derive(Clone, Debug)]
pub struct BcfHeader {
    hrecs: Vec<Hrec>,
    /// `##key=value` and `##key=<ID=x>` strings already present
    generic: HashSet<Vec<u8>>,
    /// by number (boxed: an IDX far past the others leaves every number
    /// below it empty, and an empty one takes 8 bytes)
    ids: Vec<Option<Box<IdEntry>>>,
    id_map: FxMap<Vec<u8>, usize>,
    ctgs: Vec<Option<Box<Contig>>>,
    ctg_map: FxMap<Vec<u8>, usize>,
    samples: Vec<Vec<u8>>,
    sample_set: HashSet<Vec<u8>>,
    /// from the last `##fileformat` line added; 0 if none
    version: u32,
    /// what htslib would have warned about
    warnings: Vec<String>,
    /// END's and SVLEN's numbers, looked up for every record's length
    end_id: Option<usize>,
    svlen_id: Option<usize>,
}

impl BcfHeader {
    fn empty() -> BcfHeader {
        BcfHeader {
            hrecs: Vec::new(),
            generic: HashSet::new(),
            ids: Vec::new(),
            id_map: FxMap::default(),
            ctgs: Vec::new(),
            ctg_map: FxMap::default(),
            samples: Vec::new(),
            sample_set: HashSet::new(),
            version: 0,
            warnings: Vec::new(),
            end_id: None,
            svlen_id: None,
        }
    }

    /// Parses header text (`##` lines and the `#CHROM` line), as htslib's
    /// `bcf_hdr_parse` does: lines it can't parse are passed over, a
    /// `##FILTER=<ID=PASS,...>` line is added second if there is none,
    /// duplicates are dropped, and every FILTER, INFO, FORMAT and contig
    /// line gets an `IDX` (its number in the dictionary). Text after a NUL
    /// is ignored (BCF ends its header text with one).
    pub fn parse(text: &[u8]) -> Result<BcfHeader> {
        let text = match memchr::memchr(0, text) {
            Some(i) => &text[..i],
            None => text,
        };
        let mut h = BcfHeader::empty();
        let (first, _) = parse_line(text);
        if !first.as_ref().is_some_and(|r| r.key.eq_ignore_ascii_case(b"fileformat")) {
            h.warnings.push("the first line should be ##fileformat".to_string());
        }
        if let Some(r) = first {
            h.add_hrec(r)?;
        }
        let (pass, _) = parse_line(b"##FILTER=<ID=PASS,Description=\"All filters passed\">");
        h.add_hrec(pass.expect("the PASS line parses"))?;
        let mut p = 0;
        loop {
            let len = loop {
                let (r, len) = parse_line(&text[p..]);
                match r {
                    Some(r) => {
                        h.add_hrec(r)?;
                        p += len;
                    }
                    None => break len,
                }
            };
            if len > 0 {
                // a malformed ## line, passed over
                p += len;
                continue;
            }
            let rest = &text[p..];
            if rest.starts_with(b"#CHROM\t") || rest.starts_with(b"#CHROM ") {
                break;
            }
            match memchr::memchr(b'\n', rest) {
                Some(i) => p += i + 1,
                None => bail!("no #CHROM line in the header"),
            }
        }
        h.parse_sample_line(&text[p..])?;
        Ok(h)
    }

    /// `bcf_hdr_parse_sample_line`.
    fn parse_sample_line(&mut self, s: &[u8]) -> Result<()> {
        const MANDATORY: &[u8] = b"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO";
        if !s.starts_with(MANDATORY) {
            bail!("the #CHROM line is not tab-separated #CHROM, POS, ID, REF, ALT, QUAL, FILTER, INFO");
        }
        let rest = &s[MANDATORY.len()..];
        if rest.is_empty() || rest[0] == b'\n' {
            return Ok(());
        }
        let Some(mut rest) = rest.strip_prefix(b"\tFORMAT\t") else {
            bail!("the #CHROM line has no FORMAT column before the samples (or spaces for tabs)");
        };
        if rest.is_empty() {
            // htslib stops at the end of the text
            return Ok(());
        }
        loop {
            let end = rest.iter().position(|&c| c == b'\t' || c == b'\n').unwrap_or(rest.len());
            let name = &rest[..end];
            if name.iter().all(|c| matches!(c, b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r')) {
                bail!("empty sample name in the #CHROM line (trailing spaces or tabs?)");
            }
            if !self.sample_set.insert(name.to_vec()) {
                bail!("sample {} appears twice in the #CHROM line", String::from_utf8_lossy(name));
            }
            self.samples.push(name.to_vec());
            if end >= rest.len() || rest[end] == b'\n' {
                return Ok(());
            }
            rest = &rest[end + 1..];
        }
    }

    /// `bcf_hdr_add_hrec`.
    fn add_hrec(&mut self, mut h: Hrec) -> Result<()> {
        h.set_kind();
        let res = self.register(&mut h)?;
        let mut key = None;
        if !res {
            if h.kind != HL_GEN {
                return Ok(());
            }
            let mut s = b"##".to_vec();
            s.extend_from_slice(&h.key);
            s.push(b'=');
            s.extend_from_slice(h.value.as_deref().unwrap_or_default());
            if self.generic.contains(&s) {
                return Ok(());
            }
            if h.key == b"fileformat" {
                self.version = version_of(h.value.as_deref().unwrap_or_default());
            }
            key = Some(s);
        }
        if h.kind == HL_STR
            && let Some(i) = h.find_key(b"ID")
        {
            let mut s = b"##".to_vec();
            s.extend_from_slice(&h.key);
            s.extend_from_slice(b"=<ID=");
            s.extend_from_slice(&h.vals[i]);
            s.push(b'>');
            if self.generic.contains(&s) {
                return Ok(());
            }
            key = Some(s);
        }
        self.hrecs.push(h);
        if let Some(s) = key {
            self.generic.insert(s);
        }
        Ok(())
    }

    /// `bcf_hdr_register_hrec`: true if the line is new to a dictionary
    /// (or is a structured line of another kind).
    fn register(&mut self, h: &mut Hrec) -> Result<bool> {
        match h.kind {
            HL_CTG => self.register_ctg(h),
            HL_INFO | HL_FLT | HL_FMT => self.register_tag(h),
            HL_STR => Ok(true),
            _ => Ok(false),
        }
    }

    fn register_ctg(&mut self, h: &mut Hrec) -> Result<bool> {
        let Some(id_i) = h.find_key(b"ID") else { return Ok(false) };
        let name = h.vals[id_i].clone();
        let len = match h.find_key(b"length") {
            Some(i) => {
                let v = &h.vals[i];
                let v = v.strip_prefix(b"\"").unwrap_or(v);
                match strtol(v) {
                    Some((n, _)) if n >= 0 => n as u64,
                    _ => 0,
                }
            }
            None => 0,
        };
        if self.ctg_map.contains_key(&name) {
            return Ok(false);
        }
        let idx = match h.find_key(b"IDX") {
            Some(i) => match parse_idx(&h.vals[i]) {
                Some(n) => Some(n),
                None => {
                    self.warnings.push("an IDX that is not a number, line skipped".to_string());
                    return Ok(false);
                }
            },
            None => None,
        };
        let id = set_idx(&mut self.ctgs, idx, &name)?;
        self.ctgs[id] = Some(Box::new(Contig { name: name.clone(), len }));
        self.ctg_map.insert(name, id);
        if idx.is_none() {
            h.add_idx(id);
        }
        Ok(true)
    }

    fn register_tag(&mut self, h: &mut Hrec) -> Result<bool> {
        let (mut id, mut ty, mut var, mut num, mut idx) = (None, u32::MAX, u32::MAX, -1i64, None);
        for (k, v) in h.keys.iter().zip(&h.vals) {
            match k.as_slice() {
                b"ID" => id = Some(v.clone()),
                b"IDX" => match parse_idx(v) {
                    Some(n) => idx = Some(n),
                    None => {
                        self.warnings.push("an IDX that is not a number, line skipped".to_string());
                        return Ok(false);
                    }
                },
                b"Type" => {
                    ty = match v.as_slice() {
                        b"Integer" => 1,
                        b"Float" => 2,
                        b"String" | b"Character" => 3,
                        b"Flag" => 0,
                        _ => 3,
                    }
                }
                b"Number" => {
                    let fmt = h.kind == HL_FMT;
                    match v.as_slice() {
                        b"A" => var = 2,
                        b"R" => var = 4,
                        b"G" => var = 3,
                        b"." => var = 1,
                        b"P" if fmt => var = 5,
                        b"LA" if fmt => var = 6,
                        b"LR" if fmt => var = 8,
                        b"LG" if fmt => var = 7,
                        b"M" if fmt => var = 9,
                        _ => {
                            if let Some((n, _)) = strtol(v) {
                                num = n.clamp(i32::MIN as i64, i32::MAX as i64);
                                var = 0;
                            }
                        }
                    }
                    if var != 0 {
                        num = 0xfffff;
                    }
                }
                _ => {}
            }
        }
        if h.kind == HL_INFO || h.kind == HL_FMT {
            if ty == u32::MAX {
                ty = 3;
            }
            if var == u32::MAX {
                var = 1;
            }
            if ty == 0 && (var != 0 || num != 0) {
                var = 0;
                num = 0;
            }
        }
        let word = ((num as u32) & 0xfffff) << 12 | (var & 0xf) << 8 | (ty & 0xf) << 4 | (h.kind & 0xf);
        let Some(name) = id else { return Ok(false) };
        let hl = h.kind as usize;
        if let Some(&i) = self.id_map.get(&name) {
            let e = self.ids[i].as_mut().expect("mapped ids exist");
            if e.info[hl] != 15 {
                // a PASS line replaces the one htslib put second
                if name == b"PASS" && h.kind == HL_FLT && self.hrecs.len() > 1 && self.hrecs[1].kind == HL_FLT {
                    if idx.is_none() {
                        h.add_idx(i);
                    }
                    std::mem::swap(&mut self.hrecs[1], h);
                }
                return Ok(false);
            }
            e.info[hl] = word;
            if idx.is_none() {
                h.add_idx(i);
            }
            return Ok(true);
        }
        let i = set_idx(&mut self.ids, idx, &name)?;
        let mut info = [15; 3];
        info[hl] = word;
        self.ids[i] = Some(Box::new(IdEntry { name: name.clone(), info }));
        match name.as_slice() {
            b"END" => self.end_id = Some(i),
            b"SVLEN" => self.svlen_id = Some(i),
            _ => {}
        }
        self.id_map.insert(name, i);
        if idx.is_none() {
            h.add_idx(i);
        }
        Ok(true)
    }

    /// The header as text, with `IDX` attributes for BCF (`bcf_hdr_format`):
    /// meta lines then the `#CHROM` line, each with its newline.
    pub fn to_text(&self, is_bcf: bool) -> Vec<u8> {
        let mut out = Vec::with_capacity(4096);
        for h in &self.hrecs {
            h.format(is_bcf, &mut out);
        }
        self.columns(&mut out);
        out
    }

    /// The meta lines alone (no `#CHROM` line), as [`BcfHeader::to_text`].
    pub fn meta_text(&self, is_bcf: bool) -> Vec<u8> {
        let mut out = Vec::with_capacity(4096);
        for h in &self.hrecs {
            h.format(is_bcf, &mut out);
        }
        out
    }

    /// The `#CHROM` line, with its newline.
    pub fn columns_text(&self) -> Vec<u8> {
        let mut out = Vec::new();
        self.columns(&mut out);
        out
    }

    fn columns(&self, out: &mut Vec<u8>) {
        out.extend_from_slice(b"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO");
        if !self.samples.is_empty() {
            out.extend_from_slice(b"\tFORMAT");
            for s in &self.samples {
                out.push(b'\t');
                out.extend_from_slice(s);
            }
        }
        out.push(b'\n');
    }

    /// A copy made as htslib's `bcf_hdr_dup` makes one: written with `IDX`
    /// and parsed again.
    pub fn dup(&self) -> Result<BcfHeader> {
        BcfHeader::parse(&self.to_text(true))
    }

    /// Adds a meta line (`##key=value` or `##key=<...>`, without its
    /// newline) after the others, as htslib's `bcf_hdr_append` does; a
    /// line already there, or one that doesn't parse, adds nothing.
    pub fn append(&mut self, line: &[u8]) -> Result<()> {
        if let (Some(r), _) = parse_line(line) {
            self.add_hrec(r)?;
        }
        Ok(())
    }

    /// The header without samples or FORMAT lines, as `bcftools concat -G`
    /// makes it (`bcf_hdr_subset(h, 0, 0, 0)`, then `bcf_hdr_remove` of
    /// every FORMAT line): the other lines keep their numbers.
    pub(crate) fn sites_only(&self) -> Result<BcfHeader> {
        let mut text = Vec::with_capacity(4096);
        for h in self.hrecs.iter().filter(|h| h.kind != HL_FMT) {
            h.format(true, &mut text);
        }
        text.extend_from_slice(b"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n");
        BcfHeader::parse(&text)
    }

    /// The sample names.
    pub fn samples(&self) -> &[Vec<u8>] {
        &self.samples
    }

    /// How many contig numbers there are (some may be unused).
    pub fn n_contigs(&self) -> usize {
        self.ctgs.len()
    }

    /// The name of contig `rid`.
    pub fn contig_name(&self, rid: usize) -> Option<&[u8]> {
        self.ctgs.get(rid)?.as_ref().map(|c| c.name.as_slice())
    }

    /// The length of contig `rid` (0 when the header gives none).
    pub fn contig_len(&self, rid: usize) -> Option<u64> {
        self.ctgs.get(rid)?.as_ref().map(|c| c.len)
    }

    /// The number of a contig.
    pub fn contig_id(&self, name: &[u8]) -> Option<usize> {
        self.ctg_map.get(name).copied()
    }

    /// How many FILTER/INFO/FORMAT numbers there are (some may be unused).
    pub fn n_tags(&self) -> usize {
        self.ids.len()
    }

    /// The number of a FILTER, INFO or FORMAT name.
    pub fn tag_id(&self, name: &[u8]) -> Option<usize> {
        self.id_map.get(name).copied()
    }

    /// `tag_id(b"END")`, kept at hand.
    pub(crate) fn end_id(&self) -> Option<usize> {
        self.end_id
    }

    /// `tag_id(b"SVLEN")`, kept at hand.
    pub(crate) fn svlen_id(&self) -> Option<usize> {
        self.svlen_id
    }

    /// The FILTER, INFO or FORMAT name numbered `id`.
    pub fn tag_name(&self, id: usize) -> Option<&[u8]> {
        self.ids.get(id)?.as_ref().map(|e| e.name.as_slice())
    }

    fn word(&self, id: usize, hl: u32) -> Option<u32> {
        let w = self.ids.get(id)?.as_ref()?.info[hl as usize];
        (w != 15).then_some(w)
    }

    /// The INFO declaration numbered `id`.
    pub fn info(&self, id: usize) -> Option<TagDef> {
        self.word(id, HL_INFO).map(TagDef::from_word)
    }

    /// The FORMAT declaration numbered `id`.
    pub fn format(&self, id: usize) -> Option<TagDef> {
        self.word(id, HL_FMT).map(TagDef::from_word)
    }

    /// Whether `id` is declared as a FILTER.
    pub fn is_filter(&self, id: usize) -> bool {
        self.word(id, HL_FLT).is_some()
    }

    /// The VCF version as htslib numbers it (VCFv4.3 is 4003000), from the
    /// `##fileformat` line; 4002000 without one.
    pub fn version(&self) -> u32 {
        if self.version != 0 { self.version } else { VCF_DEF }
    }

    /// The version as htslib's GT formatting reads it: 0 without a
    /// `##fileformat` line (which formats as before 4.4, as 4.2 does).
    pub(crate) fn raw_version(&self) -> u32 {
        self.version
    }

    /// What htslib would have warned about while parsing (lines skipped).
    pub fn warnings(&self) -> &[String] {
        &self.warnings
    }
}

/// `bcf_hdr_set_idx`: the number for a new entry, the next free one or the
/// line's own IDX (an error if that is taken).
fn set_idx<T>(v: &mut Vec<Option<T>>, idx: Option<usize>, name: &[u8]) -> Result<usize> {
    let id = match idx {
        None => v.len(),
        Some(i) => {
            if i < v.len() && v[i].is_some() {
                bail!("two header lines claim IDX={i} (the second is {})", String::from_utf8_lossy(name));
            }
            i
        }
    };
    if id >= v.len() {
        if id > (1 << 24) {
            bail!("IDX={id} in the header is too large");
        }
        v.resize_with(id + 1, || None);
    }
    Ok(id)
}

/// An IDX value as htslib reads it (`strtol`, the whole value, 0 to
/// INT_MAX - 2).
fn parse_idx(v: &[u8]) -> Option<usize> {
    let (n, used) = strtol(v).unwrap_or((0, 0));
    if used != v.len() || n < 0 || n >= i32::MAX as i64 - 1 {
        return None;
    }
    Some(n as usize)
}

/// C's `strtol` (base 10): leading spaces, a sign, digits (saturating).
/// The value and the bytes read; None without a digit (strtol's 0 with
/// nothing read). An empty string is (0, 0).
fn strtol(s: &[u8]) -> Option<(i64, usize)> {
    let mut i = 0;
    while i < s.len() && matches!(s[i], b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r') {
        i += 1;
    }
    let neg = match s.get(i) {
        Some(b'-') => {
            i += 1;
            true
        }
        Some(b'+') => {
            i += 1;
            false
        }
        _ => false,
    };
    let d0 = i;
    let mut n: i64 = 0;
    while let Some(&c) = s.get(i).filter(|c| c.is_ascii_digit()) {
        n = n.saturating_mul(10).saturating_add((c - b'0') as i64);
        i += 1;
    }
    if i == d0 {
        return if s.is_empty() { Some((0, 0)) } else { None };
    }
    Some((if neg { -n } else { n }, i))
}

/// `bcf_get_version` on a `##fileformat` value.
fn version_of(v: &[u8]) -> u32 {
    let Some(at) = memchr::memmem::find(v, b"VCFv") else { return VCF_DEF };
    let major = &v[at + 4..];
    let Some(dot) = memchr::memchr(b'.', major) else { return VCF_DEF };
    let ma = strtol(major).map_or(0, |x| x.0);
    let mi = strtol(&major[dot + 1..]).map_or(0, |x| x.0);
    if !(0..1000).contains(&ma) || !(0..1000).contains(&mi) {
        return VCF_DEF;
    }
    (ma * 1_000_000 + mi * 1000) as u32
}

/// `bcf_hdr_parse_line`: the line at the start of `s` and the bytes it
/// takes (its newline included). (None, 0) if `s` doesn't start with `##`;
/// (None, n) for a malformed line, to be passed over.
fn parse_line(s: &[u8]) -> (Option<Hrec>, usize) {
    let n = s.len();
    let at = |i: usize| if i < n { s[i] } else { 0 };
    if n < 2 || s[0] != b'#' || s[1] != b'#' {
        return (None, 0);
    }
    let line_end = |mut q: usize| {
        while q < n && s[q] != b'\n' {
            q += 1;
        }
        q + usize::from(q < n)
    };
    let mut p = 2;
    let mut q = p;
    while q < n && s[q] != b'=' && s[q] != b'\n' {
        q += 1;
    }
    if at(q) != b'=' || q == p {
        return (None, line_end(q));
    }
    let mut h = Hrec { kind: u32::MAX, key: s[p..q].to_vec(), value: None, keys: Vec::new(), vals: Vec::new() };
    q += 1;
    p = q;
    if at(p) != b'<' {
        while q < n && s[q] != b'\n' {
            q += 1;
        }
        h.value = Some(s[p..q].to_vec());
        return (Some(h), q + usize::from(q < n));
    }
    let mut nopen = 1;
    while q < n && s[q] != b'\n' && nopen > 0 {
        q += 1;
        p = q;
        while at(q) == b' ' {
            p += 1;
            q += 1;
        }
        if q < n && (s[q].is_ascii_alphabetic() || s[q] == b'_') {
            q += 1;
            while q < n && (s[q].is_ascii_alphanumeric() || s[q] == b'_' || s[q] == b'.') {
                q += 1;
            }
        }
        let klen = q - p;
        let mut m = 0;
        while at(q) == b' ' {
            q += 1;
            m += 1;
        }
        if at(q) != b'=' || klen == 0 {
            return (None, line_end(q));
        }
        h.keys.push(s[p..q - m].to_vec());
        q += 1;
        p = q;
        while at(q) == b' ' {
            p += 1;
            q += 1;
        }
        let (mut quoted, mut ending) = (false, 0u8);
        match at(p) {
            b'"' => {
                quoted = true;
                ending = b'"';
                p += 1;
            }
            b'[' => {
                quoted = true;
                ending = b']';
            }
            _ => {}
        }
        if quoted {
            q += 1;
        }
        while q < n && s[q] != b'\n' {
            if quoted {
                if s[q] == ending && !is_escaped(s, p, q) {
                    break;
                }
            } else {
                if s[q] == b'<' {
                    nopen += 1;
                }
                if s[q] == b'>' {
                    nopen -= 1;
                }
                if nopen == 0 {
                    break;
                }
                if s[q] == b',' && nopen == 1 {
                    break;
                }
            }
            q += 1;
        }
        let mut r = q;
        if quoted && ending == b']' {
            if at(q) == b']' {
                r += 1;
                q += 1;
                quoted = false;
            } else {
                return (None, line_end(q));
            }
        }
        while r > p && s[r - 1] == b' ' {
            r -= 1;
        }
        let r = r.max(p);
        let mut v = Vec::with_capacity(r - p + 2);
        if quoted {
            v.push(b'"');
            v.extend_from_slice(&s[p..r]);
            v.push(b'"');
        } else {
            v.extend_from_slice(&s[p..r]);
        }
        h.vals.push(v);
        if quoted && at(q) == ending {
            q += 1;
        }
        if at(q) == b'>' {
            if nopen > 0 {
                nopen -= 1;
            }
            q += 1;
        }
    }
    if nopen > 0 {
        return (None, line_end(q));
    }
    (Some(h), line_end(q))
}

/// Whether the byte at `q` is escaped by an odd number of backslashes
/// (counting back no further than `min`).
fn is_escaped(s: &[u8], min: usize, q: usize) -> bool {
    let mut k = 0;
    let mut i = q;
    while i > min && s[i - 1] == b'\\' {
        k += 1;
        i -= 1;
    }
    k % 2 == 1
}

/// For `bcftools concat`: headers merged as htslib's `bcf_hdr_merge`
/// merges them, and the dictionary lines `--naive` compares.
impl BcfHeader {
    /// `bcf_hdr_merge(NULL, first)`: the header written as VCF text (no
    /// `IDX`) and parsed again, so its numbers are in the order of its lines.
    pub(crate) fn merge_first(first: &BcfHeader) -> Result<BcfHeader> {
        BcfHeader::parse(&first.to_text(false))
    }

    /// `bcf_hdr_merge(self, src)`: adds `src`'s lines that `self` lacks,
    /// numbered after its own (`bcf_hrec_dup` drops `IDX`): a generic line
    /// whose key none of `self`'s lines (as they were) has, `##fileformat`
    /// raised to `src`'s version if that is higher, other structured lines
    /// by key and ID, and FILTER, INFO, FORMAT and contig lines by ID. Returns
    /// htslib's warnings, for INFO and FORMAT lines in both whose Number or
    /// Type differ (`self`'s stay).
    pub(crate) fn merge(&mut self, src: &BcfHeader) -> Result<Vec<String>> {
        let n_ori = self.hrecs.len();
        let mut warnings = Vec::new();
        for r in &src.hrecs {
            match r.kind {
                HL_GEN => {
                    let Some(value) = &r.value else { continue };
                    let j = self.hrecs[..n_ori].iter().position(|d| d.kind == HL_GEN && d.key == r.key);
                    match j {
                        None => self.add_hrec(dup_hrec(r))?,
                        Some(j) if r.key == b"fileformat" => {
                            let old = self.hrecs[j].value.clone().unwrap_or_default();
                            if version_of(value) > version_of(&old) {
                                // bcf_hdr_set_version: the value changes, the
                                // generic-line set keeps the old one
                                self.hrecs[j].value = Some(value.clone());
                                self.version = version_of(value);
                            }
                        }
                        Some(_) => {}
                    }
                }
                HL_STR => {
                    let Some(i) = r.find_key(b"ID") else { continue };
                    let id = &r.vals[i];
                    let have = self
                        .hrecs
                        .iter()
                        .any(|d| d.kind == HL_STR && d.key == r.key && d.find_key(b"ID").is_some_and(|k| &d.vals[k] == id));
                    if !have {
                        self.add_hrec(dup_hrec(r))?;
                    }
                }
                HL_CTG => {
                    let Some(i) = r.find_key(b"ID") else { continue };
                    if !self.ctg_map.contains_key(&r.vals[i]) {
                        self.add_hrec(dup_hrec(r))?;
                    }
                }
                _ => {
                    let Some(i) = r.find_key(b"ID") else { continue };
                    let name = &r.vals[i];
                    let hl = r.kind as usize;
                    let dst = self.id_map.get(name).and_then(|&k| self.ids[k].as_ref()).map(|e| e.info[hl]).filter(|&w| w != 15);
                    let Some(dw) = dst else {
                        self.add_hrec(dup_hrec(r))?;
                        continue;
                    };
                    if r.kind == HL_INFO || r.kind == HL_FMT {
                        let sw = src.id_map.get(name).and_then(|&k| src.ids[k].as_ref()).map_or(15, |e| e.info[hl]);
                        let what = String::from_utf8_lossy(name);
                        if sw >> 8 & 0xf != dw >> 8 & 0xf {
                            warnings.push(format!("Trying to combine \"{what}\" tag definitions of different lengths"));
                        }
                        if sw >> 4 & 0xf != dw >> 4 & 0xf {
                            warnings.push(format!("Trying to combine \"{what}\" tag definitions of different types"));
                        }
                    }
                }
            }
        }
        Ok(warnings)
    }

    /// The FILTER, INFO, FORMAT and contig lines: the kind's name, the ID
    /// and the `IDX`, in header order.
    pub(crate) fn dict_lines(&self) -> Vec<(&'static str, &[u8], &[u8])> {
        self.hrecs
            .iter()
            .filter_map(|r| {
                let what = match r.kind {
                    HL_FLT => "FILTER",
                    HL_INFO => "INFO",
                    HL_FMT => "FORMAT",
                    HL_CTG => "contig",
                    _ => return None,
                };
                let id = &r.vals[r.find_key(b"ID")?];
                let idx = r.find_key(b"IDX").map_or(&b""[..], |i| &r.vals[i]);
                Some((what, id.as_slice(), idx))
            })
            .collect()
    }

    /// The `IDX` of the line of this kind (FILTER, INFO, FORMAT, contig)
    /// with this ID, as `bcf_hdr_get_hrec` finds it.
    pub(crate) fn dict_idx(&self, what: &str, id: &[u8]) -> Option<&[u8]> {
        let kind = match what {
            "FILTER" => HL_FLT,
            "INFO" => HL_INFO,
            "FORMAT" => HL_FMT,
            _ => HL_CTG,
        };
        let r = self.hrecs.iter().find(|r| r.kind == kind && r.find_key(b"ID").is_some_and(|i| r.vals[i] == id))?;
        Some(r.find_key(b"IDX").map_or(&b""[..], |i| &r.vals[i]))
    }
}

/// `bcf_hrec_dup`: a copy without `IDX`.
fn dup_hrec(r: &Hrec) -> Hrec {
    let mut d = r.clone();
    if let Some(i) = d.keys.iter().position(|k| k == b"IDX") {
        d.keys.remove(i);
        d.vals.remove(i);
    }
    d
}

#[cfg(test)]
mod tests {
    use super::*;

    const H: &[u8] = b"##fileformat=VCFv4.3\n\
##contig=<ID=chr1,length=1000>\n\
##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth, total\">\n\
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n\
##FILTER=<ID=q10,Description=\"Quality below 10\">\n\
##source=x\n\
##source=x\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2\n";

    #[test]
    fn dictionaries_and_text_as_htslib_builds_them() {
        let h = BcfHeader::parse(H).unwrap();
        assert_eq!(h.tag_id(b"PASS"), Some(0));
        assert_eq!(h.tag_id(b"DP"), Some(1));
        assert_eq!(h.tag_id(b"GT"), Some(2));
        assert_eq!(h.tag_id(b"q10"), Some(3));
        assert_eq!(h.contig_id(b"chr1"), Some(0));
        assert_eq!(h.contig_len(0), Some(1000));
        assert_eq!(h.info(1), Some(TagDef { ty: TagType::Integer, number: TagNumber::Fixed(1) }));
        assert_eq!(h.format(1).unwrap().ty, TagType::Integer);
        assert!(h.info(2).is_none());
        assert!(h.is_filter(3));
        assert_eq!(h.version(), 4_003_000);
        let bcf = String::from_utf8(h.to_text(true)).unwrap();
        assert_eq!(
            bcf,
            "##fileformat=VCFv4.3\n\
##FILTER=<ID=PASS,Description=\"All filters passed\",IDX=0>\n\
##contig=<ID=chr1,length=1000,IDX=0>\n\
##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth, total\",IDX=1>\n\
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\",IDX=2>\n\
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\",IDX=1>\n\
##FILTER=<ID=q10,Description=\"Quality below 10\",IDX=3>\n\
##source=x\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2\n"
        );
        let again = BcfHeader::parse(bcf.as_bytes()).unwrap();
        assert_eq!(again.to_text(true), h.to_text(true));
        assert_eq!(again.to_text(false), h.dup().unwrap().to_text(false));
        assert!(!again.to_text(false).windows(4).any(|w| w == b"IDX="));
        assert_eq!(h.columns_text(), b"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2\n");
    }

    #[test]
    fn a_pass_line_takes_the_place_of_htslibs() {
        let t = b"##fileformat=VCFv4.4\n##contig=<ID=a>\n##FILTER=<ID=PASS,Description=\"ok\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
        let h = BcfHeader::parse(t).unwrap();
        assert_eq!(
            h.to_text(true),
            b"##fileformat=VCFv4.4\n##FILTER=<ID=PASS,Description=\"ok\",IDX=0>\n##contig=<ID=a,IDX=0>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        );
        assert_eq!(h.version(), VCF44);
    }

    #[test]
    fn idx_attributes_are_kept_and_conflicts_refused() {
        let t = b"##fileformat=VCFv4.2\n##INFO=<ID=X,Number=1,Type=Float,Description=\"x\",IDX=5>\n##INFO=<ID=Y,Number=A,Type=Integer,Description=\"y\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
        let h = BcfHeader::parse(t).unwrap();
        assert_eq!(h.tag_id(b"X"), Some(5));
        assert_eq!(h.tag_id(b"Y"), Some(6));
        assert!(h.tag_name(3).is_none());
        let bad = b"##fileformat=VCFv4.2\n##INFO=<ID=X,Number=1,Type=Float,Description=\"x\",IDX=0>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
        assert!(BcfHeader::parse(bad).is_err());
    }

    #[test]
    fn malformed_lines_are_passed_over() {
        let t = b"##fileformat=VCFv4.3\n##INFO=<ID=A,Number=1\n##bad\n#notmeta\n##INFO=<ID=B , Number = 1 , Type=Flag,Description=\"b\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
        let h = BcfHeader::parse(t).unwrap();
        assert!(h.tag_id(b"A").is_none());
        // a Flag is Number=0 whatever it says
        assert_eq!(h.info(h.tag_id(b"B").unwrap()), Some(TagDef { ty: TagType::Flag, number: TagNumber::Fixed(0) }));
        assert!(BcfHeader::parse(b"##fileformat=VCFv4.3\n").is_err());
        assert!(BcfHeader::parse(b"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\ta\n").is_err());
    }
}
