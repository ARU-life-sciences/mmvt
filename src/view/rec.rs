//! A BCF record that can be edited as htslib 1.25 edits a `bcf1_t`:
//! `bcf_subset` (keep some samples), `bcf_update_info`, `bcf_update_format`,
//! `bcf_update_alleles_str` and `bcf_remove_allele_set` (vcfutils.c), then
//! written back as `bcf1_sync` and `bcf_write` write it. A field that is
//! updated keeps its place; a new one goes last (GT first); a removed one
//! is left out. Fields nobody touches keep their bytes.

use crate::bcf::{
    BT_CHAR, BT_FLOAT, BT_INT8, BT_INT16, BT_INT32, BT_NULL, BcfHeader, BcfRecord, FLOAT_END, FLOAT_MISSING, TagNumber,
    TagType, dec_size, dec_typed_int1, get_rlen, shift,
};
use anyhow::{Result, bail};

pub(crate) const INT32_MISSING: i32 = i32::MIN;
pub(crate) const INT32_END: i32 = i32::MIN + 1;
const MIN_INT8: i32 = -120;
const MIN_INT16: i32 = -32760;
/// Bytes before the shared section.
const FIXED: usize = 32;

/// `bcf_enc_size`.
pub(crate) fn enc_size(out: &mut Vec<u8>, size: usize, ty: u8) {
    if size < 15 {
        out.push((size as u8) << 4 | ty);
    } else {
        out.push(15 << 4 | ty);
        if size < 128 {
            out.push(1 << 4 | BT_INT8);
            out.push(size as u8);
        } else if size < 32768 {
            out.push(1 << 4 | BT_INT16);
            out.extend_from_slice(&(size as i16).to_le_bytes());
        } else {
            out.push(1 << 4 | BT_INT32);
            out.extend_from_slice(&(size as i32).to_le_bytes());
        }
    }
}

/// `bcf_enc_int1`.
pub(crate) fn enc_int1(out: &mut Vec<u8>, x: i32) {
    if x == INT32_END {
        out.extend_from_slice(&[1 << 4 | BT_INT8, (i8::MIN + 1) as u8]);
    } else if x == INT32_MISSING {
        out.extend_from_slice(&[1 << 4 | BT_INT8, i8::MIN as u8]);
    } else if (MIN_INT8..=i8::MAX as i32).contains(&x) {
        out.extend_from_slice(&[1 << 4 | BT_INT8, x as i8 as u8]);
    } else if (MIN_INT16..=i16::MAX as i32).contains(&x) {
        out.push(1 << 4 | BT_INT16);
        out.extend_from_slice(&(x as i16).to_le_bytes());
    } else {
        out.push(1 << 4 | BT_INT32);
        out.extend_from_slice(&x.to_le_bytes());
    }
}

/// `bcf_enc_vint`: the values in the smallest type, the size written as
/// `wsize` (0: the count).
pub(crate) fn enc_vint(out: &mut Vec<u8>, a: &[i32], wsize: usize) {
    let n = a.len();
    if n == 0 {
        enc_size(out, 0, BT_NULL);
        return;
    }
    if n == 1 {
        enc_int1(out, a[0]);
        return;
    }
    let wsize = if wsize == 0 { n } else { wsize };
    let (mut max, mut min) = (i32::MIN, i32::MAX);
    for &x in a {
        max = max.max(x);
        if x > INT32_END && x < min {
            min = x;
        }
    }
    if max <= i8::MAX as i32 && min >= MIN_INT8 {
        enc_size(out, wsize, BT_INT8);
        out.extend(a.iter().map(|&x| match x {
            INT32_END => (i8::MIN + 1) as u8,
            INT32_MISSING => i8::MIN as u8,
            x => x as i8 as u8,
        }));
    } else if max <= i16::MAX as i32 && min >= MIN_INT16 {
        enc_size(out, wsize, BT_INT16);
        for &x in a {
            let v = match x {
                INT32_END => i16::MIN + 1,
                INT32_MISSING => i16::MIN,
                x => x as i16,
            };
            out.extend_from_slice(&v.to_le_bytes());
        }
    } else {
        enc_size(out, wsize, BT_INT32);
        for &x in a {
            out.extend_from_slice(&x.to_le_bytes());
        }
    }
}

/// `bcf_enc_vfloat`, from float bits (missing and vector-end kept).
fn enc_vfloat(out: &mut Vec<u8>, a: &[u32], wsize: usize) {
    enc_size(out, wsize, BT_FLOAT);
    for &x in a {
        out.extend_from_slice(&x.to_le_bytes());
    }
}

/// The C string htslib unpacks a typed string to (`bcf_fmt_array`): up to
/// the first NUL, or `.` when empty.
pub(crate) fn push_cstr(out: &mut Vec<u8>, s: &[u8]) {
    if s.is_empty() {
        out.push(b'.');
    } else {
        out.extend_from_slice(&s[..memchr::memchr(0, s).unwrap_or(s.len())]);
    }
}

/// One INFO or FORMAT field: where its encoding (key, size, values) is in
/// the record's arena.
#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct Ent {
    pub key: i32,
    beg: usize,
    pub val: usize,
    pub end: usize,
    /// values (INFO) or values per sample (FORMAT)
    pub n: usize,
    pub ty: u8,
    /// false once removed (htslib's NULL `vptr`/`p`)
    pub live: bool,
}

/// Appends the live fields' bytes from `buf`, those next to each other in
/// one go; returns how many there are.
fn extend_live(out: &mut Vec<u8>, buf: &[u8], ents: &[Ent]) -> usize {
    let (mut n, mut run) = (0, (0, 0));
    for e in ents.iter().filter(|e| e.live) {
        n += 1;
        if e.beg == run.1 {
            run.1 = e.end;
        } else {
            out.extend_from_slice(&buf[run.0..run.1]);
            run = (e.beg, e.end);
        }
    }
    out.extend_from_slice(&buf[run.0..run.1]);
    n
}

/// The values of a field as htslib's `bcf_get_*_values` gives them.
pub(crate) enum Got {
    /// `-1` to `-4`: no such tag in the header, a type mismatch, not in
    /// the record (or removed)
    Err(i32),
    /// integers (missing as [`INT32_MISSING`], padding as [`INT32_END`])
    Ints(usize),
    /// float bits
    Floats(usize),
    /// bytes
    Str(usize),
}

/// An editable BCF record. Reuse one per thread: it keeps its buffers.
#[derive(Default)]
pub(crate) struct EditRec {
    pub rid: i32,
    pub pos: i64,
    pub rlen: i64,
    qual: u32,
    pub n_sample: usize,
    shared0: Vec<u8>,
    id: (usize, usize),
    als0: (usize, usize),
    flt: (usize, usize),
    n_flt: usize,
    info_trail: (usize, usize),
    /// the alleles as C strings
    abuf: Vec<u8>,
    als: Vec<(usize, usize)>,
    ibuf: Vec<u8>,
    pub info: Vec<Ent>,
    pub fbuf: Vec<u8>,
    pub fmt: Vec<Ent>,
    fmt_trail: Vec<u8>,
    info_dirty: bool,
    als_dirty: bool,
    fmt_dirty: bool,
    tmp: Vec<u8>,
    // value buffers for bcf_get_*_values
    pub ints: Vec<i32>,
    pub words: Vec<u32>,
    pub bytes: Vec<u8>,
}

impl EditRec {
    /// Takes a record's bytes (as read, after htslib's read-time fixes).
    pub fn load(&mut self, rec: &BcfRecord) {
        self.rid = rec.rid();
        self.pos = rec.pos();
        self.rlen = rec.rlen();
        self.qual = rec.qual_bits();
        self.n_sample = rec.n_sample();
        let shared = rec.shared();
        self.shared0.clear();
        self.shared0.extend_from_slice(shared);
        let (a0, a1) = rec.allele_span();
        let info0 = rec.info_start() - FIXED;
        self.id = (0, a0 - FIXED);
        self.als0 = (a0 - FIXED, a1 - FIXED);
        self.flt = (a1 - FIXED, info0);
        self.n_flt = rec.filters().len();
        self.abuf.clear();
        self.als.clear();
        for a in rec.alleles() {
            let s = self.abuf.len();
            push_cstr(&mut self.abuf, a);
            self.als.push((s, self.abuf.len()));
        }
        self.ibuf.clear();
        self.info.clear();
        let mut p = info0;
        // the fields are copied in one go, so each starts where it did less info0
        for _ in 0..rec.n_info() {
            let (k, q) = dec_typed_int1(shared, p).expect("checked");
            let (n, t, q) = dec_size(shared, q).expect("checked");
            let e = q + (n << shift(t));
            let b = p - info0;
            self.info.push(Ent { key: k, beg: b, val: b + (q - p), end: b + (e - p), n, ty: t, live: true });
            p = e;
        }
        self.ibuf.extend_from_slice(&shared[info0..p]);
        self.info_trail = (p, shared.len());
        self.fbuf.clear();
        self.fmt.clear();
        self.fmt_trail.clear();
        let indiv = rec.indiv();
        let ns = rec.n_sample();
        let mut p = 0;
        for _ in 0..rec.n_fmt() {
            let (k, q) = dec_typed_int1(indiv, p).expect("checked");
            let (n, t, q) = dec_size(indiv, q).expect("checked");
            let e = q + ((n * ns) << shift(t));
            self.fmt.push(Ent { key: k, beg: p, val: q, end: e, n, ty: t, live: true });
            p = e;
        }
        self.fbuf.extend_from_slice(&indiv[..p]);
        self.fmt_trail.extend_from_slice(&indiv[p..]);
        self.info_dirty = false;
        self.als_dirty = false;
        self.fmt_dirty = false;
    }

    pub fn n_allele(&self) -> usize {
        self.als.len()
    }

    pub fn allele(&self, i: usize) -> &[u8] {
        let (s, e) = self.als[i];
        &self.abuf[s..e]
    }

    pub fn info_bytes(&self, e: &Ent) -> &[u8] {
        &self.ibuf[e.val..e.end]
    }

    pub fn fmt_bytes(&self, e: &Ent) -> &[u8] {
        &self.fbuf[e.val..e.end]
    }

    /// The first FORMAT field numbered `key` (removed or not), as
    /// `bcf_get_fmt_id` finds it.
    pub fn fmt_index(&self, key: i32) -> Option<usize> {
        if self.n_sample == 0 {
            return None;
        }
        self.fmt.iter().position(|e| e.key == key)
    }

    /// `bcf_subset`: keeps the samples `imap` names, in that order (none:
    /// drops every sample and FORMAT field).
    pub fn subset(&mut self, imap: &[usize]) {
        let ns = self.n_sample;
        self.tmp.clear();
        let mut fmt = std::mem::take(&mut self.fmt);
        if imap.is_empty() || ns == 0 {
            fmt.clear();
            self.n_sample = 0;
        } else {
            for e in fmt.iter_mut() {
                let size = e.n << shift(e.ty);
                let b = self.tmp.len();
                enc_int1(&mut self.tmp, e.key);
                enc_size(&mut self.tmp, e.n, e.ty);
                let v = self.tmp.len();
                for &j in imap {
                    let s = e.val + j * size;
                    self.tmp.extend_from_slice(&self.fbuf[s..s + size]);
                }
                *e = Ent { beg: b, val: v, end: self.tmp.len(), ..*e };
            }
            self.n_sample = imap.len();
        }
        self.fmt = fmt;
        std::mem::swap(&mut self.fbuf, &mut self.tmp);
        self.fmt_trail.clear();
        self.fmt_dirty = true;
    }

    /// `bcf_update_info` with an encoded body (size and values), or None to
    /// remove the field.
    fn set_info(&mut self, key: i32, body: Option<&[u8]>) {
        let idx = self.info.iter().position(|e| e.key == key);
        let Some(body) = body else {
            if let Some(i) = idx {
                self.info[i].live = false;
                self.info_dirty = true;
            }
            return;
        };
        let beg = self.ibuf.len();
        enc_int1(&mut self.ibuf, key);
        let v0 = self.ibuf.len();
        self.ibuf.extend_from_slice(body);
        let (n, ty, val) = dec_size(&self.ibuf, v0).expect("encoded");
        let ent = Ent { key, beg, val, end: self.ibuf.len(), n, ty, live: true };
        match idx {
            Some(i) => {
                let old = self.info[i];
                if !old.live || ent.end - ent.beg != old.end - old.beg {
                    self.info_dirty = true;
                }
                self.info[i] = ent;
            }
            None => {
                self.info.push(ent);
                self.info_dirty = true;
            }
        }
    }

    /// `bcf_update_info_int32`; an error if the header has no such INFO.
    pub fn update_info_int(&mut self, hdr: &BcfHeader, name: &[u8], vals: &[i32]) -> Result<()> {
        let Some(id) = hdr.tag_id(name).filter(|&i| hdr.info(i).is_some()) else {
            bail!("INFO/{} is not in the header", String::from_utf8_lossy(name));
        };
        self.update_info_int_id(hdr, id, name, vals);
        Ok(())
    }

    /// [`EditRec::update_info_int`] for a tag already looked up (`id`,
    /// an INFO tag of the header, named `name`).
    pub fn update_info_int_id(&mut self, hdr: &BcfHeader, id: usize, name: &[u8], vals: &[i32]) {
        let mut body = std::mem::take(&mut self.tmp);
        body.clear();
        let body_opt = if vals.is_empty() {
            None
        } else {
            enc_vint(&mut body, vals, 0);
            Some(&body[..])
        };
        self.set_info(id as i32, body_opt);
        self.tmp = body;
        self.after_info_update(hdr, name);
    }

    fn after_info_update(&mut self, hdr: &BcfHeader, name: &[u8]) {
        if name == b"END" || name == b"SVLEN" {
            self.rlen = self.rlen_now(hdr);
        }
    }

    /// `bcf_update_info` for any type: `n` values from `self.ints`,
    /// `self.words` or (a string) `self.bytes`, as the header types the tag.
    fn update_info_from(&mut self, hdr: &BcfHeader, key: i32, ty: TagType, n: usize) {
        let mut body = std::mem::take(&mut self.tmp);
        body.clear();
        let none = match ty {
            TagType::Integer => {
                enc_vint(&mut body, &self.ints[..n], 0);
                n == 0
            }
            TagType::Float => {
                enc_vfloat(&mut body, &self.words[..n], n);
                n == 0
            }
            TagType::String | TagType::Flag => {
                // htslib takes strlen of the string
                let s = &self.bytes[..n];
                let s = &s[..memchr::memchr(0, s).unwrap_or(s.len())];
                enc_size(&mut body, s.len(), BT_CHAR);
                body.extend_from_slice(s);
                n == 0
            }
        };
        self.set_info(key, if none { None } else { Some(&body[..]) });
        self.tmp = body;
        let name = hdr.tag_name(key as usize).unwrap_or_default().to_vec();
        self.after_info_update(hdr, &name);
    }

    /// `bcf_get_info_values` for tag `key` as `ty` (the header's type) into
    /// `self.ints`, `self.words` or `self.bytes`.
    fn get_info_values(&mut self, key: i32, ty: TagType) -> Got {
        let Some(e) = self.info.iter().find(|e| e.key == key).copied() else {
            return if ty == TagType::Flag { Got::Ints(0) } else { Got::Err(-3) };
        };
        if ty == TagType::Flag {
            return Got::Ints(1);
        }
        if !e.live {
            return Got::Err(-3);
        }
        let d = &self.ibuf[e.val..e.end];
        match ty {
            TagType::String => {
                self.bytes.clear();
                self.bytes.extend_from_slice(&d[..e.n.min(d.len())]);
                Got::Str(e.n)
            }
            TagType::Integer => {
                self.ints.clear();
                for j in 0..e.n {
                    let v = match e.ty {
                        BT_INT8 => match d[j] as i8 {
                            i8::MIN => INT32_MISSING,
                            -127 => break,
                            x => x as i32,
                        },
                        BT_INT16 => match i16::from_le_bytes([d[2 * j], d[2 * j + 1]]) {
                            i16::MIN => INT32_MISSING,
                            -32767 => break,
                            x => x as i32,
                        },
                        BT_INT32 => match i32::from_le_bytes(d[4 * j..4 * j + 4].try_into().expect("4")) {
                            INT32_END => break,
                            x => x,
                        },
                        BT_FLOAT => {
                            let w = u32::from_le_bytes(d[4 * j..4 * j + 4].try_into().expect("4"));
                            match w {
                                FLOAT_END => break,
                                // the bits, as htslib copies them
                                w => w as i32,
                            }
                        }
                        _ => return Got::Err(-2),
                    };
                    self.ints.push(v);
                }
                Got::Ints(self.ints.len())
            }
            TagType::Float => {
                self.words.clear();
                for j in 0..e.n {
                    let w = match e.ty {
                        BT_INT8 => match d[j] as i8 {
                            i8::MIN => FLOAT_MISSING,
                            -127 => break,
                            x => x as i32 as u32,
                        },
                        BT_INT16 => match i16::from_le_bytes([d[2 * j], d[2 * j + 1]]) {
                            i16::MIN => FLOAT_MISSING,
                            -32767 => break,
                            x => x as i32 as u32,
                        },
                        BT_INT32 => match i32::from_le_bytes(d[4 * j..4 * j + 4].try_into().expect("4")) {
                            INT32_MISSING => FLOAT_MISSING,
                            INT32_END => break,
                            x => x as u32,
                        },
                        BT_FLOAT => match u32::from_le_bytes(d[4 * j..4 * j + 4].try_into().expect("4")) {
                            FLOAT_END => break,
                            w => w,
                        },
                        _ => return Got::Err(-2),
                    };
                    self.words.push(w);
                }
                Got::Floats(self.words.len())
            }
            TagType::Flag => unreachable!(),
        }
    }

    /// `bcf_get_format_values` for tag `key` as `ty` (`is_gt`: GT, read as
    /// integers), for `nsmpl` samples (the header's count, which htslib
    /// uses even when the record has fewer).
    fn get_fmt_values(&mut self, key: i32, ty: TagType, nsmpl: usize) -> Result<Got> {
        let Some(i) = self.fmt.iter().position(|e| e.key == key) else { return Ok(Got::Err(-3)) };
        let e = self.fmt[i];
        if !e.live || self.n_sample == 0 {
            return Ok(Got::Err(-3));
        }
        if nsmpl != self.n_sample {
            bail!("the record has {} samples where the header has {nsmpl}", self.n_sample);
        }
        let d = &self.fbuf[e.val..e.end];
        let size = e.n << shift(e.ty);
        match ty {
            TagType::String | TagType::Flag => {
                self.bytes.clear();
                self.bytes.extend_from_slice(&d[..(e.n * nsmpl).min(d.len())]);
                Ok(Got::Str(e.n * nsmpl))
            }
            TagType::Integer => {
                self.ints.clear();
                for s in 0..nsmpl {
                    let p = &d[s * size..(s + 1) * size];
                    let mut j = 0;
                    while j < e.n {
                        let v = match e.ty {
                            BT_INT8 => match p[j] as i8 {
                                i8::MIN => INT32_MISSING,
                                -127 => INT32_END,
                                x => x as i32,
                            },
                            BT_INT16 => match i16::from_le_bytes([p[2 * j], p[2 * j + 1]]) {
                                i16::MIN => INT32_MISSING,
                                -32767 => INT32_END,
                                x => x as i32,
                            },
                            BT_INT32 => i32::from_le_bytes(p[4 * j..4 * j + 4].try_into().expect("4")),
                            BT_FLOAT => {
                                let w = u32::from_le_bytes(p[4 * j..4 * j + 4].try_into().expect("4"));
                                match w {
                                    FLOAT_MISSING => INT32_MISSING,
                                    FLOAT_END => INT32_END,
                                    w => w as i32,
                                }
                            }
                            t => bail!("unexpected type {t} in a FORMAT field"),
                        };
                        self.ints.push(v);
                        j += 1;
                        if v == INT32_END {
                            break;
                        }
                    }
                    for _ in j..e.n {
                        self.ints.push(INT32_END);
                    }
                }
                Ok(Got::Ints(nsmpl * e.n))
            }
            TagType::Float => {
                self.words.clear();
                for s in 0..nsmpl {
                    let p = &d[s * size..(s + 1) * size];
                    let mut j = 0;
                    while j < e.n {
                        let w = match e.ty {
                            BT_INT8 => match p[j] as i8 {
                                i8::MIN => FLOAT_MISSING,
                                -127 => FLOAT_END,
                                x => x as i32 as u32,
                            },
                            BT_INT16 => match i16::from_le_bytes([p[2 * j], p[2 * j + 1]]) {
                                i16::MIN => FLOAT_MISSING,
                                -32767 => FLOAT_END,
                                x => x as i32 as u32,
                            },
                            BT_INT32 => match i32::from_le_bytes(p[4 * j..4 * j + 4].try_into().expect("4")) {
                                INT32_MISSING => FLOAT_MISSING,
                                INT32_END => FLOAT_END,
                                x => x as u32,
                            },
                            BT_FLOAT => u32::from_le_bytes(p[4 * j..4 * j + 4].try_into().expect("4")),
                            t => bail!("unexpected type {t} in a FORMAT field"),
                        };
                        self.words.push(w);
                        j += 1;
                        if w == FLOAT_END {
                            break;
                        }
                    }
                    for _ in j..e.n {
                        self.words.push(FLOAT_END);
                    }
                }
                Ok(Got::Floats(nsmpl * e.n))
            }
        }
    }

    /// `bcf_update_format`: `n` values (all samples) from `self.ints`,
    /// `self.words` or `self.bytes`; 0 removes the field.
    fn update_fmt_from(&mut self, hdr: &BcfHeader, key: i32, ty: TagType, n: usize) {
        let idx = self.fmt.iter().position(|e| e.key == key);
        if n == 0 {
            if let Some(i) = idx {
                self.fmt[i].live = false;
                self.fmt_dirty = true;
            }
            if hdr.tag_name(key as usize) == Some(b"LEN") {
                self.rlen = self.rlen_now(hdr);
            }
            return;
        }
        let ns = self.n_sample.max(1);
        let nps = n / ns;
        let beg = self.fbuf.len();
        enc_int1(&mut self.fbuf, key);
        let v0 = self.fbuf.len();
        match ty {
            TagType::Integer => {
                let mut body = std::mem::take(&mut self.tmp);
                body.clear();
                enc_vint(&mut body, &self.ints[..n], nps);
                self.fbuf.extend_from_slice(&body);
                self.tmp = body;
            }
            TagType::Float => {
                enc_size(&mut self.fbuf, nps, BT_FLOAT);
                for &w in &self.words[..n] {
                    self.fbuf.extend_from_slice(&w.to_le_bytes());
                }
            }
            TagType::String | TagType::Flag => {
                enc_size(&mut self.fbuf, nps, BT_CHAR);
                self.fbuf.extend_from_slice(&self.bytes[..nps * ns]);
            }
        }
        let (pn, pty, val) = dec_size(&self.fbuf, v0).expect("encoded");
        let ent = Ent { key, beg, val, end: self.fbuf.len(), n: pn, ty: pty, live: true };
        match idx {
            Some(i) => self.fmt[i] = ent,
            None => {
                if hdr.tag_name(key as usize) == Some(b"GT") {
                    self.fmt.insert(0, ent);
                } else {
                    self.fmt.push(ent);
                }
            }
        }
        self.fmt_dirty = true;
        if hdr.tag_name(key as usize) == Some(b"LEN") {
            self.rlen = self.rlen_now(hdr);
        }
    }

    /// `bcf_update_alleles_str` with the alleles joined by commas (and so
    /// split on them again).
    fn update_alleles(&mut self, hdr: &BcfHeader, joined: &[u8]) {
        self.abuf.clear();
        self.als.clear();
        let mut s = 0;
        for part in joined.split(|&c| c == b',') {
            self.abuf.extend_from_slice(part);
            self.als.push((s, self.abuf.len()));
            s = self.abuf.len();
        }
        self.als_dirty = true;
        self.rlen = self.rlen_now(hdr);
    }

    /// htslib's `get_rlen` on the record as it stands.
    fn rlen_now(&mut self, hdr: &BcfHeader) -> i64 {
        let mut buf = std::mem::take(&mut self.tmp);
        buf.clear();
        let (n_info, n_fmt, l_shared) = self.sections(&mut buf);
        let (shared, indiv) = buf.split_at(l_shared);
        let r = get_rlen(hdr, self.pos, self.als.len(), n_info, self.n_sample, n_fmt, shared, indiv);
        self.tmp = buf;
        r
    }

    /// Appends the shared section, then the sample section, as `bcf1_sync`
    /// makes them; returns the INFO and FORMAT counts and the shared
    /// section's length.
    fn sections(&self, out: &mut Vec<u8>) -> (usize, usize, usize) {
        let at = out.len();
        let shared = &mut *out;
        let s0 = &self.shared0;
        shared.extend_from_slice(&s0[self.id.0..self.id.1]);
        if self.als_dirty {
            for &(s, e) in &self.als {
                // htslib encodes strlen of each allele
                let a = &self.abuf[s..e];
                let a = &a[..memchr::memchr(0, a).unwrap_or(a.len())];
                enc_size(shared, a.len(), BT_CHAR);
                shared.extend_from_slice(a);
            }
        } else {
            shared.extend_from_slice(&s0[self.als0.0..self.als0.1]);
        }
        if (self.info_dirty || self.als_dirty) && self.n_flt == 0 {
            // htslib encodes an empty FILTER again
            shared.push(0);
        } else {
            shared.extend_from_slice(&s0[self.flt.0..self.flt.1]);
        }
        let n_info = extend_live(shared, &self.ibuf, &self.info);
        if !self.info_dirty {
            shared.extend_from_slice(&s0[self.info_trail.0..self.info_trail.1]);
        }
        let l_shared = out.len() - at;
        let indiv = out;
        let mut n_fmt = 0;
        if self.n_sample > 0 {
            n_fmt = extend_live(indiv, &self.fbuf, &self.fmt);
            if !self.fmt_dirty {
                indiv.extend_from_slice(&self.fmt_trail);
            }
        }
        (n_info, n_fmt, l_shared)
    }

    /// Appends the record to `out` as `bcf_write` writes it.
    pub fn write(&self, out: &mut Vec<u8>) {
        let at = out.len();
        out.extend_from_slice(&[0u8; FIXED]);
        let (n_info, n_fmt, l_shared) = self.sections(out);
        let l_indiv = out.len() - at - FIXED - l_shared;
        let n_fmt = if self.n_sample == 0 { 0 } else { n_fmt };
        let f = &mut out[at..at + FIXED];
        f[0..4].copy_from_slice(&(l_shared as u32 + 24).to_le_bytes());
        f[4..8].copy_from_slice(&(l_indiv as u32).to_le_bytes());
        f[8..12].copy_from_slice(&self.rid.to_le_bytes());
        f[12..16].copy_from_slice(&(self.pos as u32).to_le_bytes());
        f[16..20].copy_from_slice(&(self.rlen as u32).to_le_bytes());
        f[20..24].copy_from_slice(&self.qual.to_le_bytes());
        f[24..26].copy_from_slice(&(n_info as u16).to_le_bytes());
        f[26..28].copy_from_slice(&(self.als.len() as u16).to_le_bytes());
        f[28..32].copy_from_slice(&((n_fmt as u32) << 24 | (self.n_sample as u32 & 0xff_ffff)).to_le_bytes());
    }

    /// `bcf_remove_allele_set` (vcfutils.c): removes the alleles marked in
    /// `rm` (index 0 is never removed) and the values of Number=A, R and G
    /// INFO and FORMAT fields that belong to them, and renumbers GT.
    /// `hdr` is the header htslib is given: its sample count is the one
    /// htslib reads FORMAT values for.
    pub fn remove_alleles(&mut self, hdr: &BcfHeader, rm: &[bool]) -> Result<()> {
        let n_ori = self.als.len();
        let mut map = vec![0i32; n_ori];
        let mut joined = Vec::new();
        joined.extend_from_slice(self.allele(0));
        let mut nrm = 0;
        let mut j = 1;
        let mut have_cnv_tr = false;
        for (i, m) in map.iter_mut().enumerate().skip(1) {
            if self.allele(i) == b"<CNV:TR>" {
                have_cnv_tr = true;
            }
            if rm.get(i).copied().unwrap_or(false) {
                *m = -1;
                nrm += 1;
                continue;
            }
            joined.push(b',');
            joined.extend_from_slice(self.allele(i));
            *m = j;
            j += 1;
        }
        if nrm == 0 {
            return Ok(());
        }
        let n_r_ori = n_ori;
        let n_r_new = n_ori - nrm;
        if n_r_new == 0 {
            bail!("cannot remove the reference allele");
        }
        let n_a_ori = n_r_ori - 1;
        let n_a_new = n_r_new - 1;
        let n_g_ori = n_r_ori * (n_r_ori + 1) / 2;
        let n_g_new = n_r_new * (n_r_new + 1) / 2;
        let removed = |i: usize| rm.get(i).copied().unwrap_or(false) && i > 0 && i < n_ori;
        self.update_alleles(hdr, &joined);
        if have_cnv_tr {
            bail!("removing alleles from a record with a <CNV:TR> allele is not supported");
        }
        // INFO: Number=A, R and G
        let mut str_out: Vec<u8> = Vec::new();
        for i in 0..self.info.len() {
            let key = self.info[i].key;
            let Some(def) = hdr.info(key as usize) else { continue };
            let name = hdr.tag_name(key as usize).unwrap_or_default();
            let mut vlen = def.number;
            let multiple = if vlen == TagNumber::Var { special_info_multiple(name) } else { 1 };
            if multiple > 1 {
                vlen = TagNumber::A;
            }
            if !matches!(vlen, TagNumber::A | TagNumber::R | TagNumber::G) {
                continue;
            }
            let ty = def.ty;
            if ty == TagType::Flag {
                continue;
            }
            let name = name.to_vec();
            let nret = match self.get_info_values(key, ty) {
                Got::Err(e) => bail!("could not read INFO/{} [{e}]", String::from_utf8_lossy(&name)),
                Got::Ints(n) | Got::Floats(n) | Got::Str(n) => n,
            };
            if nret == 0 {
                continue;
            }
            if ty == TagType::String {
                let dat = std::mem::take(&mut self.bytes);
                let s = &dat[..memchr::memchr(0, &dat).unwrap_or(dat.len())];
                let first = s.first().copied().unwrap_or(0);
                str_out.clear();
                let mut se = 0usize;
                let mut ss = 0usize;
                if matches!(vlen, TagNumber::A | TagNumber::R) {
                    let (nexp, inc) =
                        if vlen == TagNumber::A { (n_a_ori * multiple, 1) } else { (n_r_ori, 0) };
                    let mut jj = 0;
                    while jj < nexp {
                        if se >= s.len() {
                            break;
                        }
                        while se < s.len() && s[se] != b',' {
                            se += 1;
                        }
                        if removed(jj / multiple + inc) {
                            if se < s.len() {
                                se += 1;
                            }
                            ss = se;
                            jj += 1;
                            continue;
                        }
                        if !str_out.is_empty() {
                            str_out.push(b',');
                        }
                        str_out.extend_from_slice(&s[ss..se]);
                        if se < s.len() {
                            se += 1;
                        }
                        ss = se;
                        jj += 1;
                    }
                    if jj == 1 && first == b'.' {
                        self.bytes = dat;
                        continue;
                    }
                    if jj != nexp {
                        bail!(
                            "unexpected number of values in INFO/{}: expected {nexp}, found {jj}",
                            String::from_utf8_lossy(&name)
                        );
                    }
                } else {
                    let mut n = 0;
                    'outer: for a in 0..n_r_ori {
                        for b in 0..=a {
                            if se >= s.len() {
                                break;
                            }
                            while se < s.len() && s[se] != b',' {
                                se += 1;
                            }
                            n += 1;
                            if removed(a) || removed(b) {
                                if se < s.len() {
                                    se += 1;
                                }
                                ss = se;
                                continue;
                            }
                            if !str_out.is_empty() {
                                str_out.push(b',');
                            }
                            str_out.extend_from_slice(&s[ss..se]);
                            if se < s.len() {
                                se += 1;
                            }
                            ss = se;
                        }
                        if se >= s.len() {
                            break 'outer;
                        }
                    }
                    if n == 1 && first == b'.' {
                        self.bytes = dat;
                        continue;
                    }
                    if n != n_g_ori {
                        bail!(
                            "unexpected number of values in INFO/{}: expected Number=G={n_g_ori}, found {n}",
                            String::from_utf8_lossy(&name)
                        );
                    }
                }
                self.bytes = dat;
                self.bytes.clear();
                self.bytes.extend_from_slice(&str_out);
                let n = self.bytes.len();
                self.update_info_from(hdr, key, ty, n);
                continue;
            }
            if nret == 1 {
                // a single missing value is left alone
                let e = self.info[i];
                let d = &self.ibuf[e.val..e.end];
                let missing = match e.ty {
                    BT_INT8 => d[0] as i8 == i8::MIN,
                    BT_INT16 => i16::from_le_bytes([d[0], d[1]]) == i16::MIN,
                    BT_INT32 => i32::from_le_bytes(d[..4].try_into().expect("4")) == INT32_MISSING,
                    BT_FLOAT => u32::from_le_bytes(d[..4].try_into().expect("4")) == FLOAT_MISSING,
                    t => bail!("unexpected type {t} in INFO/{}", String::from_utf8_lossy(&name)),
                };
                if missing {
                    continue;
                }
            }
            let ndat;
            if matches!(vlen, TagNumber::A | TagNumber::R) {
                let (ntop, inc) = if vlen == TagNumber::A {
                    if nret != n_a_ori * multiple {
                        bail!(
                            "unexpected number of values in INFO/{}: expected {}, found {nret}",
                            String::from_utf8_lossy(&name),
                            n_a_ori * multiple
                        );
                    }
                    ndat = n_a_new * multiple;
                    (n_a_ori * multiple, 1)
                } else {
                    if nret != n_r_ori {
                        bail!(
                            "unexpected number of values in INFO/{}: expected Number=R={n_r_ori}, found {nret}",
                            String::from_utf8_lossy(&name)
                        );
                    }
                    ndat = n_r_new;
                    (n_r_ori, 0)
                };
                let mut k = 0;
                for jj in 0..ntop {
                    let end = match ty {
                        TagType::Integer => self.ints[jj] == INT32_END,
                        _ => self.words[jj] == FLOAT_END,
                    };
                    if end {
                        match ty {
                            TagType::Integer => self.ints[k] = self.ints[jj],
                            _ => self.words[k] = self.words[jj],
                        }
                        break;
                    }
                    if removed(jj / multiple + inc) {
                        continue;
                    }
                    match ty {
                        TagType::Integer => self.ints[k] = self.ints[jj],
                        _ => self.words[k] = self.words[jj],
                    }
                    k += 1;
                }
            } else {
                if nret != n_g_ori {
                    bail!(
                        "unexpected number of values in INFO/{}: expected Number=G={n_g_ori}, found {nret}",
                        String::from_utf8_lossy(&name)
                    );
                }
                ndat = n_g_new;
                let (mut l_ori, mut l_new) = (0usize, 0usize);
                'g: for a in 0..n_r_ori {
                    for b in 0..=a {
                        let end = match ty {
                            TagType::Integer => self.ints[l_ori] == INT32_END,
                            _ => self.words[l_ori] == FLOAT_END,
                        };
                        if end {
                            match ty {
                                TagType::Integer => self.ints[l_new] = self.ints[l_ori],
                                _ => self.words[l_new] = self.words[l_ori],
                            }
                            break 'g;
                        }
                        if !(removed(a) || removed(b)) {
                            match ty {
                                TagType::Integer => self.ints[l_new] = self.ints[l_ori],
                                _ => self.words[l_new] = self.words[l_ori],
                            }
                            l_new += 1;
                        }
                        l_ori += 1;
                    }
                }
            }
            // values past those read are what htslib's buffer held: pad
            match ty {
                TagType::Integer => self.ints.resize(self.ints.len().max(ndat), INT32_END),
                _ => self.words.resize(self.words.len().max(ndat), FLOAT_END),
            }
            self.update_info_from(hdr, key, ty, ndat);
        }

        let nsmpl = hdr.samples().len();
        // GT: allele numbers may have changed
        if (1..n_r_ori).any(|i| map[i] != i as i32)
            && let Some(gt) = hdr.tag_id(b"GT").filter(|&g| hdr.format(g).is_some())
        {
            let gt = gt as i32;
            if hdr.format(gt as usize).map(|d| d.ty) != Some(TagType::String) {
                bail!("FORMAT/GT is not of Type=String");
            }
            if let Got::Ints(nret) = self.get_fmt_values(gt, TagType::Integer, nsmpl)?
                && nret > 0
            {
                let per = nret / self.n_sample;
                for s in 0..self.n_sample {
                    for jj in 0..per {
                        let v = self.ints[s * per + jj];
                        if v >> 1 == 0 {
                            continue;
                        }
                        if v == INT32_END {
                            break;
                        }
                        let al = (v >> 1) - 1;
                        if al < 0 || al as usize >= n_r_ori {
                            bail!("problem updating genotypes: allele {al} of {n_r_ori}");
                        }
                        let m = map[al as usize];
                        self.ints[s * per + jj] = (if m < 0 { 0 } else { (m + 1) << 1 }) | (v & 1);
                    }
                }
                self.update_fmt_from(hdr, gt, TagType::Integer, per * self.n_sample);
            }
        }
        // local alleles
        if let Some(laa) = hdr.tag_id(b"LAA").filter(|&g| hdr.format(g).is_some())
            && self.fmt_index(laa as i32).is_some_and(|i| self.fmt[i].live)
        {
            bail!("removing alleles from a record with FORMAT/LAA (local alleles) is not supported");
        }
        // FORMAT: Number=A, R and G
        for i in 0..self.fmt.len() {
            let key = self.fmt[i].key;
            let Some(def) = hdr.format(key as usize) else { continue };
            let vlen = def.number;
            let is_local = matches!(vlen, TagNumber::LA | TagNumber::LG | TagNumber::LR);
            if !matches!(vlen, TagNumber::A | TagNumber::R | TagNumber::G) && !is_local {
                continue;
            }
            let ty = def.ty;
            if ty == TagType::Flag {
                continue;
            }
            let name = hdr.tag_name(key as usize).unwrap_or_default().to_vec();
            let got = if name == b"GT" {
                if ty != TagType::String {
                    bail!("FORMAT/GT is not of Type=String");
                }
                self.get_fmt_values(key, TagType::String, nsmpl)?
            } else {
                self.get_fmt_values(key, ty, nsmpl)?
            };
            let nret = match got {
                Got::Err(e) => bail!("could not read FORMAT/{} [{e}]", String::from_utf8_lossy(&name)),
                Got::Ints(n) | Got::Floats(n) | Got::Str(n) => n,
            };
            if nret == 0 {
                continue;
            }
            if is_local {
                bail!(
                    "no LAA data, which FORMAT/{} (Number=LA, LG or LR) needs",
                    String::from_utf8_lossy(&name)
                );
            }
            let ns = self.n_sample;
            if ty == TagType::String {
                let size = nret / ns;
                let dat = std::mem::take(&mut self.bytes);
                str_out.clear();
                for s in 0..ns {
                    let smp = &dat[s * size..(s + 1) * size];
                    let first = smp.first().copied().unwrap_or(0);
                    let l0 = str_out.len();
                    let mut ptr = 0usize;
                    let mut ss = 0usize;
                    let mut k_dst = 0;
                    if matches!(vlen, TagNumber::A | TagNumber::R) {
                        let (nexp, inc) = if vlen == TagNumber::A { (n_a_ori, 1) } else { (n_r_ori, 0) };
                        let mut k_src = 0;
                        while k_src < nexp {
                            if ptr >= size || smp[ptr] == 0 {
                                break;
                            }
                            while ptr < size && smp[ptr] != 0 && smp[ptr] != b',' {
                                ptr += 1;
                            }
                            if map[k_src + inc] < 0 {
                                ptr += 1;
                                ss = ptr;
                                k_src += 1;
                                continue;
                            }
                            if k_dst > 0 {
                                str_out.push(b',');
                            }
                            str_out.extend_from_slice(&smp[ss..ptr.min(size)]);
                            ptr += 1;
                            ss = ptr;
                            k_dst += 1;
                            k_src += 1;
                        }
                        if k_src != nexp && !(k_src == 1 && first == b'.') {
                            bail!(
                                "unexpected number of values in FORMAT/{}: expected {nexp}, found {k_src}",
                                String::from_utf8_lossy(&name)
                            );
                        }
                        let l = str_out.len() - l0;
                        for x in l..size {
                            str_out.push(if x == 0 { b'.' } else { 0 });
                        }
                    } else {
                        let mut nexp = 0;
                        let mut p = 0;
                        while p < size {
                            if smp[p] == 0 {
                                break;
                            }
                            if smp[p] == b',' {
                                nexp += 1;
                            }
                            p += 1;
                        }
                        if p != 0 {
                            nexp += 1;
                        }
                        if nexp != n_g_ori && nexp != n_r_ori && !(nexp == 1 && first == b'.') {
                            bail!(
                                "unexpected number of values in FORMAT/{}: expected Number=G={n_g_ori} (diploid) or {n_r_ori} (haploid), found {nexp}",
                                String::from_utf8_lossy(&name)
                            );
                        }
                        if nexp == 1 && first == b'.' {
                            str_out.push(b'.');
                        } else if nexp == n_g_ori {
                            'd: for a in 0..n_r_ori {
                                for b in 0..=a {
                                    if ptr >= size || smp[ptr] == 0 {
                                        break;
                                    }
                                    while ptr < size && smp[ptr] != 0 && smp[ptr] != b',' {
                                        ptr += 1;
                                    }
                                    if map[a] < 0 || map[b] < 0 {
                                        ptr += 1;
                                        ss = ptr;
                                        continue;
                                    }
                                    if k_dst > 0 {
                                        str_out.push(b',');
                                    }
                                    str_out.extend_from_slice(&smp[ss..ptr.min(size)]);
                                    ptr += 1;
                                    ss = ptr;
                                    k_dst += 1;
                                }
                                if ptr >= size || smp[ptr] == 0 {
                                    break 'd;
                                }
                            }
                        } else {
                            let mut k_src = 0;
                            while k_src < n_r_ori {
                                if ptr >= size || smp[ptr] == 0 {
                                    break;
                                }
                                while ptr < size && smp[ptr] != 0 && smp[ptr] != b',' {
                                    ptr += 1;
                                }
                                if map[k_src] < 0 {
                                    ptr += 1;
                                    ss = ptr;
                                    k_src += 1;
                                    continue;
                                }
                                if k_dst > 0 {
                                    str_out.push(b',');
                                }
                                str_out.extend_from_slice(&smp[ss..ptr.min(size)]);
                                ptr += 1;
                                ss = ptr;
                                k_dst += 1;
                                k_src += 1;
                            }
                            if k_src != n_r_ori {
                                bail!(
                                    "unexpected number of values in FORMAT/{}: expected {n_r_ori} (haploid), found {k_src}",
                                    String::from_utf8_lossy(&name)
                                );
                            }
                        }
                        let l = str_out.len() - l0;
                        str_out.resize(str_out.len() + size.saturating_sub(l), 0);
                    }
                }
                self.bytes = dat;
                self.bytes.clear();
                self.bytes.extend_from_slice(&str_out);
                let n = self.bytes.len();
                // htslib passes the byte count; the size per sample is n / samples
                self.update_fmt_str(hdr, key, n);
                continue;
            }
            let nori = nret / ns;
            if nori == 1 && !(vlen == TagNumber::A && nori == n_a_ori) {
                // every sample missing: left alone
                let e = self.fmt[i];
                let d = &self.fbuf[e.val..e.end];
                let size = e.n << shift(e.ty);
                let mut all_missing = true;
                for s in 0..ns {
                    let p = &d[s * size..];
                    let miss = match e.ty {
                        BT_INT8 => p[0] as i8 == i8::MIN,
                        BT_INT16 => i16::from_le_bytes([p[0], p[1]]) == i16::MIN,
                        BT_INT32 => i32::from_le_bytes(p[..4].try_into().expect("4")) == INT32_MISSING,
                        BT_FLOAT => u32::from_le_bytes(p[..4].try_into().expect("4")) == FLOAT_MISSING,
                        t => bail!("unexpected type {t} in FORMAT/{}", String::from_utf8_lossy(&name)),
                    };
                    if !miss {
                        all_missing = false;
                        break;
                    }
                }
                if all_missing {
                    continue;
                }
            }
            let int = ty == TagType::Integer;
            let ndat;
            if matches!(vlen, TagNumber::A | TagNumber::R) || (vlen == TagNumber::G && nori == n_r_ori) {
                let (nnew, inc) = match vlen {
                    TagNumber::A => {
                        if nori != n_a_ori {
                            bail!(
                                "unexpected number of values in FORMAT/{}: expected Number=A={n_a_ori}, found {nori}",
                                String::from_utf8_lossy(&name)
                            );
                        }
                        (n_a_new, 1)
                    }
                    TagNumber::R => {
                        if nori != n_r_ori {
                            bail!(
                                "unexpected number of values in FORMAT/{}: expected Number=R={n_r_ori}, found {nori}",
                                String::from_utf8_lossy(&name)
                            );
                        }
                        (n_r_new, 0)
                    }
                    _ => (n_r_new, 0),
                };
                ndat = nnew * ns;
                for s in 0..ns {
                    let src = s * nori;
                    let dst = s * nnew;
                    let mut k_dst = 0;
                    for k_src in 0..nori {
                        let end = if int { self.ints[src + k_src] == INT32_END } else { self.words[src + k_src] == FLOAT_END };
                        if end {
                            break;
                        }
                        if map[k_src + inc] < 0 {
                            continue;
                        }
                        if int {
                            self.ints[dst + k_dst] = self.ints[src + k_src];
                        } else {
                            self.words[dst + k_dst] = self.words[src + k_src];
                        }
                        k_dst += 1;
                    }
                    if k_dst == 0 {
                        if int {
                            self.ints[dst] = INT32_MISSING;
                        } else {
                            self.words[dst] = FLOAT_MISSING;
                        }
                        k_dst += 1;
                    }
                    while k_dst < nnew {
                        if int {
                            self.ints[dst + k_dst] = INT32_END;
                        } else {
                            self.words[dst + k_dst] = FLOAT_END;
                        }
                        k_dst += 1;
                    }
                }
            } else {
                if nori != n_g_ori {
                    bail!(
                        "unexpected number of values in FORMAT/{}: expected Number=G={n_g_ori}, found {nori}",
                        String::from_utf8_lossy(&name)
                    );
                }
                ndat = n_g_new * ns;
                for s in 0..ns {
                    let src = s * nori;
                    let dst = s * n_g_new;
                    let is_end = |r: &EditRec, k: usize| {
                        if int { r.ints[src + k] == INT32_END } else { r.words[src + k] == FLOAT_END }
                    };
                    let mut nset = 0;
                    for k in 0..n_g_ori {
                        if is_end(self, k) {
                            break;
                        }
                        nset += 1;
                    }
                    let mut k_dst = 0;
                    if nset == n_r_ori {
                        for k_src in 0..n_r_ori {
                            if map[k_src] < 0 {
                                continue;
                            }
                            if int {
                                self.ints[dst + k_dst] = self.ints[src + k_src];
                            } else {
                                self.words[dst + k_dst] = self.words[src + k_src];
                            }
                            k_dst += 1;
                        }
                    } else {
                        let mut k_src: usize = 0;
                        'dip: for a in 0..n_r_ori {
                            for b in 0..=a {
                                if is_end(self, k_src) {
                                    if int {
                                        self.ints[dst + k_dst] = self.ints[src + k_src];
                                    } else {
                                        self.words[dst + k_dst] = self.words[src + k_src];
                                    }
                                    break 'dip;
                                }
                                if map[a] >= 0 && map[b] >= 0 {
                                    if int {
                                        self.ints[dst + k_dst] = self.ints[src + k_src];
                                    } else {
                                        self.words[dst + k_dst] = self.words[src + k_src];
                                    }
                                    k_dst += 1;
                                }
                                k_src += 1;
                            }
                        }
                    }
                    while k_dst < n_g_new {
                        if int {
                            self.ints[dst + k_dst] = INT32_END;
                        } else {
                            self.words[dst + k_dst] = FLOAT_END;
                        }
                        k_dst += 1;
                    }
                }
            }
            self.update_fmt_from(hdr, key, ty, ndat);
        }
        Ok(())
    }

    /// `bcf_update_format` for a String field of `n` bytes (all samples).
    fn update_fmt_str(&mut self, hdr: &BcfHeader, key: i32, n: usize) {
        self.update_fmt_from(hdr, key, TagType::String, n);
    }
}

/// `is_special_info_type`: INFO fields with Number=. that hold two
/// (CICN, CIEND, CILEN, CIPOS) or four (MEINFO, METRANS) values per ALT.
fn special_info_multiple(name: &[u8]) -> usize {
    match name {
        b"CICN" | b"CIEND" | b"CILEN" | b"CIPOS" => 2,
        b"MEINFO" | b"METRANS" => 4,
        _ => 1,
    }
}
