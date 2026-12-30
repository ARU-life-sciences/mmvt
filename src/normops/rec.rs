//! Records as htslib builds them through its `bcf_update_*` calls, and
//! values as its `bcf_get_*` calls read them, for the options of `bcftools
//! norm` that make new records out of old ones (`-m`, `-a`, `-c s`).
//!
//! [`Built`] is an unpacked `bcf1_t` that has not been synced yet: each
//! INFO and FORMAT field is held as the block htslib encodes for it (key,
//! type and values), in the order htslib keeps them, and
//! [`Built::encode`] writes the record as `bcf1_sync` and `bcf_write`
//! would. The getters ([`info_nums`] and so on) read a [`BcfRecord`] as
//! `bcf_get_info_values` and `bcf_get_format_values` do: missing values
//! and vector ends in their 32-bit forms, INFO vectors cut at the first
//! vector end, FORMAT vectors padded with vector ends after the first.

use crate::bcf::{
    BT_CHAR, BT_FLOAT, BT_INT8, BT_INT16, BT_INT32, BT_NULL, BcfHeader, BcfRecord, FLOAT_END, FLOAT_MISSING, INT32_END,
    INT32_MISSING, TagType, Values, enc_int1, enc_size, enc_vchar, enc_vint, get_rlen, put_fixed,
};
use std::sync::Arc;

/// What a getter gives instead of values (htslib's negative returns).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Miss {
    /// -1: the tag is not in the header (as INFO or FORMAT)
    NoHeader,
    /// -2: the header gives it another type, or the record stores one
    /// htslib can't read as asked
    Type,
    /// -3: the record doesn't have it
    Absent,
}

/// A number as htslib's split and merge code handles it: an int32, or a
/// float's bits.
pub(crate) trait Num: Copy + PartialEq + Default {
    const MISSING: Self;
    const END: Self;
    /// The header type that reads as this
    const TYPE: TagType;
    /// `a += b` as C does it
    fn add(self, o: Self) -> Self;
    /// A word of htslib's getter buffer, read as this type
    fn from_word(w: u32) -> Self;
    /// The word htslib's buffers hold for this value
    fn to_word(self) -> u32;
}

impl Num for i32 {
    const MISSING: i32 = INT32_MISSING;
    const END: i32 = INT32_END;
    const TYPE: TagType = TagType::Integer;
    fn add(self, o: i32) -> i32 {
        self.wrapping_add(o)
    }
    fn from_word(w: u32) -> i32 {
        w as i32
    }
    fn to_word(self) -> u32 {
        self as u32
    }
}

impl Num for u32 {
    const MISSING: u32 = FLOAT_MISSING;
    const END: u32 = FLOAT_END;
    const TYPE: TagType = TagType::Float;
    fn add(self, o: u32) -> u32 {
        (f32::from_bits(self) + f32::from_bits(o)).to_bits()
    }
    fn from_word(w: u32) -> u32 {
        w
    }
    fn to_word(self) -> u32 {
        self
    }
}

/// One stored value as the word htslib's getters write for it: integers
/// widened to int32 (missing and vector end to int32's), floats as their
/// bits, whatever type was asked for (htslib converts by the stored type).
/// None for a type the getters refuse.
#[inline]
fn word(v: &Values, t: u8, j: usize) -> Option<(u32, bool, bool)> {
    let b = v.as_bytes();
    Some(match t {
        BT_INT8 => {
            let x = b[j] as i8;
            match x {
                i8::MIN => (INT32_MISSING as u32, true, false),
                -127 => (INT32_END as u32, false, true),
                x => (x as i32 as u32, false, false),
            }
        }
        BT_INT16 => {
            let x = i16::from_le_bytes([b[2 * j], b[2 * j + 1]]);
            match x {
                i16::MIN => (INT32_MISSING as u32, true, false),
                -32767 => (INT32_END as u32, false, true),
                x => (x as i32 as u32, false, false),
            }
        }
        BT_INT32 => {
            let x = i32::from_le_bytes([b[4 * j], b[4 * j + 1], b[4 * j + 2], b[4 * j + 3]]);
            (x as u32, x == INT32_MISSING, x == INT32_END)
        }
        BT_FLOAT => {
            let x = u32::from_le_bytes([b[4 * j], b[4 * j + 1], b[4 * j + 2], b[4 * j + 3]]);
            (x, x == FLOAT_MISSING, x == FLOAT_END)
        }
        _ => return None,
    })
}

fn info_field<'a>(rec: &BcfRecord<'a>, key: usize) -> Option<Values<'a>> {
    rec.info().find(|f| f.key == key).map(|f| f.values)
}

/// `bcf_get_info_int32` or `bcf_get_info_float` (as `T`): the values up to
/// the first vector end.
pub(crate) fn info_nums<T: Num>(rec: &BcfRecord, hdr: &BcfHeader, key: usize, out: &mut Vec<T>) -> Result<usize, Miss> {
    let def = hdr.info(key).ok_or(Miss::NoHeader)?;
    if def.ty != T::TYPE {
        return Err(Miss::Type);
    }
    let v = info_field(rec, key).ok_or(Miss::Absent)?;
    out.clear();
    let t = v.type_code();
    for j in 0..v.len() {
        let (w, _, end) = word(&v, t, j).ok_or(Miss::Type)?;
        if end {
            break;
        }
        out.push(T::from_word(w));
    }
    Ok(out.len())
}

/// `bcf_get_info_string`: the stored bytes (`info->len` of them).
pub(crate) fn info_string<'a>(rec: &BcfRecord<'a>, hdr: &BcfHeader, key: usize) -> Result<&'a [u8], Miss> {
    let def = hdr.info(key).ok_or(Miss::NoHeader)?;
    if def.ty != TagType::String {
        return Err(Miss::Type);
    }
    let v = info_field(rec, key).ok_or(Miss::Absent)?;
    let b = v.as_bytes();
    Ok(&b[..v.len().min(b.len())])
}

/// `bcf_get_format_int32` or `bcf_get_format_float` (as `T`;
/// `bcf_get_genotypes` for GT, which the header declares a String): every
/// sample's values, `n` per sample, padded with vector ends after the
/// first; returns `n`.
pub(crate) fn fmt_nums<T: Num>(rec: &BcfRecord, hdr: &BcfHeader, key: usize, out: &mut Vec<T>) -> Result<usize, Miss> {
    let def = hdr.format(key).ok_or(Miss::NoHeader)?;
    let want = if hdr.tag_name(key) == Some(b"GT") { TagType::String } else { T::TYPE };
    if def.ty != want {
        return Err(Miss::Type);
    }
    let f = rec.format().find(|f| f.key == key).ok_or(Miss::Absent)?;
    let t = f.type_code();
    if !matches!(t, BT_INT8 | BT_INT16 | BT_INT32 | BT_FLOAT) {
        return Err(Miss::Type);
    }
    out.clear();
    let ns = hdr.samples().len();
    for s in 0..ns.min(rec.n_sample()) {
        let v = f.sample(s);
        let mut j = 0;
        while j < f.n {
            let (w, miss, end) = word(&v, t, j).ok_or(Miss::Type)?;
            j += 1;
            if !miss && end {
                out.push(T::END);
                break;
            }
            out.push(T::from_word(w));
        }
        for _ in j..f.n {
            out.push(T::END);
        }
    }
    Ok(f.n)
}

/// `bcf_get_format_char`: every sample's bytes, `n` per sample; returns `n`.
pub(crate) fn fmt_chars<'a>(rec: &BcfRecord<'a>, hdr: &BcfHeader, key: usize) -> Result<(&'a [u8], usize), Miss> {
    let def = hdr.format(key).ok_or(Miss::NoHeader)?;
    if def.ty != TagType::String || hdr.tag_name(key) == Some(b"GT") {
        return Err(Miss::Type);
    }
    let f = rec.format().find(|f| f.key == key).ok_or(Miss::Absent)?;
    let all = f.values();
    let b = all.as_bytes();
    let n = f.n * hdr.samples().len();
    Ok((&b[..n.min(b.len())], f.n))
}

#[derive(Clone, Copy, Debug)]
struct Slot {
    key: i32,
    /// the block in the arena; None once removed
    at: Option<(usize, usize)>,
}

/// A record built field by field as htslib builds one with
/// `bcf_update_*`; see the [module docs](self).
#[derive(Default)]
pub(crate) struct Built {
    pub rid: i32,
    pub pos: i64,
    pub qual: u32,
    pub n_sample: usize,
    /// `d.id`, `.` when there is none
    id: Vec<u8>,
    alleles: Vec<u8>,
    allele_ends: Vec<usize>,
    flt: Vec<i32>,
    arena: Vec<u8>,
    info: Vec<Slot>,
    fmt: Vec<Slot>,
    /// the position htslib last worked rlen out at (None: never)
    rlen_pos: Option<i64>,
    /// an rlen set from outside (kept by set_allele_case)
    rlen_keep: Option<i64>,
    shared: Vec<u8>,
    indiv: Vec<u8>,
    /// the header the `bcf_update_*` calls are made through, when it is not
    /// the one the record was read with: bcftools norm builds split and
    /// joined records through the header it made before reading, so a field
    /// whose INFO or FORMAT line htslib added since (for a name the input's
    /// header lacks) is refused and left out (BCF-60). Kept by `clear`.
    pub gate: Option<Arc<BcfHeader>>,
    /// the fields `gate` refused, counted over every record (kept by
    /// `clear`)
    pub dropped: u64,
}

impl Built {
    /// Whether `bcf_update_info` (`info`) or `bcf_update_format` refuses
    /// `key`, which the header updates go through doesn't define as one.
    fn refused(&mut self, info: bool, key: i32) -> bool {
        let r = self.gate.as_ref().is_some_and(|g| {
            let k = key as usize;
            if info { g.info(k).is_none() } else { g.format(k).is_none() }
        });
        self.dropped += u64::from(r);
        r
    }

    /// `bcf_clear`: QUAL missing, no fields.
    pub fn clear(&mut self) {
        self.rid = 0;
        self.pos = 0;
        self.qual = FLOAT_MISSING;
        self.n_sample = 0;
        self.id.clear();
        self.alleles.clear();
        self.allele_ends.clear();
        self.flt.clear();
        self.arena.clear();
        self.info.clear();
        self.fmt.clear();
        self.rlen_pos = None;
        self.rlen_keep = None;
    }

    /// `bcf_update_id`.
    pub fn update_id(&mut self, id: &[u8]) {
        self.id.clear();
        self.id.extend_from_slice(if id.is_empty() { b"." } else { id });
    }

    /// `bcf_add_id`: `id` added after a `;` unless it is there already.
    pub fn add_id(&mut self, id: &[u8]) {
        let len = id.len();
        let cur = &self.id;
        // htslib looks for the id as a ;-separated item
        let mut start = 0;
        while start <= cur.len() {
            let Some(off) = memchr::memmem::find(&cur[start..], id) else { break };
            let at = start + off;
            let after = cur.get(at + len).copied();
            if after.is_some() && after != Some(b';') {
                start = at + 1;
                continue;
            }
            if at == 0 || cur[at - 1] == b';' {
                return;
            }
            start = at + 1;
        }
        if self.id == b"." {
            self.id.clear();
        } else {
            self.id.push(b';');
        }
        self.id.extend_from_slice(id);
    }

    /// `bcf_update_alleles`: also works rlen out again, at the current
    /// position.
    pub fn update_alleles<'b>(&mut self, alleles: impl IntoIterator<Item = &'b [u8]>) {
        self.alleles.clear();
        self.allele_ends.clear();
        for a in alleles {
            // C strings: an allele ends at a NUL
            let a = match memchr::memchr(0, a) {
                Some(i) => &a[..i],
                None => a,
            };
            self.alleles.extend_from_slice(a);
            self.allele_ends.push(self.alleles.len());
        }
        self.rlen_pos = Some(self.pos);
        self.rlen_keep = None;
    }

    pub fn n_allele(&self) -> usize {
        self.allele_ends.len()
    }

    pub fn allele(&self, i: usize) -> &[u8] {
        let s = if i == 0 { 0 } else { self.allele_ends[i - 1] };
        &self.alleles[s..self.allele_ends[i]]
    }

    /// `bcf_update_filter`.
    pub fn update_filter(&mut self, ids: &[i32]) {
        self.flt.clear();
        self.flt.extend_from_slice(ids);
    }

    /// `bcf_add_filter`: PASS replaces everything; anything else replaces
    /// a lone PASS.
    pub fn add_filter(&mut self, id: i32) {
        if self.flt.contains(&id) {
            return;
        }
        if id == 0 || (self.flt.len() == 1 && self.flt[0] == 0) {
            self.flt.clear();
        }
        self.flt.push(id);
    }

    /// Adds or replaces a field's block (`bcf_update_info` and
    /// `bcf_update_format`): a field already there keeps its place; a new
    /// one goes last, except a new GT, which goes first.
    fn put_block(&mut self, info: bool, key: i32, gt: bool, enc: impl FnOnce(&mut Vec<u8>)) {
        let s = self.arena.len();
        enc_int1(&mut self.arena, key);
        enc(&mut self.arena);
        let e = self.arena.len();
        let list = if info { &mut self.info } else { &mut self.fmt };
        if let Some(slot) = list.iter_mut().find(|x| x.key == key) {
            slot.at = Some((s, e));
        } else if gt {
            list.insert(0, Slot { key, at: Some((s, e)) });
        } else {
            list.push(Slot { key, at: Some((s, e)) });
        }
    }

    fn remove(&mut self, info: bool, key: i32) {
        let list = if info { &mut self.info } else { &mut self.fmt };
        if let Some(slot) = list.iter_mut().find(|x| x.key == key) {
            slot.at = None;
        }
    }

    /// htslib works rlen out again when END, SVLEN or FORMAT/LEN change.
    fn rlen_event(&mut self, hdr: &BcfHeader, key: i32, info: bool) {
        let name = hdr.tag_name(key as usize).unwrap_or_default();
        if (info && (name == b"END" || name == b"SVLEN")) || (!info && name == b"LEN") {
            self.rlen_pos = Some(self.pos);
            self.rlen_keep = None;
        }
    }

    /// Whether htslib refuses to set INFO `key` to `n` values of an
    /// integer type or not: END takes exactly one integer.
    fn end_refuses(hdr: &BcfHeader, key: i32, n: usize, int: bool) -> bool {
        n > 0 && hdr.tag_name(key as usize) == Some(b"END") && (n != 1 || !int)
    }

    /// `bcf_update_info_int32`; no values removes the field.
    pub fn update_info_ints(&mut self, hdr: &BcfHeader, key: i32, v: &[i32]) {
        if self.refused(true, key) {
            return;
        }
        if Self::end_refuses(hdr, key, v.len(), true) {
            return;
        }
        if v.is_empty() {
            self.remove(true, key);
        } else {
            self.put_block(true, key, false, |o| enc_vint(o, v, 0));
        }
        self.rlen_event(hdr, key, true);
    }

    /// `bcf_update_info_float` (bit patterns); no values removes the field.
    pub fn update_info_floats(&mut self, hdr: &BcfHeader, key: i32, v: &[u32]) {
        if self.refused(true, key) {
            return;
        }
        if Self::end_refuses(hdr, key, v.len(), false) {
            return;
        }
        if v.is_empty() {
            self.remove(true, key);
        } else {
            self.put_block(true, key, false, |o| {
                enc_size(o, v.len(), BT_FLOAT);
                for x in v {
                    o.extend_from_slice(&x.to_le_bytes());
                }
            });
        }
        self.rlen_event(hdr, key, true);
    }

    /// `bcf_update_info_string`: the string up to its first NUL; None
    /// removes the field.
    pub fn update_info_str(&mut self, hdr: &BcfHeader, key: i32, s: Option<&[u8]>) {
        if self.refused(true, key) {
            return;
        }
        if Self::end_refuses(hdr, key, s.map_or(0, |_| 1), false) {
            return;
        }
        match s {
            None => self.remove(true, key),
            Some(s) => {
                let s = match memchr::memchr(0, s) {
                    Some(i) => &s[..i],
                    None => s,
                };
                self.put_block(true, key, false, |o| enc_vchar(o, s));
            }
        }
        self.rlen_event(hdr, key, true);
    }

    /// `bcf_update_info_flag`: set or removed.
    pub fn update_info_flag(&mut self, hdr: &BcfHeader, key: i32, set: bool) {
        if self.refused(true, key) {
            return;
        }
        if Self::end_refuses(hdr, key, set as usize, false) {
            return;
        }
        if set {
            self.put_block(true, key, false, |o| enc_size(o, 0, BT_NULL));
        } else {
            self.remove(true, key);
        }
        self.rlen_event(hdr, key, true);
    }

    /// `bcf_update_format_int32` (`bcf_update_genotypes` for GT), `v`
    /// holding every sample's values; no values removes the field.
    pub fn update_fmt_ints(&mut self, hdr: &BcfHeader, key: i32, v: &[i32]) {
        if self.refused(false, key) {
            return;
        }
        if v.is_empty() || self.n_sample == 0 {
            self.remove(false, key);
        } else {
            let nps = v.len() / self.n_sample;
            let gt = hdr.tag_name(key as usize) == Some(b"GT");
            self.put_block(false, key, gt, |o| enc_vint(o, v, nps));
        }
        self.rlen_event(hdr, key, false);
    }

    /// `bcf_update_format_float` (bit patterns).
    pub fn update_fmt_floats(&mut self, hdr: &BcfHeader, key: i32, v: &[u32]) {
        if self.refused(false, key) {
            return;
        }
        if v.is_empty() || self.n_sample == 0 {
            self.remove(false, key);
        } else {
            let ns = self.n_sample;
            let nps = v.len() / ns;
            let gt = hdr.tag_name(key as usize) == Some(b"GT");
            self.put_block(false, key, gt, |o| {
                enc_size(o, nps, BT_FLOAT);
                for x in &v[..nps * ns] {
                    o.extend_from_slice(&x.to_le_bytes());
                }
            });
        }
        self.rlen_event(hdr, key, false);
    }

    /// `bcf_update_format_char`: `v` holds every sample's bytes.
    pub fn update_fmt_chars(&mut self, hdr: &BcfHeader, key: i32, v: &[u8]) {
        if self.refused(false, key) {
            return;
        }
        if v.is_empty() || self.n_sample == 0 {
            self.remove(false, key);
        } else {
            let ns = self.n_sample;
            let nps = v.len() / ns;
            let gt = hdr.tag_name(key as usize) == Some(b"GT");
            self.put_block(false, key, gt, |o| {
                enc_size(o, nps, BT_CHAR);
                o.extend_from_slice(&v[..nps * ns]);
            });
        }
        self.rlen_event(hdr, key, false);
    }

    /// Whether the record has an INFO field (`bcf_get_info` != NULL).
    pub fn has_info(&self, key: i32) -> bool {
        self.info.iter().any(|s| s.key == key && s.at.is_some())
    }

    /// A FORMAT field's block after its key: (values per sample, type, values).
    pub fn fmt_block(&self, key: i32) -> Option<(usize, u8, &[u8])> {
        let s = self.fmt.iter().find(|s| s.key == key)?;
        let (a, e) = s.at?;
        let b = &self.arena[a..e];
        let (_, q) = crate::bcf::dec_typed_int1(b, 0)?;
        let (n, t, q) = crate::bcf::dec_size(b, q)?;
        Some((n, t, &b[q..]))
    }

    /// `bcf_update_alleles` between saving and restoring `rlen`, as
    /// bcftools' `set_allele_case` changes the case of alleles.
    pub fn set_alleles_keep_rlen<'b>(&mut self, hdr: &BcfHeader, alleles: impl IntoIterator<Item = &'b [u8]>) {
        let r = self.rlen(hdr);
        self.update_alleles(alleles);
        self.rlen_keep = Some(r);
    }

    fn sections(&mut self) -> (usize, usize) {
        self.shared.clear();
        if self.id.is_empty() || self.id == b"." {
            enc_size(&mut self.shared, 0, BT_CHAR);
        } else {
            enc_vchar(&mut self.shared, &self.id);
        }
        for i in 0..self.n_allele() {
            let s = if i == 0 { 0 } else { self.allele_ends[i - 1] };
            enc_vchar(&mut self.shared, &self.alleles[s..self.allele_ends[i]]);
        }
        enc_vint(&mut self.shared, &self.flt, 0);
        let mut n_info = 0;
        for s in &self.info {
            if let Some((a, e)) = s.at {
                self.shared.extend_from_slice(&self.arena[a..e]);
                n_info += 1;
            }
        }
        self.indiv.clear();
        let mut n_fmt = 0;
        if self.n_sample > 0 {
            for s in &self.fmt {
                if let Some((a, e)) = s.at {
                    self.indiv.extend_from_slice(&self.arena[a..e]);
                    n_fmt += 1;
                }
            }
        }
        (n_info, n_fmt)
    }

    /// The record's length on the reference, as htslib last worked it out.
    pub fn rlen(&mut self, hdr: &BcfHeader) -> i64 {
        if let Some(r) = self.rlen_keep {
            return r;
        }
        let (n_info, n_fmt) = self.sections();
        self.rlen_of(hdr, n_info, n_fmt)
    }

    fn rlen_of(&self, hdr: &BcfHeader, n_info: usize, n_fmt: usize) -> i64 {
        if let Some(r) = self.rlen_keep {
            return r;
        }
        let mut r = match self.rlen_pos {
            Some(pos) => get_rlen(hdr, pos, self.n_allele(), n_info, self.n_sample, n_fmt, &self.shared, &self.indiv),
            None => 0,
        };
        // bcf1_sync: a record of length 0 takes REF's
        if r == 0 && self.n_allele() > 0 {
            r = self.allele(0).len() as i64;
        }
        r
    }

    /// Appends the record to `out` as `bcf_write` writes it (`bcf1_sync`
    /// on a record made through the API).
    pub fn encode(&mut self, hdr: &BcfHeader, out: &mut Vec<u8>) {
        let (n_info, n_fmt) = self.sections();
        let rlen = self.rlen_of(hdr, n_info, n_fmt);
        let n_fmt = if self.n_sample == 0 { 0 } else { n_fmt };
        put_fixed(
            out,
            &self.shared,
            &self.indiv,
            self.rid,
            self.pos,
            rlen,
            self.qual,
            n_info,
            self.n_allele(),
            self.n_sample,
            n_fmt,
        );
        out.extend_from_slice(&self.shared);
        out.extend_from_slice(&self.indiv);
    }
}
