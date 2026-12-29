//! A VCF record, filled field by field and written as htslib writes it, so
//! `bcftools view` gives back the same bytes.
//!
//! Values are formatted as they are set (numbers through [`crate::num`]),
//! and fields are named by the keys a [`Header`] hands out, so filling a
//! record looks nothing up and allocates nothing once its buffers have
//! grown. A [`Record`] is meant to be reused: [`Record::clear`], fill,
//! [`Writer::write`](crate::Writer::write), repeat.

use crate::header::{FilterKey, FormatKey, Header, InfoKey, Number, Type};
use crate::num::{put_float, put_int};
use anyhow::{Result, bail};

/// One VCF record. See the [module docs](self).
///
/// ```
/// use mmvt::{Header, Record};
/// let mut h = Header::new();
/// let chr1 = h.contig("chr1", Some(1000))?;
/// let dp = h.std_info("DP")?;
/// let gt = h.std_format("GT")?;
/// h.sample("s")?;
///
/// let mut r = Record::new();
/// r.set_pos(chr1, 10);
/// r.set_alleles(b"A", &[b"G"])?;
/// r.set_qual(Some(30.0));
/// r.pass();
/// r.info_int(dp, 12);
/// r.set_format(&[gt]);
/// r.gt(&[Some(0), Some(1)], true);
/// let mut line = Vec::new();
/// r.write_line(&h, &mut line)?;
/// assert_eq!(line, b"chr1\t10\t.\tA\tG\t30\tPASS\tDP=12\tGT\t0|1");
/// # Ok::<(), anyhow::Error>(())
/// ```
#[derive(Clone, Debug, Default)]
pub struct Record {
    tid: u32,
    pos: u64,
    id: Vec<u8>,
    /// REF, a tab, then the ALT column (`.` when there are none)
    alleles: Vec<u8>,
    has_alleles: bool,
    qual: Option<f32>,
    filters: Vec<u32>,
    /// the INFO values, formatted; `info_fields` says whose they are
    info: Vec<u8>,
    info_fields: Vec<Field>,
    format: Vec<FormatKey>,
    /// the sample columns, each starting with a tab, values joined by `:`
    samples: Vec<u8>,
    /// the kind of each sample value, checked against FORMAT when written
    sample_kinds: Vec<Kind>,
}

#[derive(Clone, Copy, Debug)]
struct Field {
    key: u32,
    kind: Kind,
    start: u32,
    end: u32,
}

/// What a value was set as; `Missing` (`.`) fits any type.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Kind {
    Int,
    Float,
    Flag,
    Char,
    Str,
    Missing,
    /// an INFO key without `=` and a value (htslib keeps these, any type)
    NoValue,
    /// text given as it is, for any type (copied from a record read)
    Raw,
}

impl Kind {
    fn fits(self, t: Type) -> bool {
        matches!(
            (self, t),
            (Kind::Missing | Kind::NoValue | Kind::Raw, _)
                | (Kind::Int, Type::Integer)
                | (Kind::Float, Type::Float)
                | (Kind::Flag, Type::Flag)
                | (Kind::Char | Kind::Str, Type::Character)
                | (Kind::Str, Type::String)
        )
    }
}

impl Record {
    /// An empty record.
    pub fn new() -> Record {
        Record::default()
    }

    /// Empties the record, keeping its buffers.
    pub fn clear(&mut self) {
        self.tid = 0;
        self.pos = 0;
        self.id.clear();
        self.alleles.clear();
        self.has_alleles = false;
        self.qual = None;
        self.filters.clear();
        self.info.clear();
        self.info_fields.clear();
        self.format.clear();
        self.samples.clear();
        self.sample_kinds.clear();
    }

    /// The contig (its id from [`Header::contig`]) and the 1-based POS.
    pub fn set_pos(&mut self, contig: u32, pos: u64) {
        self.tid = contig;
        self.pos = pos;
    }

    /// The contig id.
    pub fn contig(&self) -> u32 {
        self.tid
    }

    /// The 1-based POS.
    pub fn pos(&self) -> u64 {
        self.pos
    }

    /// Adds an ID (several are joined with `;`).
    pub fn add_id(&mut self, id: &[u8]) -> Result<()> {
        if id.is_empty() || id == b"." || id.iter().any(|&c| c == b';' || c.is_ascii_whitespace()) {
            bail!("'{}' is not a valid ID", String::from_utf8_lossy(id));
        }
        if !self.id.is_empty() {
            self.id.push(b';');
        }
        self.id.extend_from_slice(id);
        Ok(())
    }

    /// REF and the ALT alleles (none for a REF-only record). Bases, `*`,
    /// symbolic alleles (`<DEL>`) and breakends are taken as given.
    pub fn set_alleles(&mut self, reference: &[u8], alts: &[&[u8]]) -> Result<()> {
        let bad = |a: &[u8]| a.is_empty() || a.iter().any(|&c| c == b',' || c == b'\t' || c == b'\n' || c == b'\r' || c == b' ');
        if bad(reference) || reference == b"." {
            bail!("'{}' is not a valid REF", String::from_utf8_lossy(reference));
        }
        self.alleles.clear();
        self.alleles.extend_from_slice(reference);
        self.alleles.push(b'\t');
        if alts.is_empty() {
            self.alleles.push(b'.');
        }
        for (i, a) in alts.iter().enumerate() {
            if bad(a) || *a == b"." {
                bail!("'{}' is not a valid ALT allele", String::from_utf8_lossy(a));
            }
            if i > 0 {
                self.alleles.push(b',');
            }
            self.alleles.extend_from_slice(a);
        }
        self.has_alleles = true;
        Ok(())
    }

    /// QUAL (`None` writes `.`).
    pub fn set_qual(&mut self, q: Option<f32>) {
        self.qual = q;
    }

    /// FILTER is PASS.
    pub fn pass(&mut self) {
        self.filters.clear();
        self.filters.push(FilterKey::PASS.0);
    }

    /// Adds a FILTER (none written as `.`).
    pub fn add_filter(&mut self, f: FilterKey) {
        self.filters.push(f.0);
    }

    fn info_field(&mut self, key: InfoKey, kind: Kind, start: usize) {
        self.info_fields.push(Field { key: key.0, kind, start: start as u32, end: self.info.len() as u32 });
    }

    /// An INFO flag.
    pub fn info_flag(&mut self, key: InfoKey) {
        let s = self.info.len();
        self.info_field(key, Kind::Flag, s);
    }

    /// An INFO integer.
    pub fn info_int(&mut self, key: InfoKey, v: i32) {
        let s = self.info.len();
        put_int(&mut self.info, v);
        self.info_field(key, Kind::Int, s);
    }

    /// INFO integers.
    pub fn info_ints(&mut self, key: InfoKey, v: &[i32]) {
        let s = self.info.len();
        for (i, x) in v.iter().enumerate() {
            if i > 0 {
                self.info.push(b',');
            }
            put_int(&mut self.info, *x);
        }
        self.info_field(key, if v.is_empty() { Kind::Missing } else { Kind::Int }, s);
        if v.is_empty() {
            self.info.push(b'.');
            self.info_fields.last_mut().expect("just pushed").end += 1;
        }
    }

    /// An INFO float (written as htslib writes floats).
    pub fn info_float(&mut self, key: InfoKey, v: f32) {
        let s = self.info.len();
        put_float(&mut self.info, v);
        self.info_field(key, Kind::Float, s);
    }

    /// INFO floats.
    pub fn info_floats(&mut self, key: InfoKey, v: &[f32]) {
        let s = self.info.len();
        for (i, x) in v.iter().enumerate() {
            if i > 0 {
                self.info.push(b',');
            }
            put_float(&mut self.info, *x);
        }
        if v.is_empty() {
            self.info.push(b'.');
        }
        self.info_field(key, if v.is_empty() { Kind::Missing } else { Kind::Float }, s);
    }

    /// An INFO string: no tabs, line ends, `;` or `=`.
    pub fn info_str(&mut self, key: InfoKey, v: &[u8]) -> Result<()> {
        if v.is_empty() || v.iter().any(|&c| matches!(c, b'\t' | b'\n' | b'\r' | b';' | b'=')) {
            bail!("'{}' cannot be an INFO value", String::from_utf8_lossy(v));
        }
        let s = self.info.len();
        self.info.extend_from_slice(v);
        self.info_field(key, Kind::Str, s);
        Ok(())
    }

    /// An INFO character.
    pub fn info_char(&mut self, key: InfoKey, c: u8) -> Result<()> {
        if !c.is_ascii_graphic() || matches!(c, b';' | b'=' | b',') {
            bail!("'{}' cannot be an INFO character", c as char);
        }
        let s = self.info.len();
        self.info.push(c);
        self.info_field(key, Kind::Char, s);
        Ok(())
    }

    /// An INFO field whose value is missing (`KEY=.`).
    pub fn info_missing(&mut self, key: InfoKey) {
        let s = self.info.len();
        self.info.push(b'.');
        self.info_field(key, Kind::Missing, s);
    }

    /// The FORMAT keys, in order; then each sample's values in that order.
    pub fn set_format(&mut self, keys: &[FormatKey]) {
        self.format.clear();
        self.format.extend_from_slice(keys);
        self.samples.clear();
        self.sample_kinds.clear();
    }

    fn sample_sep(&mut self, kind: Kind) {
        let n = self.format.len().max(1);
        self.samples.push(if self.sample_kinds.len().is_multiple_of(n) { b'\t' } else { b':' });
        self.sample_kinds.push(kind);
    }

    /// A genotype (`None` is a missing allele): `0|1` when phased, else
    /// `0/1`; one allele for haploid calls.
    pub fn gt(&mut self, alleles: &[Option<u32>], phased: bool) {
        self.sample_sep(Kind::Str);
        if alleles.is_empty() {
            self.samples.push(b'.');
        }
        for (i, a) in alleles.iter().enumerate() {
            if i > 0 {
                self.samples.push(if phased { b'|' } else { b'/' });
            }
            match a {
                Some(a) => put_int(&mut self.samples, *a),
                None => self.samples.push(b'.'),
            }
        }
    }

    /// A sample's integer value.
    pub fn fmt_int(&mut self, v: i32) {
        self.sample_sep(Kind::Int);
        put_int(&mut self.samples, v);
    }

    /// A sample's integers.
    pub fn fmt_ints(&mut self, v: &[i32]) {
        self.sample_sep(if v.is_empty() { Kind::Missing } else { Kind::Int });
        if v.is_empty() {
            self.samples.push(b'.');
        }
        for (i, x) in v.iter().enumerate() {
            if i > 0 {
                self.samples.push(b',');
            }
            put_int(&mut self.samples, *x);
        }
    }

    /// A sample's float.
    pub fn fmt_float(&mut self, v: f32) {
        self.sample_sep(Kind::Float);
        put_float(&mut self.samples, v);
    }

    /// A sample's string: no tabs, line ends or `:`.
    pub fn fmt_str(&mut self, v: &[u8]) -> Result<()> {
        if v.is_empty() || v.iter().any(|&c| matches!(c, b'\t' | b'\n' | b'\r' | b':')) {
            bail!("'{}' cannot be a FORMAT value", String::from_utf8_lossy(v));
        }
        self.sample_sep(Kind::Str);
        self.samples.extend_from_slice(v);
        Ok(())
    }

    /// A sample's missing value (`.`).
    pub fn fmt_missing(&mut self) {
        self.sample_sep(Kind::Missing);
        self.samples.push(b'.');
    }

    /// INFO integers, any of them missing (`None` is `.`): `1,.,3`.
    pub fn info_ints_opt(&mut self, key: InfoKey, v: &[Option<i32>]) {
        let s = self.info.len();
        put_list(&mut self.info, v, put_int);
        self.info_field(key, if v.iter().any(Option::is_some) { Kind::Int } else { Kind::Missing }, s);
    }

    /// INFO floats, any of them missing (`None` is `.`).
    pub fn info_floats_opt(&mut self, key: InfoKey, v: &[Option<f32>]) {
        let s = self.info.len();
        put_list(&mut self.info, v, put_float);
        self.info_field(key, if v.iter().any(Option::is_some) { Kind::Float } else { Kind::Missing }, s);
    }

    /// An INFO key with no value (`DP` rather than `DP=5`), whatever its
    /// type, as htslib keeps such keys.
    pub fn info_key_only(&mut self, key: InfoKey) {
        let s = self.info.len();
        self.info_field(key, Kind::NoValue, s);
    }

    /// An INFO value as text, written as it is after `KEY=` whatever the
    /// key's type: for copying values from a record read. No tabs, line
    /// ends or `;`.
    pub fn info_raw(&mut self, key: InfoKey, v: &[u8]) -> Result<()> {
        if v.iter().any(|&c| matches!(c, b'\t' | b'\n' | b'\r' | b';')) {
            bail!("'{}' cannot be an INFO value", String::from_utf8_lossy(v));
        }
        let s = self.info.len();
        self.info.extend_from_slice(v);
        self.info_field(key, Kind::Raw, s);
        Ok(())
    }

    /// A sample's floats.
    pub fn fmt_floats(&mut self, v: &[f32]) {
        self.sample_sep(if v.is_empty() { Kind::Missing } else { Kind::Float });
        if v.is_empty() {
            self.samples.push(b'.');
        }
        for (i, x) in v.iter().enumerate() {
            if i > 0 {
                self.samples.push(b',');
            }
            put_float(&mut self.samples, *x);
        }
    }

    /// A sample's integers, any of them missing (`None` is `.`).
    pub fn fmt_ints_opt(&mut self, v: &[Option<i32>]) {
        self.sample_sep(if v.iter().any(Option::is_some) { Kind::Int } else { Kind::Missing });
        put_list(&mut self.samples, v, put_int);
    }

    /// A sample's floats, any of them missing (`None` is `.`).
    pub fn fmt_floats_opt(&mut self, v: &[Option<f32>]) {
        self.sample_sep(if v.iter().any(Option::is_some) { Kind::Float } else { Kind::Missing });
        put_list(&mut self.samples, v, put_float);
    }

    /// A sample's value as text, written as it is whatever the key's type:
    /// for copying values from a record read. No tabs, line ends or `:`;
    /// empty writes nothing (as htslib writes an empty String).
    pub fn fmt_raw(&mut self, v: &[u8]) -> Result<()> {
        if v.iter().any(|&c| matches!(c, b'\t' | b'\n' | b'\r' | b':')) {
            bail!("'{}' cannot be a FORMAT value", String::from_utf8_lossy(v));
        }
        self.sample_sep(Kind::Raw);
        self.samples.extend_from_slice(v);
        Ok(())
    }

    /// Appends the record as one VCF line (no newline) to `out`, checking
    /// it against `h`: the contig, INFO and FORMAT keys and their types, and
    /// one value per FORMAT key for every sample.
    pub fn write_line(&self, h: &Header, out: &mut Vec<u8>) -> Result<()> {
        let Some(chrom) = h.contig_name(self.tid) else {
            bail!("contig id {} is not in the header", self.tid);
        };
        if !self.has_alleles {
            bail!("a record needs REF (Record::set_alleles)");
        }
        if self.pos == 0 {
            bail!("{chrom}: POS is 1-based, and 0 is not a position");
        }
        out.extend_from_slice(chrom.as_bytes());
        out.push(b'\t');
        put_int(out, self.pos);
        out.push(b'\t');
        if self.id.is_empty() {
            out.push(b'.');
        } else {
            out.extend_from_slice(&self.id);
        }
        out.push(b'\t');
        out.extend_from_slice(&self.alleles);
        out.push(b'\t');
        match self.qual {
            Some(q) => put_float(out, q),
            None => out.push(b'.'),
        }
        out.push(b'\t');
        if self.filters.is_empty() {
            out.push(b'.');
        }
        for (i, f) in self.filters.iter().enumerate() {
            let Some((name, _)) = h.filters.get(*f as usize) else {
                bail!("FILTER key {f} is not in the header");
            };
            if i > 0 {
                out.push(b';');
            }
            out.extend_from_slice(name.as_bytes());
        }
        out.push(b'\t');
        if self.info_fields.is_empty() {
            out.push(b'.');
        }
        for (i, f) in self.info_fields.iter().enumerate() {
            let Some(d) = h.infos.get(f.key as usize) else {
                bail!("INFO key {} is not in the header", f.key);
            };
            if !f.kind.fits(d.ty) {
                bail!("INFO/{} is Type={:?} in the header, but was given a {:?} value", d.id, d.ty, f.kind);
            }
            if i > 0 {
                out.push(b';');
            }
            out.extend_from_slice(d.id.as_bytes());
            if f.kind == Kind::Raw || (d.ty != Type::Flag && f.kind != Kind::NoValue) {
                out.push(b'=');
                out.extend_from_slice(&self.info[f.start as usize..f.end as usize]);
            }
        }
        let ns = h.n_samples();
        if ns > 0 || !self.format.is_empty() {
            if self.format.is_empty() {
                bail!("the header has samples, so a record needs FORMAT values (Record::set_format)");
            }
            if ns == 0 {
                bail!("the record has FORMAT values but the header has no samples");
            }
            if self.sample_kinds.len() != ns * self.format.len() {
                bail!(
                    "{} FORMAT keys for {ns} samples make {} values, but {} were given",
                    self.format.len(),
                    ns * self.format.len(),
                    self.sample_kinds.len()
                );
            }
            out.push(b'\t');
            for (i, k) in self.format.iter().enumerate() {
                let Some(d) = h.formats.get(k.0 as usize) else {
                    bail!("FORMAT key {} is not in the header", k.0);
                };
                if i > 0 {
                    out.push(b':');
                }
                out.extend_from_slice(d.id.as_bytes());
                if d.number == Number::Count(0) {
                    bail!("FORMAT/{} has Number=0", d.id);
                }
            }
            for (j, kind) in self.sample_kinds.iter().enumerate() {
                let d = &h.formats[self.format[j % self.format.len()].0 as usize];
                if !kind.fits(d.ty) {
                    bail!("FORMAT/{} is Type={:?} in the header, but was given a {:?} value", d.id, d.ty, kind);
                }
            }
            out.extend_from_slice(&self.samples);
        }
        Ok(())
    }
}

/// `a,b,.` (`None` as `.`), or `.` for none.
fn put_list<T: Copy>(out: &mut Vec<u8>, v: &[Option<T>], put: impl Fn(&mut Vec<u8>, T)) {
    if v.is_empty() {
        out.push(b'.');
    }
    for (i, x) in v.iter().enumerate() {
        if i > 0 {
            out.push(b',');
        }
        match x {
            Some(x) => put(out, *x),
            None => out.push(b'.'),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn header() -> (Header, u32) {
        let mut h = Header::new();
        let c = h.contig("chr1", Some(100)).unwrap();
        (h, c)
    }

    #[test]
    fn a_bare_record() {
        let (h, c) = header();
        let mut r = Record::new();
        r.set_pos(c, 5);
        r.set_alleles(b"ACG", &[]).unwrap();
        let mut l = Vec::new();
        r.write_line(&h, &mut l).unwrap();
        assert_eq!(l, b"chr1\t5\t.\tACG\t.\t.\t.\t.");
    }

    #[test]
    fn info_and_samples() {
        let (mut h, c) = header();
        let end = h.std_info("END").unwrap();
        let af = h.std_info("AF").unwrap();
        let imp = h.std_info("IMPRECISE").unwrap();
        let svt = h.std_info("SVTYPE").unwrap();
        let gt = h.std_format("GT").unwrap();
        let dp = h.std_format("DP").unwrap();
        h.std_alt("DEL").unwrap();
        h.sample("a").unwrap();
        h.sample("b").unwrap();
        let mut r = Record::new();
        r.set_pos(c, 10);
        r.add_id(b"sv1").unwrap();
        r.set_alleles(b"A", &[b"<DEL>"]).unwrap();
        r.set_qual(Some(12.5));
        r.pass();
        r.info_int(end, 50);
        r.info_str(svt, b"DEL").unwrap();
        r.info_flag(imp);
        r.info_floats(af, &[0.5]);
        r.set_format(&[gt, dp]);
        r.gt(&[Some(0), Some(1)], true);
        r.fmt_int(7);
        r.gt(&[None, None], false);
        r.fmt_missing();
        let mut l = Vec::new();
        r.write_line(&h, &mut l).unwrap();
        assert_eq!(
            std::str::from_utf8(&l).unwrap(),
            "chr1\t10\tsv1\tA\t<DEL>\t12.5\tPASS\tEND=50;SVTYPE=DEL;IMPRECISE;AF=0.5\tGT:DP\t0|1:7\t./.:."
        );
    }

    #[test]
    fn mistakes_are_caught_when_written() {
        let (mut h, c) = header();
        let end = h.std_info("END").unwrap();
        let gt = h.std_format("GT").unwrap();
        h.sample("a").unwrap();
        let mut r = Record::new();
        r.set_pos(c, 1);
        r.set_alleles(b"A", &[b"C"]).unwrap();
        let mut l = Vec::new();
        // no FORMAT although the header has a sample
        assert!(r.write_line(&h, &mut l).is_err());
        r.set_format(&[gt]);
        r.gt(&[Some(0)], false);
        r.info_float(end, 1.0);
        l.clear();
        // END is an Integer
        assert!(r.write_line(&h, &mut l).is_err());
        assert!(r.set_alleles(b"A", &[b"C,G"]).is_err());
        assert!(r.info_str(end, b"a;b").is_err());
        r.set_pos(7, 1);
        assert!(r.write_line(&h, &mut l).is_err());
    }
}
