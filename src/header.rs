//! The VCF header, built in the form `bcftools view` writes back unchanged:
//! `##fileformat` first, then `##FILTER=<ID=PASS,...>` (htslib always puts
//! PASS there), then the other meta lines in the order they were added, the
//! provenance record (`##mm={json}`) last, then the `#CHROM` line.
//!
//! INFO, FORMAT and FILTER definitions hand back keys ([`InfoKey`],
//! [`FormatKey`], [`FilterKey`]) that records use instead of names, so a
//! record is filled without looking strings up, and a value of the wrong
//! type is caught when the record is written.

use anyhow::{Result, bail};
use std::collections::HashMap;

/// How many values a field has (`Number=`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Number {
    /// a fixed count (`Number=1`; 0 for flags)
    Count(u32),
    /// one per ALT allele
    A,
    /// one per allele, REF included
    R,
    /// one per genotype
    G,
    /// any number (`Number=.`)
    Any,
}

/// A field's type (`Type=`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Type {
    Integer,
    Float,
    Flag,
    Character,
    String,
}

impl Type {
    fn name(self) -> &'static str {
        match self {
            Type::Integer => "Integer",
            Type::Float => "Float",
            Type::Flag => "Flag",
            Type::Character => "Character",
            Type::String => "String",
        }
    }
}

/// An INFO field defined in a [`Header`].
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct InfoKey(pub(crate) u32);
/// A FORMAT field defined in a [`Header`].
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct FormatKey(pub(crate) u32);
/// A FILTER defined in a [`Header`]; [`FilterKey::PASS`] is always there.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct FilterKey(pub(crate) u32);

impl FilterKey {
    /// `PASS`, which every header defines.
    pub const PASS: FilterKey = FilterKey(0);
}

/// An INFO or FORMAT definition.
#[derive(Clone, Debug)]
pub struct Def {
    pub id: String,
    pub number: Number,
    pub ty: Type,
    pub description: String,
}

#[derive(Clone, Debug)]
pub(crate) enum Meta {
    Contig(u32),
    Info(u32),
    Format(u32),
    Filter(u32),
    /// a whole line without its `##` and newline
    Line(String),
}

/// A VCF header. See the [module docs](self).
///
/// ```
/// use mmvt::{Header, Number, Type};
/// let mut h = Header::new();
/// h.contig("chr1", Some(248_956_422))?;
/// let end = h.std_info("END")?;
/// let dp = h.info("DP", Number::Count(1), Type::Integer, "Read depth")?;
/// let gt = h.std_format("GT")?;
/// h.sample("hap2")?;
/// assert!(h.to_bytes().starts_with(b"##fileformat=VCFv4.3\n##FILTER=<ID=PASS,"));
/// # let _ = (end, dp, gt);
/// # Ok::<(), anyhow::Error>(())
/// ```
#[derive(Clone, Debug)]
pub struct Header {
    pub(crate) fileformat: String,
    pub(crate) metas: Vec<Meta>,
    pub(crate) contigs: Vec<(String, Option<u64>)>,
    pub(crate) contig_ids: HashMap<String, u32>,
    pub(crate) infos: Vec<Def>,
    pub(crate) formats: Vec<Def>,
    pub(crate) filters: Vec<(String, String)>,
    pub(crate) samples: Vec<String>,
    provenance: Option<String>,
    /// a header read from a file keeps the file's own PASS line (htslib
    /// moves it to the second line), without its `##` and newline
    pub(crate) pass_line: Option<String>,
}

impl Default for Header {
    fn default() -> Self {
        Header::new()
    }
}

impl Header {
    /// An empty VCF 4.3 header: `##fileformat` and the PASS filter.
    pub fn new() -> Header {
        Header {
            fileformat: "VCFv4.3".to_string(),
            metas: Vec::new(),
            contigs: Vec::new(),
            contig_ids: HashMap::new(),
            infos: Vec::new(),
            formats: Vec::new(),
            filters: vec![("PASS".to_string(), "All filters passed".to_string())],
            samples: Vec::new(),
            provenance: None,
            pass_line: None,
        }
    }

    /// A sequence (`##contig=<ID=NAME,length=LEN>`); its id is what
    /// [`Record::set_pos`](crate::Record::set_pos) takes.
    pub fn contig(&mut self, name: &str, len: Option<u64>) -> Result<u32> {
        if !valid_contig(name) {
            bail!("'{name}' is not a valid VCF contig name (VCF 4.3, section 1.4.7)");
        }
        if self.contig_ids.contains_key(name) {
            bail!("contig '{name}' is defined twice");
        }
        let id = self.contigs.len() as u32;
        self.contigs.push((name.to_string(), len));
        self.contig_ids.insert(name.to_string(), id);
        self.metas.push(Meta::Contig(id));
        Ok(id)
    }

    /// Every sequence of a reference, in its `.fai` order, with lengths.
    pub fn contigs_from(&mut self, reference: &mmft::Indexed) -> Result<()> {
        for e in &reference.fai.entries {
            let name = std::str::from_utf8(&e.name)
                .map_err(|_| anyhow::anyhow!("a sequence name in the reference is not UTF-8"))?;
            self.contig(name, Some(e.len))?;
        }
        Ok(())
    }

    /// The id of contig `name`.
    pub fn contig_id(&self, name: &str) -> Option<u32> {
        self.contig_ids.get(name).copied()
    }

    /// The name of contig `id`.
    pub fn contig_name(&self, id: u32) -> Option<&str> {
        self.contigs.get(id as usize).map(|c| c.0.as_str())
    }

    /// An INFO field.
    pub fn info(&mut self, id: &str, number: Number, ty: Type, description: &str) -> Result<InfoKey> {
        check_def(id, number, ty, description, "INFO")?;
        if self.infos.iter().any(|d| d.id == id) {
            bail!("INFO/{id} is defined twice");
        }
        let k = self.infos.len() as u32;
        self.infos.push(Def { id: id.to_string(), number, ty, description: description.to_string() });
        self.metas.push(Meta::Info(k));
        Ok(InfoKey(k))
    }

    /// A FORMAT field.
    pub fn format(&mut self, id: &str, number: Number, ty: Type, description: &str) -> Result<FormatKey> {
        check_def(id, number, ty, description, "FORMAT")?;
        if ty == Type::Flag {
            bail!("FORMAT/{id}: FORMAT fields cannot be flags");
        }
        if id == "GT" && (number != Number::Count(1) || ty != Type::String) {
            bail!("FORMAT/GT must be Number=1,Type=String");
        }
        if self.formats.iter().any(|d| d.id == id) {
            bail!("FORMAT/{id} is defined twice");
        }
        let k = self.formats.len() as u32;
        self.formats.push(Def { id: id.to_string(), number, ty, description: description.to_string() });
        self.metas.push(Meta::Format(k));
        Ok(FormatKey(k))
    }

    /// A FILTER.
    pub fn filter(&mut self, id: &str, description: &str) -> Result<FilterKey> {
        if !valid_key(id) || id == "0" {
            bail!("'{id}' is not a valid FILTER name");
        }
        check_text(description)?;
        if self.filters.iter().any(|f| f.0 == id) {
            bail!("FILTER/{id} is defined twice");
        }
        let k = self.filters.len() as u32;
        self.filters.push((id.to_string(), description.to_string()));
        self.metas.push(Meta::Filter(k));
        Ok(FilterKey(k))
    }

    /// A symbolic allele (`##ALT=<ID=DEL,Description="...">`).
    pub fn alt(&mut self, id: &str, description: &str) -> Result<()> {
        if id.is_empty() || id.bytes().any(|c| matches!(c, b'<' | b'>' | b',' | b' ' | b'\t' | b'\n')) {
            bail!("'{id}' is not a valid symbolic allele id");
        }
        check_text(description)?;
        self.metas.push(Meta::Line(format!("ALT=<ID={id},Description=\"{}\">", escape(description))));
        Ok(())
    }

    /// Any other meta line, `##key=value` (`source`, `reference`, ...).
    pub fn meta(&mut self, key: &str, value: &str) -> Result<()> {
        if !valid_key(key) || matches!(key, "fileformat" | "INFO" | "FORMAT" | "FILTER" | "contig" | "ALT") {
            bail!("'{key}' cannot be added with Header::meta");
        }
        if value.is_empty() || value.bytes().any(|c| c == b'\n' || c == b'\r') {
            bail!("##{key}: the value must be one line, and not empty");
        }
        self.metas.push(Meta::Line(format!("{key}={value}")));
        Ok(())
    }

    /// The provenance record, as mm-io makes it (`prov.vcf_line()`,
    /// `##mm={json}`), written as the last meta line.
    pub fn provenance(&mut self, line: &str) -> Result<()> {
        let l = line.trim_end_matches('\n');
        if !l.starts_with("##mm=") || l.contains('\n') {
            bail!("a provenance record is one line starting ##mm=");
        }
        self.provenance = Some(l.to_string());
        Ok(())
    }

    /// A sample column; its index is the order samples are written in.
    pub fn sample(&mut self, name: &str) -> Result<usize> {
        if name.is_empty() || name.bytes().any(|c| c == b'\t' || c == b'\n' || c == b'\r') {
            bail!("'{name}' is not a valid sample name");
        }
        if self.samples.iter().any(|s| s == name) {
            bail!("sample '{name}' is named twice");
        }
        self.samples.push(name.to_string());
        Ok(self.samples.len() - 1)
    }

    /// The number of samples.
    pub fn n_samples(&self) -> usize {
        self.samples.len()
    }

    /// The key of INFO field `id`, if defined.
    pub fn info_key(&self, id: &str) -> Option<InfoKey> {
        self.infos.iter().position(|d| d.id == id).map(|i| InfoKey(i as u32))
    }

    /// The key of FORMAT field `id`, if defined.
    pub fn format_key(&self, id: &str) -> Option<FormatKey> {
        self.formats.iter().position(|d| d.id == id).map(|i| FormatKey(i as u32))
    }

    /// The definition behind an INFO key.
    pub fn info_def(&self, k: InfoKey) -> &Def {
        &self.infos[k.0 as usize]
    }

    /// The definition behind a FORMAT key.
    pub fn format_def(&self, k: FormatKey) -> &Def {
        &self.formats[k.0 as usize]
    }

    /// A field the VCF 4.3 specification reserves (section 1.6.1), with its
    /// definition from there: END, SVLEN, SVTYPE, IMPRECISE, CIPOS, CIEND,
    /// MATEID, EVENT, HOMLEN, HOMSEQ, DP, AF, AC, AN, NS. Defined once;
    /// asking again returns the same key.
    pub fn std_info(&mut self, id: &str) -> Result<InfoKey> {
        if let Some(k) = self.info_key(id) {
            return Ok(k);
        }
        use Number::*;
        let (n, t, d) = match id {
            "END" => (Count(1), Type::Integer, "End position of the variant described in this record"),
            "SVLEN" => (Any, Type::Integer, "Difference in length between REF and ALT alleles"),
            "SVTYPE" => (Count(1), Type::String, "Type of structural variant"),
            "IMPRECISE" => (Count(0), Type::Flag, "Imprecise structural variation"),
            "CIPOS" => (Count(2), Type::Integer, "Confidence interval around POS for imprecise variants"),
            "CIEND" => (Count(2), Type::Integer, "Confidence interval around END for imprecise variants"),
            "MATEID" => (Any, Type::String, "ID of mate breakends"),
            "EVENT" => (Count(1), Type::String, "ID of event associated to breakend"),
            "HOMLEN" => (Any, Type::Integer, "Length of base pair identical micro-homology at event breakpoints"),
            "HOMSEQ" => (Any, Type::String, "Sequence of base pair identical micro-homology at event breakpoints"),
            "DP" => (Count(1), Type::Integer, "Combined depth across samples"),
            "AF" => (A, Type::Float, "Allele frequency for each ALT allele"),
            "AC" => (A, Type::Integer, "Allele count in genotypes, for each ALT allele"),
            "AN" => (Count(1), Type::Integer, "Total number of alleles in called genotypes"),
            "NS" => (Count(1), Type::Integer, "Number of samples with data"),
            _ => bail!("INFO/{id} is not one mmvt knows a standard definition for: use Header::info"),
        };
        self.info(id, n, t, d)
    }

    /// A FORMAT field the VCF 4.3 specification reserves (section 1.6.2):
    /// GT, DP, GQ, PS, AD, FT.
    pub fn std_format(&mut self, id: &str) -> Result<FormatKey> {
        if let Some(k) = self.format_key(id) {
            return Ok(k);
        }
        use Number::*;
        let (n, t, d) = match id {
            "GT" => (Count(1), Type::String, "Genotype"),
            "DP" => (Count(1), Type::Integer, "Read depth"),
            "GQ" => (Count(1), Type::Integer, "Conditional genotype quality"),
            "PS" => (Count(1), Type::Integer, "Phase set"),
            "AD" => (R, Type::Integer, "Read depth for each allele"),
            "FT" => (Count(1), Type::String, "Filter indicating if this genotype was called"),
            _ => bail!("FORMAT/{id} is not one mmvt knows a standard definition for: use Header::format"),
        };
        self.format(id, n, t, d)
    }

    /// A symbolic allele the VCF 4.3 specification reserves (section
    /// 1.4.5): DEL, INS, DUP, INV, CNV.
    pub fn std_alt(&mut self, id: &str) -> Result<()> {
        let d = match id {
            "DEL" => "Deletion relative to the reference",
            "INS" => "Insertion of novel sequence relative to the reference",
            "DUP" => "Region of elevated copy number relative to the reference",
            "INV" => "Inversion of reference sequence",
            "CNV" => "Copy number variable region",
            _ => bail!("ALT <{id}> is not one mmvt knows a standard definition for: use Header::alt"),
        };
        self.alt(id, d)
    }

    /// What the normaliser needs to know about this header.
    pub(crate) fn facts(&self) -> crate::norm::Facts {
        let int = |defs: &[Def], id: &str| defs.iter().any(|d| d.id == id && d.ty == Type::Integer);
        crate::norm::Facts {
            end_int: int(&self.infos, "END"),
            svlen_int: int(&self.infos, "SVLEN"),
            len_fmt_int: int(&self.formats, "LEN"),
        }
    }

    /// The header text.
    pub fn to_bytes(&self) -> Vec<u8> {
        let mut o = Vec::with_capacity(256 + 48 * self.metas.len());
        self.write_into(&mut o);
        o
    }

    /// Appends the header text to `o`.
    pub fn write_into(&self, o: &mut Vec<u8>) {
        o.extend_from_slice(b"##fileformat=");
        o.extend_from_slice(self.fileformat.as_bytes());
        o.push(b'\n');
        match &self.pass_line {
            Some(l) => {
                o.extend_from_slice(b"##");
                o.extend_from_slice(l.as_bytes());
                o.push(b'\n');
            }
            None => self.filter_line(0, o),
        }
        for m in &self.metas {
            match *m {
                Meta::Contig(i) => {
                    let (name, len) = &self.contigs[i as usize];
                    o.extend_from_slice(b"##contig=<ID=");
                    o.extend_from_slice(name.as_bytes());
                    if let Some(l) = len {
                        o.extend_from_slice(b",length=");
                        crate::num::put_int(o, *l);
                    }
                    o.extend_from_slice(b">\n");
                }
                Meta::Info(i) => def_line(b"INFO", &self.infos[i as usize], o),
                Meta::Format(i) => def_line(b"FORMAT", &self.formats[i as usize], o),
                Meta::Filter(i) => self.filter_line(i, o),
                Meta::Line(ref l) => {
                    o.extend_from_slice(b"##");
                    o.extend_from_slice(l.as_bytes());
                    o.push(b'\n');
                }
            }
        }
        if let Some(p) = &self.provenance {
            o.extend_from_slice(p.as_bytes());
            o.push(b'\n');
        }
        o.extend_from_slice(b"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO");
        if !self.samples.is_empty() {
            o.extend_from_slice(b"\tFORMAT");
            for s in &self.samples {
                o.push(b'\t');
                o.extend_from_slice(s.as_bytes());
            }
        }
        o.push(b'\n');
    }

    fn filter_line(&self, i: u32, o: &mut Vec<u8>) {
        let (id, d) = &self.filters[i as usize];
        o.extend_from_slice(b"##FILTER=<ID=");
        o.extend_from_slice(id.as_bytes());
        o.extend_from_slice(b",Description=\"");
        o.extend_from_slice(escape(d).as_bytes());
        o.extend_from_slice(b"\">\n");
    }
}

/// Looking things up, for headers read from a file
/// ([`Reader`](crate::reader::Reader)) as well as built ones.
impl Header {
    /// The `##fileformat` value (`VCFv4.3`).
    pub fn fileformat(&self) -> &str {
        &self.fileformat
    }

    /// The sample names, in column order.
    pub fn samples(&self) -> &[String] {
        &self.samples
    }

    /// The column index of sample `name`.
    pub fn sample_index(&self, name: &str) -> Option<usize> {
        self.samples.iter().position(|s| s == name)
    }

    /// The number of contigs; their ids are `0..n_contigs()`.
    pub fn n_contigs(&self) -> usize {
        self.contigs.len()
    }

    /// The length of contig `id`, if the header gives one.
    pub fn contig_len(&self, id: u32) -> Option<u64> {
        self.contigs.get(id as usize).and_then(|c| c.1)
    }

    /// The key of FILTER `id` (`PASS` is always there).
    pub fn filter_key(&self, id: &str) -> Option<FilterKey> {
        self.filters.iter().position(|f| f.0 == id).map(|i| FilterKey(i as u32))
    }

    /// The name of a FILTER key.
    pub fn filter_name(&self, k: FilterKey) -> Option<&str> {
        self.filters.get(k.0 as usize).map(|f| f.0.as_str())
    }

    /// Every INFO definition with its key, in header order.
    pub fn infos(&self) -> impl Iterator<Item = (InfoKey, &Def)> {
        self.infos.iter().enumerate().map(|(i, d)| (InfoKey(i as u32), d))
    }

    /// Every FORMAT definition with its key, in header order.
    pub fn formats(&self) -> impl Iterator<Item = (FormatKey, &Def)> {
        self.formats.iter().enumerate().map(|(i, d)| (FormatKey(i as u32), d))
    }
}

fn def_line(what: &[u8], d: &Def, o: &mut Vec<u8>) {
    o.extend_from_slice(b"##");
    o.extend_from_slice(what);
    o.extend_from_slice(b"=<ID=");
    o.extend_from_slice(d.id.as_bytes());
    o.extend_from_slice(b",Number=");
    match d.number {
        Number::Count(n) => crate::num::put_int(o, n),
        Number::A => o.push(b'A'),
        Number::R => o.push(b'R'),
        Number::G => o.push(b'G'),
        Number::Any => o.push(b'.'),
    }
    o.extend_from_slice(b",Type=");
    o.extend_from_slice(d.ty.name().as_bytes());
    o.extend_from_slice(b",Description=\"");
    o.extend_from_slice(escape(&d.description).as_bytes());
    o.extend_from_slice(b"\">\n");
}

/// A description inside quotes: `\` and `"` escaped.
fn escape(s: &str) -> String {
    if !s.contains(['"', '\\']) {
        return s.to_string();
    }
    let mut o = String::with_capacity(s.len() + 4);
    for c in s.chars() {
        if c == '"' || c == '\\' {
            o.push('\\');
        }
        o.push(c);
    }
    o
}

fn check_text(s: &str) -> Result<()> {
    if s.bytes().any(|c| c == b'\n' || c == b'\r' || c == b'\t') {
        bail!("a description must be one line without tabs");
    }
    Ok(())
}

fn check_def(id: &str, number: Number, ty: Type, description: &str, what: &str) -> Result<()> {
    if !valid_key(id) {
        bail!("'{id}' is not a valid {what} key (VCF 4.3: ^([A-Za-z_][0-9A-Za-z_.]*|1000G)$)");
    }
    if ty == Type::Flag && number != Number::Count(0) {
        bail!("{what}/{id}: a Flag must have Number=0");
    }
    if ty != Type::Flag && number == Number::Count(0) {
        bail!("{what}/{id}: Number=0 is only for flags");
    }
    check_text(description)
}

/// VCF 4.3's INFO/FORMAT key rule: `^([A-Za-z_][0-9A-Za-z_.]*|1000G)$`.
fn valid_key(id: &str) -> bool {
    let b = id.as_bytes();
    id == "1000G"
        || (!b.is_empty()
            && (b[0].is_ascii_alphabetic() || b[0] == b'_')
            && b[1..].iter().all(|&c| c.is_ascii_alphanumeric() || c == b'_' || c == b'.'))
}

/// VCF 4.3's contig name rule (section 1.4.7):
/// `[0-9A-Za-z!#$%&+./:;?@^_|~-][0-9A-Za-z!#$%&*+./:;=?@^_|~-]*`.
fn valid_contig(name: &str) -> bool {
    let ok = |c: u8, first: bool| {
        c.is_ascii_alphanumeric()
            || b"!#$%&+./:;?@^_|~-".contains(&c)
            || (!first && (c == b'*' || c == b'='))
    };
    let b = name.as_bytes();
    !b.is_empty() && ok(b[0], true) && b[1..].iter().all(|&c| ok(c, false))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pass_comes_second_and_provenance_last() {
        let mut h = Header::new();
        h.contig("chr1", Some(10)).unwrap();
        h.std_info("END").unwrap();
        h.provenance("##mm={\"tool\":\"x\"}\n").unwrap();
        h.filter("q10", "Quality below 10").unwrap();
        h.sample("s1").unwrap();
        let t = String::from_utf8(h.to_bytes()).unwrap();
        assert_eq!(
            t,
            "##fileformat=VCFv4.3\n\
             ##FILTER=<ID=PASS,Description=\"All filters passed\">\n\
             ##contig=<ID=chr1,length=10>\n\
             ##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position of the variant described in this record\">\n\
             ##FILTER=<ID=q10,Description=\"Quality below 10\">\n\
             ##mm={\"tool\":\"x\"}\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\n"
        );
    }

    #[test]
    fn bad_definitions_are_refused() {
        let mut h = Header::new();
        assert!(h.info("1X", Number::Count(1), Type::Integer, "x").is_err());
        assert!(h.info("F", Number::Count(1), Type::Flag, "x").is_err());
        assert!(h.info("N", Number::Count(0), Type::Integer, "x").is_err());
        assert!(h.format("GT", Number::Count(2), Type::String, "x").is_err());
        assert!(h.contig("chr 1", None).is_err());
        assert!(h.contig("*chr", None).is_err());
        h.contig("chr1", None).unwrap();
        assert!(h.contig("chr1", None).is_err());
        assert!(h.filter("PASS", "again").is_err());
        assert!(h.std_info("NOPE").is_err());
        // asking for a standard field twice gives the same key
        let a = h.std_info("SVLEN").unwrap();
        assert_eq!(h.std_info("SVLEN").unwrap(), a);
    }

    #[test]
    fn descriptions_are_escaped() {
        let mut h = Header::new();
        h.info("X", Number::Any, Type::String, r#"a "quoted" \ word"#).unwrap();
        let t = String::from_utf8(h.to_bytes()).unwrap();
        assert!(t.contains(r#"Description="a \"quoted\" \\ word">"#), "{t}");
    }
}
