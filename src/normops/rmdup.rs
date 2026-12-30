//! `bcftools norm -d exact`: which records at one position have the same
//! alleles, as bcftools 1.25's `cmpals_add()` and `cmpals_match()`
//! (vcfnorm.c) tell.
//!
//! REF is compared in any case. A biallelic record's ALT is compared in
//! upper case, except a symbolic ALT, which is compared as it is with
//! `.SVLEN` added when INFO/SVLEN (an Integer) has a value; a multiallelic
//! record matches one with as many alleles whose ALTs (in upper case)
//! include each of its ALTs. A record with no ALT matches on REF alone.

use super::{cols, info_get};
use crate::bcf::strnum::str2int;
use crate::bcf::{BcfHeader, INT32_MISSING, TagType};
use crate::norm::set_sequence_case;
use anyhow::Result;

/// bcftools' `strdup_allele_key`: the allele in upper case (not a symbolic
/// allele's name, nor a breakend's mate).
fn allele_key(a: &[u8], out: &mut Vec<u8>) {
    let s = out.len();
    out.extend_from_slice(a);
    set_sequence_case(&mut out[s..], false);
}

fn put(out: &mut Vec<u8>, f: impl FnOnce(&mut Vec<u8>)) {
    let at = out.len();
    out.extend_from_slice(&[0; 4]);
    f(out);
    let n = (out.len() - at - 4) as u32;
    out[at..at + 4].copy_from_slice(&n.to_le_bytes());
}

/// htslib reads the first SVLEN value of a VCF line as `vcf_parse` encodes
/// it, `bcf_get_info_int32` returns it: None where bcftools uses the
/// allele alone.
fn svlen(info: &[u8], hdr: &BcfHeader) -> Option<i32> {
    let id = hdr.tag_id(b"SVLEN")?;
    if hdr.info(id)?.ty != TagType::Integer {
        return None;
    }
    let v = info_get(info, b"SVLEN")?;
    // a key without a value has no values
    if v.is_empty() && !info.split(|&b| b == b';').any(|f| f.starts_with(b"SVLEN=")) {
        return None;
    }
    let first = &v[..memchr::memchr(b',', v).unwrap_or(v.len())];
    let (x, used, ovf) = str2int(first);
    Some(if used == 0 || ovf || x < -2_147_483_640 || x > i32::MAX as i64 { INT32_MISSING } else { x as i32 })
}

/// Appends the `-d exact` key of a VCF line to `out`: the number of
/// alleles, REF, then the ALT keys, each with its length.
pub(crate) fn key(line: &[u8], hdr: &BcfHeader, out: &mut Vec<u8>) -> Result<()> {
    let (c, _) = cols(line)?;
    let alts: Vec<&[u8]> = if c[4] == b"." { Vec::new() } else { c[4].split(|&b| b == b',').collect() };
    out.extend_from_slice(&((alts.len() + 1) as u32).to_le_bytes());
    put(out, |o| o.extend_from_slice(c[3]));
    if alts.len() == 1 && alts[0].first() == Some(&b'<') {
        // strdup_alt_svlen
        put(out, |o| {
            o.extend_from_slice(alts[0]);
            if let Some(n) = svlen(c[7], hdr) {
                o.extend_from_slice(format!(".{n}").as_bytes());
            }
        });
    } else {
        for a in alts {
            put(out, |o| allele_key(a, o));
        }
    }
    Ok(())
}

/// A key read back.
struct Key {
    n: u32,
    /// REF, then the ALT keys
    parts: Vec<Vec<u8>>,
}

fn decode(k: &[u8]) -> Key {
    let n = u32::from_le_bytes([k[0], k[1], k[2], k[3]]);
    let mut parts = Vec::new();
    let mut i = 4;
    while i + 4 <= k.len() {
        let l = u32::from_le_bytes([k[i], k[i + 1], k[i + 2], k[i + 3]]) as usize;
        parts.push(k[i + 4..i + 4 + l].to_vec());
        i += 4 + l;
    }
    Key { n, parts }
}

/// `strcasecmp(a, b) == 0` on C strings.
fn eq_ci(a: &[u8], b: &[u8]) -> bool {
    let cut = |s: &[u8]| -> usize { memchr::memchr(0, s).unwrap_or(s.len()) };
    let (a, b) = (&a[..cut(a)], &b[..cut(b)]);
    a.eq_ignore_ascii_case(b)
}

/// bcftools' `cmpals_t`: the records written so far at one position.
#[derive(Default)]
pub(crate) struct Seen {
    keys: Vec<Key>,
}

impl Seen {
    /// `cmpals_reset`
    pub fn reset(&mut self) {
        self.keys.clear();
    }

    /// `cmpals_add`
    pub fn add(&mut self, key: &[u8]) {
        self.keys.push(decode(key));
    }

    /// `cmpals_match`
    pub fn matches(&self, key: &[u8]) -> bool {
        let k = decode(key);
        self.keys.iter().any(|s| {
            if s.n != k.n || !eq_ci(&k.parts[0], &s.parts[0]) {
                return false;
            }
            if k.n == 2 {
                return k.parts[1] == s.parts[1];
            }
            k.parts[1..].iter().all(|a| s.parts[1..].contains(a))
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn hdr() -> BcfHeader {
        let t = "##fileformat=VCFv4.3\n##contig=<ID=c>\n##INFO=<ID=SVLEN,Number=A,Type=Integer,Description=\"x\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
        BcfHeader::parse(t.as_bytes()).unwrap()
    }

    fn k(line: &str) -> Vec<u8> {
        let mut v = Vec::new();
        key(line.as_bytes(), &hdr(), &mut v).unwrap();
        v
    }

    #[test]
    fn alleles_are_compared_as_cmpals_compares_them() {
        let mut s = Seen::default();
        s.add(&k("c\t1\t.\tA\tC\t.\t.\t."));
        assert!(s.matches(&k("c\t1\t.\ta\tc\t.\t.\t.")));
        assert!(!s.matches(&k("c\t1\t.\tA\tG\t.\t.\t.")));
        // symbolic: SVLEN counts, case too
        s.add(&k("c\t1\t.\tA\t<DEL>\t.\t.\tSVLEN=-10"));
        assert!(s.matches(&k("c\t1\t.\tA\t<DEL>\t.\t.\tSVLEN=-10")));
        assert!(!s.matches(&k("c\t1\t.\tA\t<DEL>\t.\t.\tSVLEN=-11")));
        assert!(!s.matches(&k("c\t1\t.\tA\t<del>\t.\t.\tSVLEN=-10")));
        // multiallelic: each ALT among the other's
        s.add(&k("c\t1\t.\tA\tC,G\t.\t.\t."));
        assert!(s.matches(&k("c\t1\t.\tA\tg,c\t.\t.\t.")));
        assert!(!s.matches(&k("c\t1\t.\tA\tC,T\t.\t.\t.")));
        // no ALT: REF alone
        s.add(&k("c\t1\t.\tAC\t.\t.\t.\t."));
        assert!(s.matches(&k("c\t1\t.\tac\t.\t.\t.\t.")));
    }
}
