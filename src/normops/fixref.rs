//! `bcftools norm -c s`: REF set from the reference, as bcftools 1.25's
//! `fix_ref()` sets it, and ALTs equal to REF dropped, as its
//! `fix_dup_alt()` drops them (vcfnorm.c).
//!
//! [`fix_ref`] works on the alleles alone: IUPAC codes in the alleles
//! become their first base; a REF of `.` becomes the reference base; N in
//! REF (and at the same place in an ALT) takes the reference's base; then, if
//! REF still differs from the reference, an ALT of REF's length that matches
//! the reference swaps places with REF (GT and INFO/AC follow), or else REF
//! is set from the reference and the ALT bases that copied the old REF follow
//! it. [`rewrite`] writes the record with what changed, as htslib writes a
//! record whose alleles, GT and AC were updated.

use crate::bcf::{
    BcfHeader, BcfRecord, FIXED, dec_size, dec_typed_int1, enc_int1, enc_vchar, enc_vint, get_rlen, put_fixed, shift,
};
use crate::norm::{is_sequence_allele, replace_iupac};

/// What [`fix_ref`] did.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) enum Fix {
    /// nothing needed (REF matched and no IUPAC code was replaced)
    Unchanged,
    /// these alleles, REF first (bcftools' "added" count)
    Set(Vec<Vec<u8>>),
    /// these alleles: REF swapped with the ALT at this index ("modified")
    Swap(Vec<Vec<u8>>, usize),
}

fn is_n(c: u8) -> bool {
    c == b'N' || c == b'n'
}

/// `fix_ref` on a record's alleles (REF first), `fasta` the reference's
/// bases under REF (as many as REF has).
pub(crate) fn fix_ref(alleles: &[&[u8]], fasta: &[u8]) -> Fix {
    let reflen = alleles[0].len();
    let mut rf = fasta.to_vec();
    replace_iupac(&mut rf);
    let mut als: Vec<Vec<u8>> = alleles.iter().map(|a| a.to_vec()).collect();
    let mut ret = false;
    for a in als.iter_mut() {
        if !is_sequence_allele(a) {
            continue;
        }
        let old = a.clone();
        replace_iupac(a);
        ret |= *a != old;
    }
    // REF missing
    if reflen == 1 && als[0][0] == b'.' {
        als[0][0] = rf[0];
        return Fix::Set(als);
    }
    if als[0].eq_ignore_ascii_case(&rf) {
        return if ret { Fix::Set(als) } else { Fix::Unchanged };
    }
    // N in REF where the reference has a base: the base, in REF and in the
    // ALTs that have N there too
    let mut ref_n_changed = false;
    for j in 0..reflen {
        if !is_n(als[0][j]) || is_n(rf[j]) {
            continue;
        }
        als[0][j] = rf[j];
        ref_n_changed = true;
        for a in als.iter_mut().skip(1) {
            if !is_sequence_allele(a) || a.len() <= j || !is_n(a[j]) {
                continue;
            }
            a[j] = rf[j];
        }
    }
    if ref_n_changed && als[0].eq_ignore_ascii_case(&rf) {
        return Fix::Set(als);
    }
    // an ALT of REF's length that is the reference: swapped with REF
    let ialt = (1..als.len()).find(|&i| is_sequence_allele(&als[i]) && als[i].len() == reflen && als[i].eq_ignore_ascii_case(&rf));
    match ialt {
        None => {
            let old_ref = als[0].clone();
            for a in als.iter_mut().skip(1) {
                if !is_sequence_allele(a) {
                    continue;
                }
                let n = a.len().min(reflen);
                for j in 0..n {
                    if a[j].eq_ignore_ascii_case(&old_ref[j]) {
                        a[j] = rf[j];
                    }
                }
            }
            als[0].copy_from_slice(&rf);
            Fix::Set(als)
        }
        Some(ialt) => {
            als.swap(0, ialt);
            Fix::Swap(als, ialt)
        }
    }
}

/// GT after REF and ALT `ialt` swapped places (`fix_ref`), and how many
/// alleles went from REF to ALT.
pub(crate) fn swap_gt(gt: &mut [i32], ialt: usize) -> i32 {
    let a = ialt as i32;
    let mut ni = 0;
    for x in gt.iter_mut() {
        if *x == 2 {
            *x = (a + 1) << 1;
            ni += 1;
        } else if *x == 3 {
            *x = ((a + 1) << 1) | 1;
            ni += 1;
        } else if *x == (a + 1) << 1 {
            *x = 2;
        } else if *x == ((a + 1) << 1) | 1 {
            *x = 3;
        }
    }
    ni
}

/// `fix_dup_alt`: the alleles with every ALT equal to REF (case aside)
/// left out, and the old allele numbers' new ones (REF for those left out).
pub(crate) fn dup_alt(alleles: &[&[u8]]) -> (Vec<Vec<u8>>, Vec<i32>) {
    let mut map = vec![0i32; alleles.len()];
    let mut out = vec![alleles[0].to_vec()];
    for (i, a) in alleles.iter().enumerate().skip(1) {
        if !a.eq_ignore_ascii_case(alleles[0]) {
            map[i] = out.len() as i32;
            out.push(a.to_vec());
        }
    }
    (out, map)
}

/// GT renumbered by `fix_dup_alt` (`map` from [`dup_alt`]); true if a
/// value changed. An allele number past the old alleles becomes REF.
pub(crate) fn dup_alt_gt(gt: &mut [i32], map: &[i32]) -> bool {
    let mut changed = false;
    for x in gt.iter_mut() {
        // missing (allele 0) and vector ends are left as they are
        if (*x >> 1) == 0 || *x == crate::bcf::INT32_END {
            continue;
        }
        let ial = (*x >> 1) - 1;
        if ial >= 0 && (ial as usize) < map.len() && ial == map[ial as usize] {
            continue;
        }
        let new = if ial >= 0 && (ial as usize) < map.len() { map[ial as usize] } else { 0 };
        *x = ((new + 1) << 1) | (*x & 1);
        changed = true;
    }
    changed
}

/// Writes `rec` to `out` with these alleles, as htslib writes a record
/// that `bcf_update_alleles` changed (rlen worked out again at its
/// position), with GT and an INFO integer field (`ac`: key and values)
/// replaced where they stand if given. `unpacked_filter`: htslib had the
/// FILTER unpacked, so an empty one is written as it encodes one. The
/// sample bytes are kept as they are (a record in memory).
pub(crate) fn rewrite(
    rec: &BcfRecord,
    hdr: &BcfHeader,
    alleles: &[&[u8]],
    gt: Option<(usize, &[i32])>,
    ac: Option<(usize, &[i32])>,
    unpacked_filter: bool,
    out: &mut Vec<u8>,
) {
    let raw = rec.raw();
    let (a0, a1) = rec.allele_span();
    let info0 = rec.info_start();
    let indiv = rec.indiv();
    let shared_end = raw.len() - indiv.len();
    let mut shared = Vec::with_capacity(shared_end + 64);
    shared.extend_from_slice(&raw[FIXED..a0]);
    for a in alleles {
        enc_vchar(&mut shared, a);
    }
    if unpacked_filter && rec.filters().is_empty() {
        shared.push(0);
    } else {
        shared.extend_from_slice(&raw[a1..info0]);
    }
    let mut f = info0;
    for _ in 0..rec.n_info() {
        let (k, q) = dec_typed_int1(raw, f).expect("checked");
        let (n, t, q) = dec_size(raw, q).expect("checked");
        let e = q + (n << shift(t));
        match ac {
            Some((key, v)) if k as i64 == key as i64 => {
                enc_int1(&mut shared, k);
                enc_vint(&mut shared, v, 0);
            }
            _ => shared.extend_from_slice(&raw[f..e]),
        }
        f = e;
    }
    shared.extend_from_slice(&raw[f..shared_end]);
    let mut ind = Vec::with_capacity(indiv.len() + 16);
    let ns = rec.n_sample();
    let mut p = 0;
    for _ in 0..rec.n_fmt() {
        let (k, q) = dec_typed_int1(indiv, p).expect("checked");
        let (n, t, q) = dec_size(indiv, q).expect("checked");
        let e = q + ((n * ns) << shift(t));
        match gt {
            Some((key, v)) if k as i64 == key as i64 && ns > 0 => {
                enc_int1(&mut ind, k);
                enc_vint(&mut ind, v, v.len() / ns);
            }
            _ => ind.extend_from_slice(&indiv[p..e]),
        }
        p = e;
    }
    ind.extend_from_slice(&indiv[p..]);
    let rlen = get_rlen(hdr, rec.pos(), alleles.len(), rec.n_info(), ns, rec.n_fmt(), &shared, &ind);
    put_fixed(out, &shared, &ind, rec.rid(), rec.pos(), rlen, rec.qual_bits(), rec.n_info(), alleles.len(), ns, rec.n_fmt());
    out.extend_from_slice(&shared);
    out.extend_from_slice(&ind);
}

#[cfg(test)]
mod tests {
    use super::*;

    fn fix(als: &[&str], fasta: &str) -> Fix {
        let a: Vec<&[u8]> = als.iter().map(|s| s.as_bytes()).collect();
        fix_ref(&a, fasta.as_bytes())
    }

    fn v(als: &[&str]) -> Vec<Vec<u8>> {
        als.iter().map(|s| s.as_bytes().to_vec()).collect()
    }

    #[test]
    fn ref_is_set_as_fix_ref_sets_it() {
        assert_eq!(fix(&["A", "C"], "A"), Fix::Unchanged);
        assert_eq!(fix(&["a", "C"], "A"), Fix::Unchanged);
        // IUPAC codes in ALT are replaced even when REF matches
        assert_eq!(fix(&["A", "R"], "A"), Fix::Set(v(&["A", "A"])));
        assert_eq!(fix(&[".", "C"], "G"), Fix::Set(v(&["G", "C"])));
        // a swap
        assert_eq!(fix(&["C", "T", "A"], "A"), Fix::Swap(v(&["A", "T", "C"]), 2));
        // N placeholders take the reference's base
        assert_eq!(fix(&["ANG", "ANGT"], "ACG"), Fix::Set(v(&["ACG", "ACGT"])));
        // no ALT matches: REF from the reference, copied bases follow
        assert_eq!(fix(&["CT", "CTA", "G"], "GT"), Fix::Set(v(&["GT", "GTA", "G"])));
    }

    #[test]
    fn gt_follows_a_swap() {
        // 0/2, 2|0, 1/.
        let mut gt = vec![2, 6, 7, 3, 4, 0];
        assert_eq!(swap_gt(&mut gt, 2), 2);
        assert_eq!(gt, vec![6, 2, 3, 7, 4, 0]);
    }

    #[test]
    fn alts_equal_to_ref_are_dropped() {
        let a: Vec<&[u8]> = vec![b"A", b"C", b"a", b"G"];
        let (als, map) = dup_alt(&a);
        assert_eq!(als, v(&["A", "C", "G"]));
        assert_eq!(map, vec![0, 1, 0, 2]);
        // 0/3, 2|1, ./.
        let mut gt = vec![2, 8, 6, 5, 0, 0];
        assert!(dup_alt_gt(&mut gt, &map));
        assert_eq!(gt, vec![2, 6, 2, 5, 0, 0]);
    }
}
