//! The hash table htslib keeps an index's bins in (klib's `khash.h`, as in
//! htslib 1.25: `KHASH_MAP_INIT_INT(bin, bins_t)`), ported for its order.
//!
//! htslib writes each sequence's bins in the order of this table's buckets,
//! which depends on every insertion and resize before. Making the same
//! insertions here gives the same order, so the index is the bytes htslib
//! writes. Only what index building uses is ported: `kh_put`, `kh_resize`
//! and walking the buckets (`compress_binning`'s `kh_del` only marks a
//! bucket, which changes no order, so it is done on the walked list).

const UPPER: f64 = 0.77;

#[inline]
fn isempty(f: &[u32], i: u32) -> bool {
    (f[(i >> 4) as usize] >> ((i & 0xf) << 1)) & 2 != 0
}

#[inline]
fn isdel(f: &[u32], i: u32) -> bool {
    (f[(i >> 4) as usize] >> ((i & 0xf) << 1)) & 1 != 0
}

#[inline]
fn iseither(f: &[u32], i: u32) -> bool {
    (f[(i >> 4) as usize] >> ((i & 0xf) << 1)) & 3 != 0
}

#[inline]
fn set_isempty_false(f: &mut [u32], i: u32) {
    f[(i >> 4) as usize] &= !(2u32 << ((i & 0xf) << 1));
}

#[inline]
fn set_isboth_false(f: &mut [u32], i: u32) {
    f[(i >> 4) as usize] &= !(3u32 << ((i & 0xf) << 1));
}

#[inline]
fn set_isdel_true(f: &mut [u32], i: u32) {
    f[(i >> 4) as usize] |= 1u32 << ((i & 0xf) << 1);
}

/// `__ac_fsize`: the flag words for `m` buckets.
fn fsize(m: u32) -> usize {
    if m < 16 { 1 } else { (m >> 4) as usize }
}

/// `kroundup32`.
fn roundup32(x: u32) -> u32 {
    let mut x = x.wrapping_sub(1);
    x |= x >> 1;
    x |= x >> 2;
    x |= x >> 4;
    x |= x >> 8;
    x |= x >> 16;
    x.wrapping_add(1)
}

/// `khash_t(bin)`: u32 keys, hashed as themselves, to values `V`.
#[derive(Clone, Debug, Default)]
pub(crate) struct KHash<V> {
    n_buckets: u32,
    size: u32,
    n_occupied: u32,
    upper_bound: u32,
    flags: Vec<u32>,
    keys: Vec<u32>,
    vals: Vec<V>,
}

impl<V: Default> KHash<V> {
    pub(crate) fn new() -> Self {
        KHash { n_buckets: 0, size: 0, n_occupied: 0, upper_bound: 0, flags: Vec::new(), keys: Vec::new(), vals: Vec::new() }
    }

    /// `kh_size`.
    #[cfg(test)]
    pub(crate) fn len(&self) -> u32 {
        self.size
    }

    /// The keys and values in bucket order (htslib's `for (k = kh_begin(h);
    /// k != kh_end(h); ++k) if (kh_exist(h, k))`), leaving the table empty.
    pub(crate) fn drain_in_order(&mut self) -> Vec<(u32, V)> {
        let mut out = Vec::with_capacity(self.size as usize);
        for x in 0..self.n_buckets {
            if !iseither(&self.flags, x) {
                out.push((self.keys[x as usize], std::mem::take(&mut self.vals[x as usize])));
            }
        }
        *self = KHash::new();
        out
    }

    /// `kh_resize`.
    fn resize(&mut self, new_n: u32) {
        let mut new_n = roundup32(new_n);
        if new_n < 4 {
            new_n = 4;
        }
        if self.size >= (new_n as f64 * UPPER + 0.5) as u32 {
            return; // requested size is too small
        }
        let mut new_flags = vec![0xaaaa_aaaau32; fsize(new_n)];
        if self.n_buckets < new_n {
            self.keys.resize(new_n as usize, 0);
            self.vals.resize_with(new_n as usize, V::default);
        }
        let new_mask = new_n - 1;
        for j in 0..self.n_buckets {
            if iseither(&self.flags, j) {
                continue;
            }
            let mut key = self.keys[j as usize];
            let mut val = std::mem::take(&mut self.vals[j as usize]);
            set_isdel_true(&mut self.flags, j);
            loop {
                // kick-out process, sort of like cuckoo hashing
                let mut step = 0u32;
                let mut i = key & new_mask;
                while !isempty(&new_flags, i) {
                    step += 1;
                    i = (i + step) & new_mask;
                }
                set_isempty_false(&mut new_flags, i);
                if i < self.n_buckets && !iseither(&self.flags, i) {
                    std::mem::swap(&mut key, &mut self.keys[i as usize]);
                    std::mem::swap(&mut val, &mut self.vals[i as usize]);
                    set_isdel_true(&mut self.flags, i);
                } else {
                    self.keys[i as usize] = key;
                    self.vals[i as usize] = val;
                    break;
                }
            }
        }
        if self.n_buckets > new_n {
            self.keys.truncate(new_n as usize);
            self.vals.truncate(new_n as usize);
        }
        self.flags = new_flags;
        self.n_buckets = new_n;
        self.n_occupied = self.size;
        self.upper_bound = (new_n as f64 * UPPER + 0.5) as u32;
    }

    /// `kh_put`, then the value: the one there, or a new default one.
    pub(crate) fn entry(&mut self, key: u32) -> &mut V {
        if self.n_occupied >= self.upper_bound {
            if self.n_buckets > self.size << 1 {
                self.resize(self.n_buckets - 1); // clear "deleted" buckets
            } else {
                self.resize(self.n_buckets + 1); // expand
            }
        }
        let mask = self.n_buckets - 1;
        let mut x = self.n_buckets;
        let mut site = self.n_buckets;
        let mut i = key & mask;
        if isempty(&self.flags, i) {
            x = i;
        } else {
            let last = i;
            let mut step = 0u32;
            while !isempty(&self.flags, i) && (isdel(&self.flags, i) || self.keys[i as usize] != key) {
                if isdel(&self.flags, i) {
                    site = i;
                }
                step += 1;
                i = (i + step) & mask;
                if i == last {
                    x = site;
                    break;
                }
            }
            if x == self.n_buckets {
                x = if isempty(&self.flags, i) && site != self.n_buckets { site } else { i };
            }
        }
        if isempty(&self.flags, x) {
            self.keys[x as usize] = key;
            set_isboth_false(&mut self.flags, x);
            self.size += 1;
            self.n_occupied += 1;
            self.vals[x as usize] = V::default();
        } else if isdel(&self.flags, x) {
            self.keys[x as usize] = key;
            set_isboth_false(&mut self.flags, x);
            self.size += 1;
            self.vals[x as usize] = V::default();
        }
        &mut self.vals[x as usize]
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn small_keys_in_a_fresh_table_come_out_in_key_order() {
        let mut h: KHash<u32> = KHash::new();
        for k in [3, 1, 2] {
            *h.entry(k) += 10 + k;
        }
        *h.entry(1) += 1;
        let got = h.drain_in_order();
        assert_eq!(got, [(1, 12), (2, 12), (3, 13)]);
        assert_eq!(h.len(), 0);
    }

    #[test]
    fn resizes_keep_every_key_once() {
        let mut h: KHash<u32> = KHash::new();
        let mut x = 7u32;
        let mut want = std::collections::BTreeMap::new();
        for n in 0..5000u32 {
            x = x.wrapping_mul(1_103_515_245).wrapping_add(12345);
            let key = (x >> 8) % 40_000;
            *h.entry(key) = n;
            want.insert(key, n);
        }
        assert_eq!(h.len() as usize, want.len());
        let mut got = h.drain_in_order();
        got.sort_unstable();
        assert_eq!(got, want.into_iter().collect::<Vec<_>>());
    }
}
