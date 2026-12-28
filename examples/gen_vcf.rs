//! A seeded random reference and VCF, for the golden harness (dev/golden):
//!
//! ```text
//! gen_vcf --seed 7 --out DIR [--records 400] [--bad]
//! ```
//!
//! What it writes is described in tests/common/synth.rs.

#[path = "../tests/common/synth.rs"]
mod synth;

use anyhow::{Context, Result, bail};
use std::path::PathBuf;

fn main() -> Result<()> {
    let mut seed = 1u64;
    let mut out = PathBuf::from(".");
    let mut records = 400u64;
    let mut bad = false;
    let mut args = std::env::args().skip(1);
    while let Some(a) = args.next() {
        match a.as_str() {
            "--seed" => seed = args.next().context("--seed N")?.parse()?,
            "--out" => out = args.next().context("--out DIR")?.into(),
            "--records" => records = args.next().context("--records N")?.parse()?,
            "--bad" => bad = true,
            _ => bail!("usage: gen_vcf --seed N --out DIR [--records N] [--bad]"),
        }
    }
    synth::generate(seed, &out, records, bad)
}
