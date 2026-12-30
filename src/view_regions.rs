//! `mmvt view -r/-R`: the region options, read as `bcftools view` 1.25
//! reads them, and the conversion they ask for.

use anyhow::{Context, Result};
use clap::{Arg, ArgAction, ArgMatches, Command};
use mmio::log::warn;
use mmvt::region::{Overlap, Regions};
use mmvt::{NormOpts, Summary};
use std::path::Path;

/// The region options. bcftools keeps one value for -r and -R, the last
/// given, and reads it as a file if -R was given at all (so `-R F -r
/// chr1` reads a file named chr1); this does the same, which is why the
/// options are read by hand rather than derived.
#[derive(Debug, Default)]
pub struct RegionArgs {
    /// the last value of -r or -R
    list: Option<String>,
    /// whether -R was given
    is_file: bool,
    overlap: Option<Overlap>,
    /// regions after the file
    more: Vec<String>,
}

impl clap::Args for RegionArgs {
    fn augment_args(cmd: Command) -> Command {
        region_options(cmd).arg(
            Arg::new("more")
                .value_name("REGION")
                .num_args(0..)
                .action(ArgAction::Append)
                .help("Regions after the file, as bcftools takes them (when no -r or -R)"),
        )
    }

    fn augment_args_for_update(cmd: Command) -> Command {
        Self::augment_args(cmd)
    }
}

/// The region options of `norm`: as [`RegionArgs`], without regions after
/// the file (bcftools norm takes none).
#[derive(Debug, Default)]
pub struct NormRegionArgs(pub RegionArgs);

impl clap::Args for NormRegionArgs {
    fn augment_args(cmd: Command) -> Command {
        region_options(cmd)
    }

    fn augment_args_for_update(cmd: Command) -> Command {
        Self::augment_args(cmd)
    }
}

impl clap::FromArgMatches for NormRegionArgs {
    fn from_arg_matches(m: &ArgMatches) -> Result<Self, clap::Error> {
        RegionArgs::from_arg_matches(m).map(NormRegionArgs)
    }

    fn update_from_arg_matches(&mut self, m: &ArgMatches) -> Result<(), clap::Error> {
        *self = Self::from_arg_matches(m)?;
        Ok(())
    }
}

/// -r, -R and --regions-overlap.
fn region_options(cmd: Command) -> Command {
    {
        cmd.arg(
            Arg::new("regions")
                .short('r')
                .long("regions")
                .value_name("REG,...")
                .action(ArgAction::Append)
                .help("Only records in these regions: CHR, CHR:POS, CHR:BEG-END or CHR:BEG- (1-based, inclusive), comma-separated"),
        )
        .arg(
            Arg::new("regions_file")
                .short('R')
                .long("regions-file")
                .value_name("FILE")
                .action(ArgAction::Append)
                .help("Only records in the regions of FILE: CHR BEG END or CHR POS lines (tab-separated, 1-based; 0-based starts for `.bed`), or a VCF"),
        )
        .arg(
            Arg::new("regions_overlap")
                .long("regions-overlap")
                .value_name("pos|record|variant")
                .value_parser(parse_overlap)
                .help("When a record is in a region: its POS is (pos), any base it covers is (record), or any base of the variant, an indel's anchor base left out, is (variant) [default: record]"),
        )
    }
}

impl clap::FromArgMatches for RegionArgs {
    fn from_arg_matches(m: &ArgMatches) -> Result<Self, clap::Error> {
        let last = |id: &str| -> Option<(usize, String)> {
            let idx = m.indices_of(id)?;
            let vals = m.get_many::<String>(id)?;
            idx.zip(vals).next_back().map(|(i, v)| (i, v.clone()))
        };
        let (r, f) = (last("regions"), last("regions_file"));
        let is_file = f.is_some();
        let list = match (r, f) {
            (Some(r), Some(f)) => Some(if r.0 > f.0 { r.1 } else { f.1 }),
            (r, f) => r.or(f).map(|x| x.1),
        };
        Ok(RegionArgs {
            list,
            is_file,
            overlap: m.get_one::<Overlap>("regions_overlap").copied(),
            more: m.try_get_many::<String>("more").ok().flatten().map(|v| v.cloned().collect()).unwrap_or_default(),
        })
    }

    fn update_from_arg_matches(&mut self, m: &ArgMatches) -> Result<(), clap::Error> {
        *self = Self::from_arg_matches(m)?;
        Ok(())
    }
}

fn parse_overlap(s: &str) -> Result<Overlap, String> {
    Overlap::parse(s).ok_or_else(|| format!("give pos, record, variant, 0, 1 or 2, not {s:?}"))
}

impl RegionArgs {
    /// The regions asked for, if any: -r or -R, else the regions after the
    /// file (read with the default overlap, as bcftools reads them).
    pub fn regions(&self) -> Result<Option<Regions>> {
        let overlap = self.overlap.unwrap_or_default();
        let r = match &self.list {
            Some(f) if self.is_file => Regions::from_file(f).context("failed to read the regions")?.with_overlap(overlap),
            Some(list) => Regions::parse(list).context("failed to read the regions")?.with_overlap(overlap),
            None if !self.more.is_empty() => Regions::parse(&self.more.join(",")).context("failed to read the regions")?,
            None => return Ok(None),
        };
        Ok(Some(r))
    }
}

/// Converts the records of `input` in the regions asked for, if any were
/// (else None, for a plain conversion), and passes on htslib's warnings.
pub fn convert(a: &RegionArgs, input: &Path, output: &Path, opts: &NormOpts) -> Result<Option<Summary>> {
    let Some(regions) = a.regions()? else { return Ok(None) };
    let s = mmvt::convert_regions(input, &regions, output, opts)?;
    for w in &s.warnings {
        warn!("{w}");
    }
    Ok(Some(s))
}
