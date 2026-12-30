//! `mmvt query`'s options for picking records and files (-r/-R, -t/-T,
//! the overlaps, -v), and bcftools 1.25's other query options mmvt takes
//! (-a, -c, --verbosity), read as bcftools reads them.

use anyhow::{Context, Result};
use clap::{Arg, ArgAction, ArgMatches, Command};
use mmvt::region::{Overlap, Regions};
use mmvt::view::Targets;
use std::path::PathBuf;

/// The options. bcftools keeps one value for -r and -R, the last given,
/// and reads it as a file if -R was given at all (so `-R F -r chr1` reads
/// a file named chr1), and the same for -t and -T; `-a` and `-f` both set
/// the format, the last wins. This does the same, which is why the
/// options are read by hand rather than derived.
#[derive(Debug, Default)]
pub struct QuerySel {
    regions: Option<(String, bool)>,
    regions_overlap: Option<Overlap>,
    targets: Option<(String, bool)>,
    targets_overlap: Option<mmvt::view::Overlap>,
    /// `-v FILE`
    pub vcf_list: Option<PathBuf>,
    /// the format `-a` makes, if it was given after the last `-f`
    annots: Option<String>,
}

fn overlap_help(what: &str, default: &str) -> String {
    format!(
        "When a record is in a {what}: its POS is (pos, 0), any base it covers is (record, 1), or any base of the variant, an indel's anchor base left out, is (variant, 2) [default: {default}]"
    )
}

impl clap::Args for QuerySel {
    fn augment_args(cmd: Command) -> Command {
        cmd.arg(
            Arg::new("regions")
                .short('r')
                .long("regions")
                .value_name("REG,...")
                .action(ArgAction::Append)
                .allow_hyphen_values(true)
                .help("Only records in these regions, read through the index: CHR, CHR:POS, CHR:BEG-END or CHR:BEG- (1-based, inclusive), comma-separated"),
        )
        .arg(
            Arg::new("regions_file")
                .short('R')
                .long("regions-file")
                .value_name("FILE")
                .action(ArgAction::Append)
                .help("Only records in the regions of FILE (CHR BEG END or CHR POS lines, tab-separated, 1-based; 0-based starts for `.bed`), read through the index"),
        )
        .arg(
            Arg::new("regions_overlap")
                .long("regions-overlap")
                .value_name("pos|record|variant")
                .value_parser(parse_overlap)
                .help(overlap_help("region", "record")),
        )
        .arg(
            Arg::new("targets")
                .short('t')
                .long("targets")
                .value_name("[^]REG,...")
                .action(ArgAction::Append)
                .allow_hyphen_values(true)
                .help("Only records in these targets (as -r), read as a stream: no index needed; ^ first leaves them out"),
        )
        .arg(
            Arg::new("targets_file")
                .short('T')
                .long("targets-file")
                .value_name("[^]FILE")
                .action(ArgAction::Append)
                .help("Only records in the targets of FILE (as -R), read as a stream; ^FILE leaves them out"),
        )
        .arg(
            Arg::new("targets_overlap")
                .long("targets-overlap")
                .value_name("pos|record|variant")
                .value_parser(parse_targets_overlap)
                .help(overlap_help("target", "pos")),
        )
        .arg(
            Arg::new("vcf_list")
                .short('v')
                .long("vcf-list")
                .value_name("FILE")
                .value_parser(clap::value_parser!(PathBuf))
                .help("Query each file named in FILE (one a line) in turn, with the files given after the options read alongside each"),
        )
        .arg(
            Arg::new("annots")
                .short('a')
                .long("annots")
                .value_name("TAG,...")
                .action(ArgAction::Append)
                .hide(true)
                .help("The format %CHROM %POS %MASK %REF %ALT %TAG... (tab-separated), as bcftools' -a"),
        )
        .arg(
            Arg::new("collapse")
                .short('c')
                .long("collapse")
                .value_name("STRING")
                .hide(true)
                .value_parser(|_: &str| -> Result<String, String> {
                    Err("the --collapse option is obsolete (bcftools 1.25 refuses it too)".into())
                }),
        )
        .arg(
            Arg::new("verbosity")
                .long("verbosity")
                .value_name("INT")
                .hide(true)
                .value_parser(clap::value_parser!(i32))
                .help("Taken for bcftools' sake and not used (see --quiet, --verbose)"),
        )
    }

    fn augment_args_for_update(cmd: Command) -> Command {
        Self::augment_args(cmd)
    }
}

/// The last value of options `a` and `b`, and whether `b` was given at all.
pub(crate) fn last_of(m: &ArgMatches, a: &str, b: &str) -> Option<(String, bool)> {
    let last = |id: &str| -> Option<(usize, String)> {
        let idx = m.indices_of(id)?;
        let vals = m.get_many::<String>(id)?;
        idx.zip(vals).next_back().map(|(i, v)| (i, v.clone()))
    };
    let (x, y) = (last(a), last(b));
    let is_file = y.is_some();
    let v = match (x, y) {
        (Some(x), Some(y)) => Some(if x.0 > y.0 { x.1 } else { y.1 }),
        (x, y) => x.or(y).map(|v| v.1),
    };
    v.map(|v| (v, is_file))
}

impl clap::FromArgMatches for QuerySel {
    fn from_arg_matches(m: &ArgMatches) -> Result<Self, clap::Error> {
        // -a: "%CHROM\t%POS\t%MASK\t%REF\t%ALT\t%" then the tags, each
        // comma a "\t%", then a newline; it wins over an earlier -f
        let a = m.indices_of("annots").and_then(|i| i.max()).zip(m.get_many::<String>("annots").and_then(|mut v| v.next_back()));
        let f = m.indices_of("format").and_then(|i| i.max());
        let annots = match (a, f) {
            (Some((ai, tags)), f) if f.is_none_or(|f| ai > f) => {
                Some(format!("%CHROM\t%POS\t%MASK\t%REF\t%ALT\t%{}\n", tags.replace(',', "\t%")))
            }
            _ => None,
        };
        Ok(QuerySel {
            regions: last_of(m, "regions", "regions_file"),
            regions_overlap: m.get_one::<Overlap>("regions_overlap").copied(),
            targets: last_of(m, "targets", "targets_file"),
            targets_overlap: m.get_one::<mmvt::view::Overlap>("targets_overlap").copied(),
            vcf_list: m.get_one::<PathBuf>("vcf_list").cloned(),
            annots,
        })
    }

    fn update_from_arg_matches(&mut self, m: &ArgMatches) -> Result<(), clap::Error> {
        *self = Self::from_arg_matches(m)?;
        Ok(())
    }
}

pub(crate) fn parse_overlap(s: &str) -> Result<Overlap, String> {
    Overlap::parse(s).ok_or_else(|| format!("give pos, record, variant, 0, 1 or 2, not {s:?}"))
}

fn parse_targets_overlap(s: &str) -> Result<mmvt::view::Overlap, String> {
    mmvt::view::Overlap::parse(s).map_err(|_| format!("give pos, record, variant, 0, 1 or 2, not {s:?}"))
}

impl QuerySel {
    /// The regions asked for (`-r`/`-R`), with `--regions-overlap`.
    pub fn regions(&self) -> Result<Option<Regions>> {
        let overlap = self.regions_overlap.unwrap_or_default();
        Ok(match &self.regions {
            Some((f, true)) => Some(Regions::from_file(f).context("failed to read the regions")?.with_overlap(overlap)),
            Some((list, false)) => Some(Regions::parse(list).context("failed to read the regions")?.with_overlap(overlap)),
            None => None,
        })
    }

    /// The targets asked for (`-t`/`-T`), with `--targets-overlap`.
    pub fn targets(&self) -> Result<Option<Targets>> {
        let mut t = match &self.targets {
            Some((f, true)) => Targets::read_file(f)?,
            Some((list, false)) => Targets::parse(list)?,
            None => return Ok(None),
        };
        if let Some(o) = self.targets_overlap {
            t.overlap = o;
        }
        Ok(Some(t))
    }

    /// The format `-a` makes, if it came after the last `-f`.
    pub fn annots_format(&self) -> Option<&str> {
        self.annots.as_deref()
    }
}
