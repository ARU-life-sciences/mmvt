//! `mmvt view`'s subsetting and filtering options, named and read as
//! bcftools view 1.25 names and reads them.

use anyhow::Result;
use mmvt::view::{GtSelect, Keep, SampleSelect, Targets, VarTypes, ViewOpts, parse_ac, parse_af, parse_alleles};

#[derive(clap::Args, Default)]
#[command(next_help_heading = "Subset and filter (as bcftools view)")]
pub struct FilterArgs {
    /// Keep these samples, in this order (comma-separated); ^LIST keeps
    /// all but these, in header order
    #[arg(short = 's', long = "samples", value_name = "[^]LIST", allow_hyphen_values = true, conflicts_with = "samples_file")]
    samples: Option<String>,
    /// Keep the samples named in FILE, one a line; ^FILE all but these
    #[arg(short = 'S', long = "samples-file", value_name = "[^]FILE")]
    samples_file: Option<String>,
    /// Warn about unknown sample names instead of stopping
    #[arg(long = "force-samples")]
    force_samples: bool,
    /// Leave INFO/AC and INFO/AN as they are (no recount after -s)
    #[arg(short = 'I', long = "no-update")]
    no_update: bool,
    /// Remove ALT alleles that no genotype (of the samples kept) carries
    #[arg(short = 'a', long = "trim-alt-alleles")]
    trim_alt_alleles: bool,
    /// Remove the unseen allele (<*>, <NON_REF>, <X>) at variant sites;
    /// twice (-AA) at every site
    #[arg(short = 'A', long = "trim-unseen-allele", action = clap::ArgAction::Count)]
    trim_unseen_allele: u8,
    /// Drop the samples (sites only)
    #[arg(short = 'G', long = "drop-genotypes")]
    drop_genotypes: bool,
    /// Keep only these types: snps, mnps, indels, other, bnd, ref, overlap
    /// (comma-separated)
    #[arg(short = 'v', long = "types", value_name = "LIST", conflicts_with = "exclude_types")]
    types: Option<String>,
    /// Leave out these types
    #[arg(short = 'V', long = "exclude-types", value_name = "LIST")]
    exclude_types: Option<String>,
    /// At least INT alleles (REF included)
    #[arg(short = 'm', long = "min-alleles", value_name = "INT", allow_hyphen_values = true)]
    min_alleles: Option<String>,
    /// At most INT alleles (REF included)
    #[arg(short = 'M', long = "max-alleles", value_name = "INT", allow_hyphen_values = true)]
    max_alleles: Option<String>,
    /// Minimum allele count, of all ALTs (nref), the least (minor) or most
    /// (major) common allele, all but the most common (nonmajor) or the
    /// first ALT (alt1)
    #[arg(short = 'c', long = "min-ac", value_name = "INT[:TYPE]", allow_hyphen_values = true)]
    min_ac: Option<String>,
    /// Maximum allele count [:nref|alt1|minor|major|nonmajor]
    #[arg(short = 'C', long = "max-ac", value_name = "INT[:TYPE]", allow_hyphen_values = true)]
    max_ac: Option<String>,
    /// Minimum allele frequency [:nref|alt1|minor|major|nonmajor]
    #[arg(short = 'q', long = "min-af", value_name = "FLOAT[:TYPE]", allow_hyphen_values = true)]
    min_af: Option<String>,
    /// Maximum allele frequency [:nref|alt1|minor|major|nonmajor]
    #[arg(short = 'Q', long = "max-af", value_name = "FLOAT[:TYPE]", allow_hyphen_values = true)]
    max_af: Option<String>,
    /// Only records with an ID
    #[arg(short = 'k', long = "known")]
    known: bool,
    /// Only records without an ID
    #[arg(short = 'n', long = "novel")]
    novel: bool,
    /// Only records where every sample is phased
    #[arg(short = 'p', long = "phased", conflicts_with = "exclude_phased")]
    phased: bool,
    /// Leave out records where every sample is phased
    #[arg(short = 'P', long = "exclude-phased")]
    exclude_phased: bool,
    /// Only records whose ALTs only the samples kept carry
    #[arg(short = 'x', long = "private", conflicts_with = "exclude_private")]
    private: bool,
    /// Leave out records whose ALTs only the samples kept carry
    #[arg(short = 'X', long = "exclude-private")]
    exclude_private: bool,
    /// Only records with no called genotype
    #[arg(short = 'u', long = "uncalled", conflicts_with = "exclude_uncalled")]
    uncalled: bool,
    /// Leave out records with no called genotype
    #[arg(short = 'U', long = "exclude-uncalled")]
    exclude_uncalled: bool,
    /// Records with a hom, het or miss(ing) genotype in some sample; ^hom,
    /// ^het, ^miss: in none
    #[arg(short = 'g', long = "genotype", value_name = "[^]hom|het|miss")]
    genotype: Option<String>,
    /// Only records whose FILTER is one of these (comma-separated; `.` for
    /// none)
    #[arg(short = 'f', long = "apply-filters", value_name = "LIST")]
    apply_filters: Option<String>,
    /// Only records for which the expression is true, e.g. 'QUAL>30 &&
    /// FMT/DP[*]>10' (bcftools' filter expressions: docs/expressions.md)
    #[arg(short = 'i', long = "include", value_name = "EXPR", allow_hyphen_values = true, conflicts_with = "exclude")]
    include: Option<String>,
    /// Only records for which the expression is false
    #[arg(short = 'e', long = "exclude", value_name = "EXPR", allow_hyphen_values = true)]
    exclude: Option<String>,
    /// Only records in these targets (chr, chr:pos, chr:beg-end, chr:beg-,
    /// comma-separated); ^ first leaves them out. Read as a stream: no index
    #[arg(short = 't', long = "targets", value_name = "[^]LIST", allow_hyphen_values = true, conflicts_with = "targets_file")]
    targets: Option<String>,
    /// Only records in the targets in FILE (CHROM POS or CHROM BEG END
    /// columns; BED if named .bed); ^FILE leaves them out
    #[arg(short = 'T', long = "targets-file", value_name = "[^]FILE")]
    targets_file: Option<String>,
    /// What overlapping a target means: pos (0, POS in it), record (1, any
    /// base of REF), variant (2, any base that differs)
    #[arg(long = "targets-overlap", value_name = "pos|record|variant|0|1|2")]
    targets_overlap: Option<String>,
}

impl FilterArgs {
    /// The settings for [`mmvt::view::view_file`], or None when no option
    /// asks for anything but a conversion.
    pub fn opts(&self) -> Result<Option<ViewOpts>> {
        let keep = |only: bool, ex: bool| match (only, ex) {
            (true, _) => Some(Keep::Only),
            (_, true) => Some(Keep::Exclude),
            _ => None,
        };
        let samples = match (&self.samples, &self.samples_file) {
            (Some(s), _) => Some(SampleSelect::parse(s)),
            (_, Some(f)) => Some(SampleSelect::read_file(f)?),
            _ => None,
        };
        let num = |o: &Option<String>, what: &str| -> Result<i32> {
            match o {
                None => Ok(0),
                Some(s) => parse_alleles(s).map_err(|_| anyhow::anyhow!("could not parse argument: --{what} {s}")),
            }
        };
        let ac = |o: &Option<String>, what: &str| -> Result<Option<_>> {
            o.as_deref()
                .map(|s| parse_ac(s).map_err(|e| anyhow::anyhow!("--{what} {s}: {e}")))
                .transpose()
        };
        let af = |o: &Option<String>, what: &str| -> Result<Option<_>> {
            o.as_deref()
                .map(|s| parse_af(s).map_err(|e| anyhow::anyhow!("--{what} {s}: {e}")))
                .transpose()
        };
        let types = |o: &Option<String>| o.as_deref().map(VarTypes::parse).transpose();
        let targets = match (&self.targets, &self.targets_file) {
            (Some(t), _) => Some(Targets::parse(t)?),
            (_, Some(f)) => Some(Targets::read_file(f)?),
            _ => None,
        };
        let targets = match (targets, &self.targets_overlap) {
            (Some(mut t), Some(o)) => {
                t.overlap = mmvt::view::Overlap::parse(o)?;
                Some(t)
            }
            (None, Some(o)) => {
                // checked as bcftools checks it, then unused
                mmvt::view::Overlap::parse(o)?;
                None
            }
            (t, None) => t,
        };
        let o = ViewOpts {
            samples,
            force_samples: self.force_samples,
            no_update: self.no_update,
            trim_alt_alleles: self.trim_alt_alleles,
            trim_unseen_allele: self.trim_unseen_allele,
            drop_genotypes: self.drop_genotypes,
            include_types: types(&self.types)?,
            exclude_types: types(&self.exclude_types)?,
            min_alleles: num(&self.min_alleles, "min-alleles")?,
            max_alleles: num(&self.max_alleles, "max-alleles")?,
            min_ac: ac(&self.min_ac, "min-ac")?,
            max_ac: ac(&self.max_ac, "max-ac")?,
            min_af: af(&self.min_af, "min-af")?,
            max_af: af(&self.max_af, "max-af")?,
            known: self.known,
            novel: self.novel,
            phased: keep(self.phased, self.exclude_phased),
            private: keep(self.private, self.exclude_private),
            uncalled: keep(self.uncalled, self.exclude_uncalled),
            genotype: self.genotype.as_deref().map(GtSelect::parse).transpose()?,
            apply_filters: self.apply_filters.clone(),
            include_expr: self.include.clone(),
            exclude_expr: self.exclude.clone(),
            targets,
            ..ViewOpts::default()
        };
        // -I or --force-samples alone change nothing: a plain conversion
        if o.is_plain() {
            return Ok(None);
        }
        Ok(Some(o))
    }
}
