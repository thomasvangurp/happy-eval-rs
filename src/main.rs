use std::path::PathBuf;

use anyhow::{Context, Result};
use clap::Parser;
use mimalloc::MiMalloc;

#[global_allocator]
static GLOBAL: MiMalloc = MiMalloc;

mod bed;
mod fasta;
mod matcher;
mod output;
mod vcf;

use bed::{BedRegions, StratificationSet};
use fasta::ReferenceFasta;
use matcher::run_benchmark;
use output::{
    build_report, print_summary_table, write_annotated_vcf, write_extended_csv,
    write_sompy_stats_csv, write_summary_csv,
};
use vcf::{RegionFilter, VcfLoadOptions, load_variants};

#[derive(Parser, Debug)]
#[command(
    name = "happy-eval",
    version,
    about = "Fast, dependency-free Rust variant benchmarking (hap.py + rtg vcfeval compatible)",
    after_help = "Built with the native Rust genomics engine powering bit-exact GATK 4.5 acceleration."
)]
struct Cli {
    /// Truth / baseline VCF (.vcf or .vcf.gz).
    #[arg(long, short = 'b', visible_alias = "truth-vcf")]
    truth: PathBuf,

    /// Query / candidate call VCF (.vcf or .vcf.gz).
    #[arg(long, short = 'c', visible_alias = "query-vcf")]
    query: PathBuf,

    /// Reference genome FASTA (.fa / .fasta; automatically uses .fai index if present).
    #[arg(long = "ref", short = 'r', visible_aliases = ["reference", "reference-fasta"])]
    ref_fasta: PathBuf,

    /// High-confidence regions BED (.bed or .bed.gz). Variants outside are marked UNK.
    #[arg(long, short = 'f', visible_aliases = ["false-positives", "conf-bed"])]
    bed: Option<PathBuf>,

    /// Optional target regions BED (.bed or .bed.gz) to restrict input truth and query variants.
    #[arg(long, short = 'R', visible_aliases = ["targets", "target-bed"])]
    regions: Option<PathBuf>,

    /// Optional genomic location(s) (e.g. chr20 or chr20:1000000-2000000). Repeatable or comma-separated.
    #[arg(long, short = 'l', visible_alias = "location", value_delimiter = ',')]
    region: Vec<String>,

    /// Optional GIAB/GA4GH stratification TSV (name<TAB>bed_path).
    #[arg(long, visible_alias = "stratification")]
    stratifications: Option<PathBuf>,

    /// Output file prefix. Writes <prefix>.summary.csv and <prefix>.extended.csv.
    #[arg(long, short = 'o')]
    output_prefix: Option<PathBuf>,

    /// Evaluate only PASS (or '.') query records.
    #[arg(long)]
    pass_only: bool,

    /// Include filtered (non-PASS) records from the truth VCF.
    #[arg(long)]
    use_filtered_truth: bool,

    /// Decompose compound-heterozygous truth records at distinct primitive loci (like hap.py --preprocess-truth).
    #[arg(long)]
    preprocess_truth: bool,

    /// Match alleles ignoring genotype/ploidy (somatic evaluation, like rtg vcfeval --squash-ploidy and som.py).
    /// Also accepts somatic VCFs without a FORMAT/GT field (e.g. Strelka2) and writes <prefix>.stats.csv when -o is set.
    #[arg(long)]
    squash_ploidy: bool,

    /// Also write som.py / MultiQC-compatible <prefix>.stats.csv (automatically enabled by --squash-ploidy).
    #[arg(long)]
    sompy_stats: bool,

    /// Optional sample name to extract from a multi-sample truth VCF (default: first sample).
    #[arg(long)]
    truth_sample: Option<String>,

    /// Optional sample name to extract from a multi-sample query VCF (default: first sample).
    #[arg(long)]
    query_sample: Option<String>,

    /// Number of worker threads (default: all available logical cores).
    #[arg(long, short = 't')]
    threads: Option<usize>,

    /// Maximum active RTG haplotype paths before falling back to local cluster matching.
    #[arg(long, default_value_t = 10_000)]
    max_states: usize,

    /// Also write a BGZF-compressed GA4GH annotated VCF (<prefix>.vcf.gz).
    #[arg(long)]
    write_vcf: bool,

    /// Print JSON benchmarking report to stdout instead of a formatted table.
    #[arg(long)]
    json: bool,

    /// Suppress stdout summary table.
    #[arg(long, short = 'q')]
    quiet: bool,
}

fn run() -> Result<()> {
    let cli = Cli::parse();

    if let Some(threads) = cli.threads {
        rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build_global()
            .context("configuring thread pool")?;
    }

    let region_filters: Option<Vec<RegionFilter>> = if cli.region.is_empty() {
        None
    } else {
        let parsed: Result<Vec<RegionFilter>> = cli
            .region
            .iter()
            .map(|spec| RegionFilter::parse(spec))
            .collect();
        Some(parsed?)
    };

    let target_bed = cli
        .regions
        .as_deref()
        .map(BedRegions::from_bed)
        .transpose()?;
    let conf_bed = cli.bed.as_deref().map(BedRegions::from_bed).transpose()?;
    let stratifications = cli
        .stratifications
        .as_deref()
        .map(StratificationSet::from_tsv)
        .transpose()?;

    let reference = ReferenceFasta::open(&cli.ref_fasta)?;

    let truth_opts = VcfLoadOptions {
        regions: region_filters.as_deref(),
        target_bed: target_bed.as_ref(),
        sample_name: cli.truth_sample.as_deref(),
        sample_index: 0,
        pass_only: !cli.use_filtered_truth,
        allow_missing_gt: cli.squash_ploidy,
    };
    let query_opts = VcfLoadOptions {
        regions: region_filters.as_deref(),
        target_bed: target_bed.as_ref(),
        sample_name: cli.query_sample.as_deref(),
        sample_index: 0,
        pass_only: cli.pass_only,
        allow_missing_gt: cli.squash_ploidy,
    };

    // Load truth and query VCFs concurrently.
    let (truth_res, query_res) = rayon::join(
        || load_variants(&cli.truth, &truth_opts),
        || load_variants(&cli.query, &query_opts),
    );
    let truth = truth_res?;
    let truth = if cli.preprocess_truth {
        matcher::decompose_query_variants(truth)
    } else {
        truth
    };
    let query = query_res?;

    // Expand CONF with padded spans of overlapping truth variants (matching hap.py gvcf2bed).
    let conf_bed = conf_bed.map(|bed| bed.expand_for_truth(&truth));

    let result = run_benchmark(
        truth,
        query,
        &reference,
        conf_bed.as_ref(),
        cli.pass_only,
        cli.max_states,
        cli.squash_ploidy,
    )?;

    let report = build_report(
        &result,
        &reference,
        conf_bed.as_ref(),
        stratifications.as_ref(),
    );

    if let Some(prefix) = &cli.output_prefix {
        let prefix_str = prefix.to_string_lossy();
        let summary_path = PathBuf::from(format!("{prefix_str}.summary.csv"));
        let extended_path = PathBuf::from(format!("{prefix_str}.extended.csv"));
        write_summary_csv(&summary_path, &report.summary)?;
        write_extended_csv(&extended_path, &report.extended)?;

        if cli.squash_ploidy || cli.sompy_stats {
            let stats_path = PathBuf::from(format!("{prefix_str}.stats.csv"));
            let cmd_line = std::env::args().collect::<Vec<_>>().join(" ");
            write_sompy_stats_csv(
                &stats_path,
                &result,
                &reference,
                conf_bed.as_ref(),
                &cmd_line,
            )?;
        }

        if cli.write_vcf {
            let vcf_path = PathBuf::from(format!("{prefix_str}.vcf.gz"));
            write_annotated_vcf(&vcf_path, &result, &reference, stratifications.as_ref())?;
        }
    }

    if cli.json {
        println!("{}", serde_json::to_string_pretty(&report.summary)?);
    } else if !cli.quiet {
        print_summary_table(&report.summary);
    }

    Ok(())
}

fn main() {
    if let Err(err) = run() {
        eprintln!("happy-eval: {err:#}");
        std::process::exit(1);
    }
}
