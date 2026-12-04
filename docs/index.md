# happy-eval

**Fast, dependency-free variant benchmarking in pure Rust.**  
A single static binary drop-in replacement for Illumina `hap.py` + RTG `vcfeval` — zero Python 2, Java, C++, or Conda headaches.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="assets/benchmark-dark.svg" />
  <source media="(prefers-color-scheme: light)" srcset="assets/benchmark-light.svg" />
  <img alt="happy-eval v0.2.3 vs Illumina hap.py 0.3.15 native Linux x86_64 benchmarks" src="assets/benchmark-light.svg" width="100%" />
</picture>

## Key Highlights

- **47×–54× faster, 5×–6× less RAM** than default `hap.py --engine=vcfeval` on native Linux `x86_64` (`1.09 s` / `258 MB` on NA12878 hg19 chr21; `2.61 s` / `326 MB` on hg38 GATK3 + `exons_hg38`).
- **Single static binary:** Zero Python 2, Java heap tuning, or SDF conversion step. Compiles cleanly for Linux `x86_64`/ARM64 (`musl`) and macOS.
- **True haplotype equivalence:** RTG `vcfeval`-style streaming haplotype playback resolves MNVs vs split SNPs, repeat-shifted indels, unphased hets, spanning deletions (`*`), and compound hets.
- **Drop-in GA4GH & MultiQC outputs:** Writes exact 18-column `.summary.csv` (verified with **MultiQC v1.35**), 65-column `.extended.csv` with GIAB/GA4GH stratifications, BGZF `.vcf.gz`, and `--json`.

## Quick Start

```bash
# Install static binary (Linux x86_64/ARM64 & macOS)
curl -LsSf https://raw.githubusercontent.com/thomasvangurp/happy-eval-rs/main/install.sh | sh

# Run a GIAB benchmark
happy-eval \
  --truth HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz \
  --query sample_calls.vcf.gz \
  --bed HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed \
  --ref GRCh38.fa \
  --stratifications v3.3-GRCh38-all-stratifications.tsv \
  --write-vcf \
  -o results_prefix
```

See [Installation](installation.md) for all channels ([GitHub Releases](https://github.com/thomasvangurp/happy-eval-rs/releases/latest), [PyPI](https://pypi.org/project/happy-eval/), [Homebrew](https://github.com/thomasvangurp/homebrew-tap), [GHCR Container](https://github.com/thomasvangurp/happy-eval-rs/pkgs/container/happy-eval), [crates.io](https://crates.io/crates/happy-eval), and [Bioconda PR #72835](https://github.com/bioconda/bioconda-recipes/pull/72835)), or [Migrating from hap.py](migration.md) for Nextflow and MultiQC snippets.
