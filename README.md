<div align="center">

# 🧬 happy-eval

**Blazing-fast, dependency-free variant benchmarking in pure Rust.**  
A single static binary drop-in replacement for `hap.py` + `rtg vcfeval` — zero Python 2, Java, C++, or Conda headaches.

[![CI](https://img.shields.io/github/actions/workflow/status/thomasvangurp/happy-eval-rs/ci.yml?branch=main&style=flat-square&logo=githubactions&logoColor=white&label=CI)](https://github.com/thomasvangurp/happy-eval-rs/actions/workflows/ci.yml)
[![Release](https://img.shields.io/github/v/release/thomasvangurp/happy-eval-rs?style=flat-square&logo=github&color=ea580c)](https://github.com/thomasvangurp/happy-eval-rs/releases/latest)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue?style=flat-square)](LICENSE)
[![MultiQC](https://img.shields.io/badge/MultiQC_v1.35-verified-10b981?style=flat-square)](https://multiqc.info/docs/modules/happy/)
[![Bioconda](https://img.shields.io/badge/Bioconda-PR_%2372835-44a833?style=flat-square&logo=anaconda&logoColor=white)](https://github.com/bioconda/bioconda-recipes/pull/72835)

[Quick Install](#-quick-install) · [Benchmarks](#-benchmarks--exact-parity) · [Usage](#-drop-in-usage) · [Outputs](#-ga4gh--multiqc-outputs) · [CLI Reference](#-cli-reference)

<br/>

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="assets/benchmark-dark.svg" />
  <source media="(prefers-color-scheme: light)" srcset="assets/benchmark-light.svg" />
  <img alt="happy-eval v0.2.3 vs Illumina hap.py 0.3.15 native Linux x86_64 benchmarks" src="assets/benchmark-light.svg" width="100%" />
</picture>

</div>

---

## ⚡ Quick Install

```bash
# Pre-built static binary (Linux x86_64/ARM64 musl & macOS Apple Silicon/Intel)
curl -LsSf https://raw.githubusercontent.com/thomasvangurp/happy-eval-rs/main/install.sh | sh

# Or build from source with Cargo (Rust 1.85+)
cargo install --git https://github.com/thomasvangurp/happy-eval-rs
```

> **Bioconda / BioContainers:** Recipe PR [`bioconda/bioconda-recipes#72835`](https://github.com/bioconda/bioconda-recipes/pull/72835) is green on all 4 platforms and awaiting merge.

---

## ✨ Why `happy-eval`?

| | |
|---|---|
| 🚀 **47×–54× Faster, 5×–6× Less RAM** | Finishes full human chr21 benchmarks in **1.09 s** (`258 MB` RAM) on Linux `x86_64` — no SDF conversion or JVM startup. |
| 📦 **Zero Runtime Dependencies** | Single static binary (no Python 2, Java, Boost, CMake, or Docker required). Runs identically on Linux musl, Graviton/ARM64, and macOS. |
| 🧬 **True Haplotype Equivalence** | RTG `vcfeval`-style streaming haplotype playback handles MNVs vs split SNPs, repeat-shifted indels, unphased hets, spanning deletions (`*`), and compound hets. |
| 📊 **Drop-In GA4GH & MultiQC** | Writes exact 18-col `.summary.csv` (verified out-of-the-box with **MultiQC v1.35**), 65-col `.extended.csv` with GIAB stratifications, BGZF `.vcf.gz`, and `--json`. |

---

## 🚀 Benchmarks & Exact Parity

Measured apples-to-apples on **native Linux `x86_64`** (`AMD EPYC 7763`, 4 vCPUs, `ubuntu-latest`, [reproducible GitHub Actions run](https://github.com/thomasvangurp/happy-eval-rs/actions/runs/47388856327)) against `hap.py 0.3.15` (`--engine=vcfeval`) on the official Platinum Genomes NA12878 chr21 datasets (`ALL` + `PASS`, `CONF` BED):

| Benchmark (chr21, Linux `x86_64`, 4 threads) | `hap.py` default | `hap.py` warm SDF (`--no-roc`) | `happy-eval v0.2.3` | Speedup (default / warm) | Peak RAM |
|---|---:|---:|---:|---:|---:|
| **NA12878 hg19** *(65k / 102k)* | 51.40 s | 23.88 s | **1.09 s** *(1.35 s w/ VCF)* | **47.3× / 22.0×** | 1,620 MB → **258 MB** |
| **NA12878 hg38 GATK3** *(+ `exons`)* | 142.13 s | 51.06 s | **2.61 s** *(2.82 s w/ VCF)* | **54.5× / 19.6×** | 1,605 MB → **326 MB** |

*(Native Apple Silicon: **0.21 s** on hg19 chr21 and **0.76 s** on hg38 GATK3 + exons.)*

> [!TIP]
> **Validated down to the single base pair:** While auditing `exons_hg38` `IS_CONF.Size` against `hap.py`, we uncovered and submitted a fix for an interval-merge bug in upstream `hap.py` (`gvcf2bed.cpp:379`, [Illumina/hap.py#205](https://github.com/Illumina/hap.py/issues/205) / [PR #206](https://github.com/Illumina/hap.py/pull/206)). See [`docs/HAPPY_COMPATIBILITY.md`](docs/HAPPY_COMPATIBILITY.md).

<details>
<summary><b>🔬 Concordance details & 31 automated reference tests</b></summary>

- **NA12878 hg19 (`expected.vcfeval.summary.csv`)**: exact match on `SNP PASS` `TRUTH.TOTAL` (`52,494`), `TRUTH.TP` (`46,955`), `TRUTH.FN` (`5,539`), `QUERY.TOTAL` (`48,078`), `METRIC.Recall` (`0.894483`), and `SNP F1` `0.94343` vs `0.94345`.
- **`cargo test --locked --release`** runs **31 automated tests** in `<0.05 s`, covering:
  - RTG `vcfeval` GA4GH haplotype-playback fixtures (`vcfeval_ga4gh`, `vcfeval_ga4gh2`)
  - Five official Illumina `hap.py` reference suites (`fp_region_accuracy`, `per_sample_ft`, `haploid`, `numeric_chrs`, `leftshifting_example`)
  - Intra-contig parallel chunk parity, fused `ALL`+`PASS` evaluation, and `CONF` boundary insertions

</details>

---

## 🧬 Drop-In Usage

Migrating from `hap.py` in CI/CD, Nextflow, or Snakemake takes seconds:

```bash
happy-eval \
  --truth HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz \
  --query sample_calls.vcf.gz \
  --bed HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed \
  --ref GRCh38.fa \
  --stratifications v3.3-GRCh38-all-stratifications.tsv \
  --write-vcf \
  -o results_prefix
```

### 📊 GA4GH & MultiQC Outputs

- 📄 **`<prefix>.summary.csv`** — Exact 18-column `hap.py` summary (`TRUTH.*`, `QUERY.*`, `FP.gt`, `FP.al`, `Recall`, `Precision`, `Frac_NA`, `F1`, `Ti/Tv`, `Het/Hom`). Auto-detected by **MultiQC v1.35**'s built-in `hap.py` module with zero config.
- 📈 **`<prefix>.extended.csv`** — Exact 65-column stratified metrics (`Subset.Size`, `Subset.IS_CONF.Size`) across SNP (`ti`/`tv`) and INDEL (`I`/`D`/`C` length buckets) subtypes.
- 🗜️ **`<prefix>.vcf.gz`** *(with `--write-vcf`)* — Valid BGZF-compressed GA4GH annotated VCF (`TRUTH` & `QUERY` samples, `FORMAT/GT:BD:BK:BI:BVT:BLT`, `INFO/Regions`).
- 🤖 **`--json`** — Machine-readable JSON summary on stdout for CI gates.

---

## 🦀 Built on Standard Rust Crates

- **Bioinformatics I/O:** [`noodles`](https://github.com/zaeleus/noodles) (`fasta` + `.fai`, `vcf`, `bed`, `bgzf`, `core` regions) & [`rust-lapper`](https://github.com/sstadick/rust-lapper) interval trees.
- **Whole-Genome Scaling:** `.fai`-indexed on-demand contig loading (never loads all 3.1 GB of GRCh38 into RAM), concurrent VCF parsing, per-contig + safe-gap (≥2 kb) Rayon parallelism, fused `ALL`+`PASS` matching, and `mimalloc` for lock-free static `musl` scaling.
- **Full GA4GH Classification:** Record-level `FILTER` + per-sample `FORMAT/FT`, squash-ploidy matching (`BK=am` → `FP.gt`), and local overlap matching (`BK=lm` → `FP.al`).

---

## 📖 CLI Reference

<details>
<summary><b>Show all CLI flags & hap.py-compatible aliases</b></summary>

<br/>

| Flag | Alias(es) | Description |
|---|---|---|
| `--truth <VCF>` | `-b`, `--truth-vcf` | Truth / baseline VCF (`.vcf` or `.vcf.gz`) |
| `--query <VCF>` | `-c`, `--query-vcf` | Query / candidate VCF (`.vcf` or `.vcf.gz`) |
| `--ref <FASTA>` | `-r`, `--reference` | Reference FASTA (uses `.fai` index automatically if present) |
| `--bed <BED>` | `-f`, `--false-positives` | High-confidence BED (`CONF` / `UNK` / `Frac_NA`) |
| `--regions <BED>` | `-R`, `--targets` | Restrict input truth & query variants to target BED |
| `--region <LOC>` | `-l`, `--location` | Restrict to `chr` or `chr:start-end` (repeatable or comma-separated) |
| `--stratifications <TSV>` | `--stratification` | GIAB/GA4GH stratification TSV (`name\tbed_path`) |
| `-o <PREFIX>` | `--output-prefix` | Output prefix for `.summary.csv`, `.extended.csv`, `.vcf.gz` |
| `--pass-only` | | Evaluate only `PASS`/`.` query calls |
| `--preprocess-truth` | | Decompose compound-het truth variants at distinct primitive loci |
| `--use-filtered-truth` | | Include non-PASS truth records |
| `--truth-sample <NAME>` | | Sample name to select from a multi-sample truth VCF |
| `--query-sample <NAME>` | | Sample name to select from a multi-sample query VCF |
| `--write-vcf` | | Write BGZF-compressed GA4GH annotated `<prefix>.vcf.gz` |
| `--threads <N>` | `-t` | Worker threads (default: all logical cores) |
| `--json` | | Print JSON summary to stdout |

</details>

---

## 🧪 Development & License

```bash
cargo test --locked --release
cargo clippy --locked --all-targets -- -D warnings
```

Released under the [MIT License](LICENSE). Included RTG `vcfeval` and Illumina `hap.py` test fixtures retain their original BSD licenses ([`LICENSE-RTG.txt`](LICENSE-RTG.txt), [`LICENSE-HAPPY.txt`](LICENSE-HAPPY.txt), [`THIRD_PARTY_NOTICES.md`](THIRD_PARTY_NOTICES.md)).

> [!NOTE]
> **About the Engine** — `happy-eval` was built to validate our native Rust & SIMD acceleration engine for **GATK 4.5 Germline (`HaplotypeCaller` + `GenotypeGVCFs`)**. If your lab runs GATK at scale and wants 10×–20× faster per-core runtimes with **100% bit-identical VCFs** (zero CLIA/CAP re-validation), [open an issue](https://github.com/thomasvangurp/happy-eval-rs/issues) or reach out via GitHub.
