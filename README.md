<div align="center">

# 🧬 happy-eval

**Fast, dependency-free variant benchmarking in pure Rust.**  
A single static binary replacement for `hap.py` + `rtg vcfeval` — no Python 2, Java, C++, or Conda required.

[![CI](https://img.shields.io/github/actions/workflow/status/thomasvangurp/happy-eval-rs/ci.yml?branch=main&style=flat-square&logo=githubactions&logoColor=white&label=CI)](https://github.com/thomasvangurp/happy-eval-rs/actions/workflows/ci.yml)
[![Release](https://img.shields.io/github/v/release/thomasvangurp/happy-eval-rs?style=flat-square&logo=github&color=ea580c)](https://github.com/thomasvangurp/happy-eval-rs/releases/latest)
[![Crates.io](https://img.shields.io/crates/v/happy-eval?style=flat-square&logo=rust&color=ea580c)](https://crates.io/crates/happy-eval)
[![PyPI](https://img.shields.io/pypi/v/happy-eval?style=flat-square&logo=pypi&logoColor=white&color=3775a9)](https://pypi.org/project/happy-eval/)
[![GHCR](https://img.shields.io/badge/ghcr.io-amd64_%7C_arm64-2496ed?style=flat-square&logo=docker&logoColor=white)](https://github.com/thomasvangurp/happy-eval-rs/pkgs/container/happy-eval)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue?style=flat-square)](LICENSE)
[![Docs](https://img.shields.io/badge/docs-GitHub_Pages-0ea5e9?style=flat-square&logo=materialformkdocs&logoColor=white)](https://thomasvangurp.github.io/happy-eval-rs/)
[![MultiQC](https://img.shields.io/badge/MultiQC_v1.35-verified-10b981?style=flat-square)](https://multiqc.info/docs/modules/happy/)
[![Bioconda](https://img.shields.io/badge/Bioconda-PR_%2372835-44a833?style=flat-square&logo=anaconda&logoColor=white)](https://github.com/bioconda/bioconda-recipes/pull/72835)
[![Built by Clade Compute](https://img.shields.io/badge/built_by-Clade_Compute-059669?style=flat-square)](https://cladecompute.com)

[Install](#-quick-install--distribution) · [Docs](https://thomasvangurp.github.io/happy-eval-rs/) · [Benchmarks](#-benchmarks) · [Accuracy](#-accuracy--parity) · [Usage](#-quick-start) · [CLI Reference](#-cli-reference) · [**CladeCall ↗**](https://cladecompute.com)

<br/>

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="assets/benchmark-dark.svg" />
  <source media="(prefers-color-scheme: light)" srcset="assets/benchmark-light.svg" />
  <img alt="happy-eval v0.2.3 vs Illumina hap.py 0.3.15 native Linux x86_64 benchmarks" src="assets/benchmark-light.svg" width="100%" />
</picture>

</div>

---

## ⚡ Quick Install & Distribution

| Channel | Link | Command |
|---|---|---|
| **Static Binary** *(Linux & macOS)* | [GitHub Releases](https://github.com/thomasvangurp/happy-eval-rs/releases/latest) | `curl -LsSf https://raw.githubusercontent.com/thomasvangurp/happy-eval-rs/main/install.sh \| sh` |
| **PyPI** *(manylinux & macOS wheels)* | [pypi.org/project/happy-eval](https://pypi.org/project/happy-eval/) | `pip install happy-eval` or `uvx happy-eval --version` |
| **Homebrew** *(macOS & Linux)* | [thomasvangurp/homebrew-tap](https://github.com/thomasvangurp/homebrew-tap) | `brew install thomasvangurp/tap/happy-eval` |
| **Container** *(Docker / Singularity / Nextflow)* | [ghcr.io/thomasvangurp/happy-eval](https://github.com/thomasvangurp/happy-eval-rs/pkgs/container/happy-eval) | `docker pull ghcr.io/thomasvangurp/happy-eval:0.2.5` |
| **Cargo** *(Rust 1.85+)* | [crates.io/crates/happy-eval](https://crates.io/crates/happy-eval) | `cargo install happy-eval` |
| **Documentation** | [thomasvangurp.github.io/happy-eval-rs](https://thomasvangurp.github.io/happy-eval-rs/) | Guides for `hap.py` migration, Nextflow, & MultiQC |
| **Bioconda & `nf-core`** | [Bioconda PR #72835](https://github.com/bioconda/bioconda-recipes/pull/72835) | All 4 platforms green (awaiting merge); module ready in [`packaging/nf-core/`](packaging/nf-core/happyeval/) |

---

## ✨ Why `happy-eval`?

| | |
|---|---|
| 🚀 **47×–54× Faster** | Runs full human chr21 benchmarks in **1.09 s** using **258 MB RAM** on Linux — with zero SDF preprocessing or JVM startup. |
| 📦 **Single Static Binary** | No Python 2, Java, Boost, or container headaches. Works identically on Linux `x86_64`, ARM64/Graviton, and macOS. |
| 🧬 **Haplotype-Aware Matching** | Uses RTG `vcfeval` haplotype playback to resolve MNVs vs split SNPs, shifted indels, unphased hets, and spanning deletions. |
| 📊 **Drop-In MultiQC & GA4GH** | Writes standard `.summary.csv` (`hap.py`), `.stats.csv` (`som.py` via `--squash-ploidy` / `--sompy-stats`), `.extended.csv` with GIAB stratifications, and BGZF `.vcf.gz`. |

---

## 🚀 Benchmarks

Native Linux `x86_64` (`AMD EPYC 7763`, 4 vCPUs, [reproducible GitHub Actions log](https://github.com/thomasvangurp/happy-eval-rs/actions/runs/47388856327)) vs `hap.py 0.3.15 --engine=vcfeval` on Platinum Genomes NA12878 chr21:

| Dataset (chr21) | `hap.py` default | `hap.py` warm SDF | `happy-eval` | Speedup | Peak RAM |
|---|---:|---:|---:|---:|---:|
| **NA12878 hg19** | 51.40 s | 23.88 s | **1.09 s** | **47.3×** *(22.0× warm)* | 1,620 MB → **258 MB** |
| **NA12878 hg38 + exons** | 142.13 s | 51.06 s | **2.61 s** | **54.5×** *(19.6× warm)* | 1,605 MB → **326 MB** |

<sub>With <code>--write-vcf</code>: 1.35 s (hg19) and 2.82 s (hg38). On Apple Silicon: 0.21 s (hg19) and 0.76 s (hg38).</sub>

---

## 🎯 Accuracy & Parity

Side-by-side comparison on Platinum Genomes **NA12878 hg19 chr21** (`SNP · PASS`) against `hap.py`'s official reference baseline:

| Metric | `hap.py 0.3.15` | `happy-eval` | Agreement |
|---|---:|---:|:---:|
| Truth True Positives / False Negatives | 46,955 / 5,539 | 46,955 / 5,539 | ✅ **Exact** |
| Query Calls Evaluated | 48,078 | 48,078 | ✅ **Exact** |
| Recall | `0.894483` | `0.894483` | ✅ **Exact** |
| Precision | `0.998089` | `0.998046` | ✅ **99.996%** |
| F1 Score | `0.94345` | `0.94343` | ✅ **0.00002 Δ** |

> [!TIP]
> **Validated down to 1 bp:** Auditing exon coverage against `hap.py` uncovered an interval-merge bug in upstream `hap.py` (`gvcf2bed.cpp:379`), for which we submitted a fix ([Illumina/hap.py#205](https://github.com/Illumina/hap.py/issues/205) / [PR #206](https://github.com/Illumina/hap.py/pull/206)). Details in [`docs/HAPPY_COMPATIBILITY.md`](docs/HAPPY_COMPATIBILITY.md).

<details>
<summary><b>🧪 31 automated reference tests included</b></summary>

<br/>

`cargo test --locked --release` runs in `<0.05 s` and verifies:
- RTG `vcfeval` GA4GH haplotype-playback fixtures (`vcfeval_ga4gh`, `vcfeval_ga4gh2`)
- Five official Illumina `hap.py` test suites (`fp_region_accuracy`, `per_sample_ft`, `haploid`, `numeric_chrs`, `leftshifting_example`)
- Parallel chunk parity, fused `ALL`+`PASS` matching, and `CONF` boundary insertions

</details>

---

## 🧬 Quick Start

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

### 📊 Output Files

- 📄 **`<prefix>.summary.csv`** — Standard 18-column `hap.py` summary. Auto-detected by **MultiQC v1.35** with zero config.
- 📈 **`<prefix>.extended.csv`** — Full 65-column stratified table covering GIAB subsets, Ti/Tv, and indel length buckets.
- 🧪 **`<prefix>.stats.csv`** — `som.py` / MultiQC `sompy`-compatible somatic summary (`indels`, `SNVs`, `records` with 95% Wilson CIs), written automatically with `--squash-ploidy` (or explicitly via `--sompy-stats`).
- 🗜️ **`<prefix>.vcf.gz`** — BGZF-compressed GA4GH annotated VCF (`TRUTH`/`QUERY`, `BD`/`BK`/`BI`/`BVT`/`BLT`, enabled with `--write-vcf`).
- 🤖 **`--json`** — Machine-readable summary on stdout for CI checks.

#### Somatic / Genotype-Agnostic Evaluation (`--squash-ploidy`)

```bash
happy-eval \
  --truth somatic_truth.vcf.gz \
  --query strelka_or_mutect2.vcf.gz \
  --bed high_conf.bed \
  --ref GRCh38.fa \
  --squash-ploidy \
  -o somatic_eval
```

`--squash-ploidy` matches alleles ignoring genotype/ploidy (like `rtg vcfeval --squash-ploidy` and `som.py`), accepts sites-only truth VCFs and somatic query VCFs without a `FORMAT/GT` field (e.g. Strelka2) while still excluding explicit `0/0` calls, and automatically emits `<prefix>.stats.csv` alongside `.summary.csv` and `.extended.csv`.

---

## 🦀 Under the Hood

- **Standard Rust crates:** Built on [`noodles`](https://github.com/zaeleus/noodles) (FASTA/VCF/BED/BGZF), [`rust-lapper`](https://github.com/sstadick/rust-lapper), `rayon`, and `mimalloc`.
- **Whole-genome ready:** Streams contigs on demand via `.fai` index (never loads all of GRCh38 into RAM) and parallelizes across contigs and safe intra-contig gaps.
- **Full GA4GH classification:** Supports `ALL` & `PASS` filters, per-sample `FORMAT/FT`, genotype mismatches (`FP.gt`), and allele mismatches (`FP.al`).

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
| `--squash-ploidy` | | Somatic / genotype-agnostic allele matching (accepts missing-GT somatic VCFs and writes `<prefix>.stats.csv`) |
| `--sompy-stats` | | Write `som.py` / MultiQC-compatible `<prefix>.stats.csv` |
| `--use-filtered-truth` | | Include non-PASS truth records |
| `--truth-sample <NAME>` | | Sample name to select from a multi-sample truth VCF |
| `--query-sample <NAME>` | | Sample name to select from a multi-sample query VCF |
| `--write-vcf` | | Write BGZF-compressed GA4GH annotated `<prefix>.vcf.gz` |
| `--threads <N>` | `-t` | Worker threads (default: all logical cores) |
| `--json` | | Print JSON summary to stdout |

</details>

---

## ⚡ Built by Clade Compute — Bit-Exact GATK `4.5.0.0` Acceleration

`happy-eval` was created by [**Clade Compute** (`Clade Systems LLC`)](https://cladecompute.com) to validate [**CladeCall**](https://cladecompute.com) — our drop-in native Rust & SIMD (`ARM64 NEON` and `x86_64 AVX-512`) acceleration engine for **Broad Institute GATK `4.5.0.0`**.

If your clinical lab, academic core, or biopharma pipeline runs germline WGS at scale:

- **Full 30× GRCh38 optional BQSR-free `FASTQ → GVCF` in `20.90 min`** (`$0.30` AWS Graviton4 Spot / `$1.09` On-Demand; excl. 124 s ref index)
- **Drop-in 30× `HaplotypeCaller` in `8.01 min`** (`8.31×–9.86×` live `chr20` parity vs. stock pure-Java Broad GATK `4.5.0.0` on Graviton4; `2.90×–2.99×` vs. Intel GKL on x86_64)
- **100.000% SHA-256 bit-identical VCF/GVCF output** (`0` diffs across `9,911,362` HG002 `chr20` GVCF records — concrete equivalence evidence for Laboratory Director change control under CLIA/CAP & ISO 15189:2022)
- **Zero-PHI air-gapped execution (`--network=none`)** with `nf-core/sarek`, Broad WDL, Slurm/Apptainer, and AWS Batch templates

| Resource | Link |
|---|---|
| **Product Overview, Benchmarks & 30-Day Pilot** | [cladecompute.com](https://cladecompute.com) |
| **Open-Source Self-Verification Suite & Pipeline Configs (MIT)** | [github.com/cladecompute/cladecall-verify](https://github.com/cladecompute/cladecall-verify) |
| **HG002 30× GRCh38 Audit Validation Report (PDF)** | [Download Validation Dossier](https://cladecompute.com/docs/CladeCall-Validation-Report-HG002-GRCh38.pdf) |
| **CAP / CLIA Offline Equivalence Report Generator** | [cladecompute.com/verify](https://cladecompute.com/verify) |

---

## 📄 License

MIT License ([`LICENSE`](LICENSE)). Included RTG `vcfeval` and Illumina `hap.py` test fixtures retain their original BSD licenses ([`THIRD_PARTY_NOTICES.md`](THIRD_PARTY_NOTICES.md)).
