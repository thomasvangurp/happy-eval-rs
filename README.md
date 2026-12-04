# happy-eval

**Blazing-fast, dependency-free variant benchmarking in Rust.**  
A single static binary replacement for `hap.py` + `rtg vcfeval` — zero Python 2/3, Java, C++, or Conda headaches.

### Quick Install

```bash
# Pre-built static binaries (Linux x86_64/ARM64 musl & macOS Apple Silicon/Intel)
curl -LsSf https://raw.githubusercontent.com/thomasvangurp/happy-eval-rs/main/install.sh | sh

# Or via Cargo (Rust 1.85+)
cargo install happy-eval
```

*(Bioconda recipe included in [`packaging/bioconda/`](packaging/bioconda/).)*

---

## Benchmarks & Parity

Measured apples-to-apples on **native Linux `x86_64`** (`AMD EPYC 9V74`, 4 vCPUs, `ubuntu-latest`, [reproducible GitHub Actions run](https://github.com/thomasvangurp/happy-eval-rs/actions/runs/47358316763)) on full human **chromosome 21** benchmarks from the official `hap.py` Platinum Genomes NA12878 corpus (`ALL` + `PASS`, `CONF` BED):

| Benchmark (chr21, native Linux `x86_64`, 4 threads) | `hap.py 0.3.15` (`vcfeval`, default) | `hap.py 0.3.15` (`vcfeval`, warm SDF + `--no-roc`) | `happy-eval` (static musl) | Speedup (vs default / warm) | Peak RAM (`hap.py` → `happy-eval`) |
|---|---:|---:|---:|---:|---:|
| **NA12878 hg19** (65k truth / 102k query) | 53.25 s | 24.08 s | **1.24 s** *(1.53 s w/ `--write-vcf`)* | **43.1x / 19.5x** | 1,458 MB → **270 MB** (**5.4x less**) |
| **NA12878 hg38 GATK3** (+ `exons_hg38`) | 150.83 s | 50.12 s | **3.77 s** *(4.05 s w/ `--write-vcf`)* | **40.0x / 13.3x** | 1,604 MB → **352 MB** (**4.6x less**) |

*(Measured on `v0.2.2`; `main` includes fused per-contig `ALL`+`PASS` chunk reuse and `Rc<AlleleEdit>`, bringing native Apple Silicon chr21 timings to **0.21 s** on hg19 and **0.76 s** on hg38 GATK3 + exons.)*

**Concordance on NA12878 hg19 (`expected.vcfeval.summary.csv`)**: exact match on `SNP PASS` `TRUTH.TOTAL` (`52,494`), `TRUTH.TP` (`46,955`), `TRUTH.FN` (`5,539`), `QUERY.TOTAL` (`48,078`), `METRIC.Recall` (`0.894483`), and `SNP F1` `0.94343` vs `0.94345`.

### Reference Test Suite Parity
`cargo test --release` executes **30 automated tests** in `<0.05 s`, including:
- RTG `vcfeval` GA4GH haplotype-playback fixtures (`vcfeval_ga4gh`, `vcfeval_ga4gh2`)
- Five official Illumina `hap.py` reference suites (`fp_region_accuracy`, `per_sample_ft`, `haploid`, `numeric_chrs`, `leftshifting_example`)
- While validating exon `IS_CONF.Size` down to the single base pair, we uncovered and submitted a fix for an interval-merge typo in upstream `hap.py` (`gvcf2bed.cpp:379`, [Illumina/hap.py#205](https://github.com/Illumina/hap.py/issues/205) / [PR #206](https://github.com/Illumina/hap.py/pull/206)). See [`docs/HAPPY_COMPATIBILITY.md`](docs/HAPPY_COMPATIBILITY.md) for details.

---

## Drop-In CLI Usage

Migrating from existing `hap.py` CI/CD or Nextflow/Snakemake scripts takes seconds:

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

### Output Files (Exact GA4GH / MultiQC Schema)
- `<prefix>.summary.csv` — Exact 18-column `hap.py` summary (`Type, Filter, TRUTH.TOTAL, TRUTH.TP, TRUTH.FN, QUERY.TOTAL, QUERY.FP, QUERY.UNK, FP.gt, FP.al, METRIC.Recall, METRIC.Precision, METRIC.Frac_NA, METRIC.F1_Score, Ti/Tv, Het/Hom`).
- `<prefix>.extended.csv` — Exact 65-column MultiQC-compatible table with per-stratification rows (`Subset.Size`, `Subset.IS_CONF.Size`) and SNP (`ti`/`tv`) + INDEL (`I/D/C` length bucket) subtypes.
- `<prefix>.vcf.gz` *(with `--write-vcf`)* — Valid BGZF-compressed GA4GH annotated VCF (`TRUTH` & `QUERY` columns, `FORMAT/GT:BD:BK:BI:BVT:BLT`, `INFO/Regions`).
- `--json` — Machine-readable JSON summary on stdout for CI assertions.

---

## Architecture & Engineering Highlights

- **Pure Rust, zero C/Java/Python dependencies**: Built on standard bioinformatics crates (`noodles` for FASTA/`.fai`, VCF, BED, BGZF, and Core Regions; `rust-lapper` for BED interval trees/coverage/intersection; `csv`; `rayon`; `flate2` with `zlib-rs`). Compiles cleanly to static musl Linux & ARM64/Graviton binaries.
- **RTG `vcfeval` streaming haplotype playback**: Resolves MNVs vs split SNPs, repeat-shifted indels, unphased heterozygote orientation, spanning deletions (`*`), and `hap.py`-style compound-het decomposition.
- **Full `ALL` & `PASS` + `FP.gt` / `FP.al` classification**: Respects both record-level `FILTER` and per-sample `FORMAT/FT`, with squash-ploidy allele matching (`BK=am` → `FP.gt`) and local overlap matching (`BK=lm` → `FP.al`).
- **Low-RAM whole-genome scaling**: Uses `.fai`-indexed on-demand contig loading (never loads all 3.1 GB of GRCh38 into RAM at once), concurrent VCF parsing, per-contig Rayon parallelism, and safe-gap (≥2 kb) intra-contig chunking.

---

## CLI Reference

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

---

## Development

```bash
cargo test --locked --release
cargo clippy --locked --all-targets -- -D warnings
```

## License

`happy-eval` is released under the [MIT License](LICENSE).  
Included RTG `vcfeval` and Illumina `hap.py` test fixtures retain their original BSD licenses; see [`LICENSE-RTG.txt`](LICENSE-RTG.txt), [`LICENSE-HAPPY.txt`](LICENSE-HAPPY.txt), and [`THIRD_PARTY_NOTICES.md`](THIRD_PARTY_NOTICES.md).

---

### About the Engine

`happy-eval` was built to validate our native Rust & SIMD acceleration engine for **GATK 4.5 Germline (`HaplotypeCaller` + `GenotypeGVCFs`)**. If your lab runs GATK at scale and wants 10x–20x faster per-core runtimes with **100% bit-identical VCFs** (zero CLIA/CAP re-validation), reach out or open a discussion.
