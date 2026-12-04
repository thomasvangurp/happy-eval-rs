# Benchmarks & Exact Parity

## Native Linux `x86_64` Benchmarks

Measured apples-to-apples on **native Linux `x86_64`** (`AMD EPYC 7763`, 4 vCPUs, `ubuntu-latest`, [reproducible GitHub Actions run #47388856327](https://github.com/thomasvangurp/happy-eval-rs/actions/runs/47388856327)) comparing `happy-eval v0.2.3` (static `musl`) against `hap.py 0.3.15` (`--engine=vcfeval`) on the official Platinum Genomes NA12878 chromosome 21 corpus (`ALL` + `PASS`, `CONF` BED):

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="../assets/benchmark-dark.svg" />
  <source media="(prefers-color-scheme: light)" srcset="../assets/benchmark-light.svg" />
  <img alt="happy-eval v0.2.3 vs Illumina hap.py 0.3.15 native Linux x86_64 benchmarks" src="../assets/benchmark-light.svg" width="100%" />
</picture>

| Dataset (chr21) | `hap.py` default | `hap.py` warm SDF (`--no-roc`) | `happy-eval v0.2.3` | Speedup (default / warm) | Peak RAM |
|---|---:|---:|---:|---:|---:|
| **NA12878 hg19** *(65k truth / 102k query)* | 51.40 s | 23.88 s | **1.09 s** *(1.35 s w/ `--write-vcf`)* | **47.3× / 22.0×** | 1,620 MB → **258 MB** |
| **NA12878 hg38 GATK3 + `exons_hg38`** *(60k / 85k)* | 142.13 s | 51.06 s | **2.61 s** *(2.82 s w/ `--write-vcf`)* | **54.5× / 19.6×** | 1,605 MB → **326 MB** |

On native Apple Silicon (`M-series`), `happy-eval v0.2.3` completes hg19 chr21 in **0.21 s** and hg38 GATK3 + exons in **0.76 s**.

## Concordance vs `hap.py 0.3.15`

Side-by-side comparison on **NA12878 hg19 chr21 (`SNP · PASS`)** against `hap.py`'s official reference baseline (`expected.vcfeval.summary.csv`):

| Metric | `hap.py 0.3.15` | `happy-eval` | Agreement |
|---|---:|---:|:---:|
| Truth True Positives / False Negatives | 46,955 / 5,539 | 46,955 / 5,539 | Exact |
| Query Calls Evaluated | 48,078 | 48,078 | Exact |
| Recall | `0.894483` | `0.894483` | Exact |
| Precision | `0.998089` | `0.998046` | 99.996% |
| F1 Score | `0.94345` | `0.94343` | 0.00002 Δ |

## Automated Reference Test Suite

`cargo test --locked --release` runs **31 automated tests** in `<0.05 s`, covering:

- RTG `vcfeval` GA4GH haplotype-playback fixtures (`vcfeval_ga4gh`, `vcfeval_ga4gh2`)
- Five official Illumina `hap.py` reference suites (`fp_region_accuracy`, `per_sample_ft`, `haploid`, `numeric_chrs`, `leftshifting_example`)
- Parallel intra-contig chunk parity, fused `ALL`+`PASS` matching, and `CONF` boundary insertion padding

While validating `exons_hg38` `IS_CONF.Size` down to 1 bp, we also discovered an interval-merge bug in upstream `hap.py` (`gvcf2bed.cpp:379`, [Illumina/hap.py#205](https://github.com/Illumina/hap.py/issues/205) / [PR #206](https://github.com/Illumina/hap.py/pull/206)). See [Compatibility Notes](HAPPY_COMPATIBILITY.md) for the full technical analysis.
