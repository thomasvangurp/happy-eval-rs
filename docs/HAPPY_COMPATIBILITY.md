# `hap.py` & `rtg vcfeval` Compatibility Notes

`happy-eval` implements the GA4GH Benchmarking Team specification, RTG `vcfeval`
streaming haplotype playback, and `hap.py`'s `.summary.csv`, `.extended.csv`,
and annotated VCF conventions. It is validated against RTG's GA4GH fixtures and
five official `hap.py` reference test suites (`fp_region_accuracy`,
`per_sample_ft`, `haploid`, `numeric_chrs`, and `leftshifting_example`).

This document records two verified, intentional deviations from upstream
`hap.py` where `happy-eval` fixes a bug or overcount in `hap.py`.

---

## 1. Adjacent Pure Insertions at `CONF` Boundaries (`gvcf2bed.cpp:379` bug in `hap.py`)

When `--adjust-conf-regions` (the default in `hap.py`) expands `CONF` regions to
pad truth insertions (`CONF_VARS`), upstream `hap.py`'s `gvcf2bed` merges
overlapping padded truth intervals in
[`src/c++/main/gvcf2bed.cpp#L374-L384`](https://github.com/Illumina/hap.py/blob/84011695b2ff2406c16a335106db6831fb67fdfe/src/c%2B%2B/main/gvcf2bed.cpp#L374-L384):

```cpp
if( current_interval.chr == vchr &&
    refstart <= current_interval.end &&
    refend >= current_interval.start)
{
    current_interval.start = std::min(refstart, current_interval.start);
    current_interval.end = std::max(refstart, current_interval.end); // typo: should be refend
```

Because line 379 computes `std::max(refstart, current_interval.end)` instead of
`std::max(refend, current_interval.end)`, whenever two padded truth intervals
overlap (for example, two adjacent insertions 1 bp apart at the right edge of a
`CONF` BED block), the second interval's `refend` is silently discarded.

### Concrete Example in `hap.py`'s Own Test Corpus
In `hap.py`'s bundled `example/happy/` chr21 hg38 dataset
(`PG_NA12878_hg38-chr21.vcf.gz`, `PG_Conf_hg38-chr21.bed.gz`, `exons_hg38.bed.gz`),
exon `KCNJ6_4` (`chr21:37607375-37625484`) contains two adjacent phased
insertions at the right edge of `CONF` interval `chr21:37607482-37607484`:

- `chr21:37607483` (`T -> TA`, padded 0-based inclusive `[37607482, 37607483]`)
- `chr21:37607484` (`T -> TATATATA`, padded 0-based inclusive `[37607483, 37607484]`)

Due to the typo in `gvcf2bed.cpp:379`, `hap.py` fails to extend the merged
interval to `37607484`, which:
- Under-reports `Subset.IS_CONF.Size` for `exons_KCNJ6_4` (`17,910` instead of
  `17,911`) and `exons` (`596,225` instead of `596,226`).
- Drops truth insertion `chr21:37607484` as `UNK` (`9` truth indels in `KCNJ6_4`
  instead of `10`).

`happy-eval` merges all padded intervals cleanly via `rust_lapper::Lapper::merge_overlaps`,
preserving the exact boundary base and truth variant (`17,911` / `596,226`).
Reported upstream as [Illumina/hap.py#205](https://github.com/Illumina/hap.py/issues/205) with fix PR [Illumina/hap.py#206](https://github.com/Illumina/hap.py/pull/206).

---

## 2. Overlapping BED Records in Stratification `Subset.Size`

In `hap.py`'s `QuantifyRegions.cpp`, `region_sizes` accumulates the raw lengths
of individual BED lines as they are read, whereas `Subset.IS_CONF.Size` computes
the intersection over merged intervals. If a stratification BED contains
overlapping intervals, `hap.py`'s `Subset.Size` double-counts the overlapping
bases.

For example, in `exons_hg38.bed.gz` (2,058 lines on `chr21`, 7 overlapping pairs
totaling 1,206 bp of overlap):
- Raw unmerged line sum (`hap.py` `Subset.Size`): `638,583` bp
- Deduplicated merged genomic span (`happy-eval` `Subset.Size`): `637,377` bp

`happy-eval` always reports the deduplicated merged genomic coverage via
`Lapper::cov()` for both `Subset.Size` and `Subset.IS_CONF.Size`, ensuring
`Subset.IS_CONF.Size <= Subset.Size` is always invariant.
