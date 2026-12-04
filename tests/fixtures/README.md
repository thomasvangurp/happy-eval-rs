# Regression fixtures

- `rtg_vcfeval/` contains minimal inputs and expected GA4GH annotations used by
  the RTG-compatibility tests in `src/matcher.rs`. They are adapted from RTG
  Tools (`src/test/resources/com/rtg/variant/bayes/multisample/multithread/`)
  and are covered by the BSD 2-Clause license in `../../LICENSE-RTG.txt`.
- `happy/` contains five self-contained test suites adapted from Illumina
  `hap.py` (`fp_region_accuracy`, `per_sample_ft`, `haploid`, `numeric_chrs`,
  and `leftshifting_example`), executed by `tests/happy_reference_suite.rs`,
  and covered by the Simplified BSD license in `../../LICENSE-HAPPY.txt`.
