# Third-party notices

## RTG Tools (`vcfeval`)
The haplotype playback and path-selection algorithm in `src/matcher.rs` was
developed with reference to RTG `vcfeval`. The files under
`tests/fixtures/rtg_vcfeval/resources/` are a minimal subset of RTG `vcfeval`'s
test resources.

RTG Tools is copyright Real Time Genomics Ltd and is distributed under the BSD
2-Clause license reproduced in [`LICENSE-RTG.txt`](LICENSE-RTG.txt).

## Illumina `hap.py` (GA4GH Benchmarking Tools)
GA4GH benchmarking output schemas (`.summary.csv` and `.extended.csv`) follow
the GA4GH Benchmarking Team specification and `hap.py`. The reference test
fixtures under `tests/fixtures/happy/` are adapted from the official `hap.py`
test suite.

`hap.py` is copyright Illumina, Inc. and is distributed under the Simplified BSD
license reproduced in [`LICENSE-HAPPY.txt`](LICENSE-HAPPY.txt).
