# CLI Reference & Outputs

## Command-Line Options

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
| `--json` | | Print machine-readable JSON summary to stdout |
| `--quiet` | `-q` | Suppress terminal summary table |

## Output File Schemas

### `<prefix>.summary.csv`
Exact 18-column `hap.py` summary table (`Type`, `Filter`, `TRUTH.TOTAL`, `TRUTH.TP`, `TRUTH.FN`, `QUERY.TOTAL`, `QUERY.FP`, `QUERY.UNK`, `FP.gt`, `FP.al`, `METRIC.Recall`, `METRIC.Precision`, `METRIC.Frac_NA`, `METRIC.F1_Score`, `TRUTH.TOTAL.TiTv_ratio`, `QUERY.TOTAL.TiTv_ratio`, `TRUTH.TOTAL.het_hom_ratio`, `QUERY.TOTAL.het_hom_ratio`). Directly parsed by MultiQC's `hap.py` module.

### `<prefix>.extended.csv`
Exact 65-column stratified GA4GH metrics table with `Subset.Size` and `Subset.IS_CONF.Size` for each BED listed in `--stratifications`, plus SNP (`ti`/`tv`) and INDEL (`I`/`D`/`C` length buckets: `1_5`, `6_15`, `16_plus`) subtypes.

### `<prefix>.vcf.gz`
Written when `--write-vcf` is passed. Valid BGZF-compressed VCF with `TRUTH` and `QUERY` sample columns, GA4GH `FORMAT/GT:BD:BK:BI:BVT:BLT` annotations (`BK=gm` TP, `BK=am` `FP.gt`, `BK=lm` `FP.al`), and `INFO/Regions` stratification tags.

### `--json`
Prints structured JSON summary metrics (`SNP`/`INDEL` × `ALL`/`PASS`) to stdout for programmatic CI assertions.
