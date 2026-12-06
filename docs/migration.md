# Migrating from `hap.py` & `rtg vcfeval`

`happy-eval` supports `hap.py`-style flags and aliases so existing CI scripts, Nextflow processes, and Snakemake rules migrate in seconds — with **no `rtg format` SDF preprocessing step**.

## Side-by-Side Flag Mapping

| `hap.py` Flag | `happy-eval` Equivalent | Notes |
|---|---|---|
| `<truth.vcf.gz>` (positional) | `--truth` / `-b` / `--truth-vcf` | Supports `.vcf` and `.vcf.gz` |
| `<query.vcf.gz>` (positional) | `--query` / `-c` / `--query-vcf` | Supports `.vcf` and `.vcf.gz` |
| `-r ref.fa` | `--ref` / `-r` / `--reference` | Automatically uses `.fai` index if present |
| `-f conf.bed` | `--bed` / `-f` / `--false-positives` | High-confidence (`CONF`) BED |
| `-R target.bed` | `--regions` / `-R` / `--targets` | Restrict input variants to target BED |
| `-l chr21:1-1000000` | `--region` / `-l` / `--location` | Repeatable or comma-separated |
| `--stratification file.tsv` | `--stratifications` / `--stratification` | GIAB/GA4GH `name\tbed_path` TSV |
| `-o prefix` | `-o` / `--output-prefix` | Emits `.summary.csv`, `.extended.csv`, optional `.vcf.gz` |
| `--pass-only` | `--pass-only` | Evaluate only `PASS`/`.` query calls |
| `--preprocess-truth` | `--preprocess-truth` | Decompose compound-het truth variants |
| `--threads N` | `--threads` / `-t` | Defaults to all logical cores |
| `--engine=vcfeval` | *(always enabled)* | Native Rust RTG `vcfeval` haplotype playback |

## MultiQC Integration

`happy-eval` writes the exact 18-column `<prefix>.summary.csv` schema expected by **MultiQC v1.35**'s built-in `hap.py` module. Simply point MultiQC at your output directory with zero extra configuration:

```bash
happy-eval \
  --truth truth.vcf.gz \
  --query query.vcf.gz \
  --bed conf.bed \
  --ref GRCh38.fa \
  -o results/NA12878

multiqc results/
```

## Nextflow Example

```groovy
process HAPPY_EVAL {
    container 'ghcr.io/thomasvangurp/happy-eval:0.2.4'

    input:
    tuple val(meta), path(query_vcf), path(truth_vcf), path(conf_bed)
    tuple path(fasta), path(fai)

    output:
    tuple val(meta), path("${meta.id}.summary.csv"),  emit: summary_csv
    tuple val(meta), path("${meta.id}.extended.csv"), emit: extended_csv
    tuple val(meta), path("${meta.id}.vcf.gz"),       emit: annotated_vcf

    script:
    """
    happy-eval \\
      --truth ${truth_vcf} \\
      --query ${query_vcf} \\
      --bed ${conf_bed} \\
      --ref ${fasta} \\
      --write-vcf \\
      --threads ${task.cpus} \\
      -o ${meta.id}
    """
}
```
