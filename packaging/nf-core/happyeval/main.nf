// nf-core module template for happy-eval (drop-in compatible with happy/happy channels).
// Once bioconda/bioconda-recipes#72835 merges and the BioContainer is published,
// update the container URI below to the quay.io/biocontainers/happy-eval:<tag> build
// and submit to https://github.com/nf-core/modules.

process HAPPYEVAL {
    tag "$meta.id"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'docker://ghcr.io/thomasvangurp/happy-eval:0.2.7' :
        'ghcr.io/thomasvangurp/happy-eval:0.2.7' }"

    input:
    tuple val(meta), path(query_vcf), path(truth_vcf), path(regions_bed)
    tuple val(meta2), path(fasta)
    tuple val(meta3), path(fasta_fai)
    tuple val(meta4), path(false_positives_bed)
    tuple val(meta5), path(stratification_tsv)
    tuple val(meta6), path(stratification_beds)

    output:
    tuple val(meta), path('*.summary.csv')  , emit: summary_csv
    tuple val(meta), path('*.extended.csv') , emit: extended_csv
    tuple val(meta), path('*.stats.csv')    , emit: stats_csv, optional: true
    tuple val(meta), path('*.vcf.gz')       , emit: vcf, optional: true
    tuple val("${task.process}"), val('happy-eval'), eval("happy-eval --version | sed 's/happy-eval //'"), topic: versions, emit: versions_happyeval

    when:
    task.ext.when == null || task.ext.when

    script:
    def args            = task.ext.args ?: ''
    def prefix          = task.ext.prefix ?: "${meta.id}"
    def regions         = regions_bed ? "--regions ${regions_bed}" : ""
    def false_positives = false_positives_bed ? "--bed ${false_positives_bed}" : ""
    def stratification  = stratification_tsv && stratification_beds ? "--stratifications ${stratification_tsv}" : ""
    """
    happy-eval \\
        --truth ${truth_vcf} \\
        --query ${query_vcf} \\
        --ref ${fasta} \\
        --threads ${task.cpus} \\
        ${regions} \\
        ${false_positives} \\
        ${stratification} \\
        ${args} \\
        -o ${prefix}
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.summary.csv
    touch ${prefix}.extended.csv
    echo "" | gzip > ${prefix}.vcf.gz
    """
}
