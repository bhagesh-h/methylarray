process METHODS_CONCORDANCE {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/bioconductor-hdf5array_bioconductor-summarizedexperiment_procps-ng_r-base_r-data.table:f08a921e65e6bc1c' :
        'community.wave.seqera.io/library/bioconductor-hdf5array_bioconductor-summarizedexperiment_procps-ng_r-base_r-data.table:460ab90a75a0c805' }"

    // One entry 'method:kind' per result, staged in results/1, results/2, ...
    input:
    tuple val(meta), val(entries), path(results, stageAs: 'results/?/*')

    output:
    tuple val(meta), path("${prefix}_{overview,pairs,arrays,probes,cpg_sets,cpg_variability,replicates,qc,measures,values,cpgs}.{tsv,tsv.gz}"), emit: tables
    tuple val(meta), path("*_mqc.tsv"), emit: multiqc
    path "versions.yml", emit: versions, topic: versions

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    template 'methods_concordance.R'

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    for table in overview pairs arrays probes cpg_sets cpg_variability replicates qc measures values; do
        printf 'method\\n' > ${prefix}_\${table}.tsv
    done
    echo cpg_id | gzip -n > ${prefix}_cpgs.tsv.gz
    printf 'Method\\tCpGs\\n' > ${prefix}_overview_mqc.tsv
    printf '"%s":\\n    SummarizedExperiment: stub\\n    data.table: stub\\n' "${task.process}" > versions.yml
    """
}
