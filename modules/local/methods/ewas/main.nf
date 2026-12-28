process METHODS_EWAS {
    tag "${meta.id}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/bioconductor-hdf5array_bioconductor-summarizedexperiment_procps-ng_r-base_r-data.table:f08a921e65e6bc1c' :
        'community.wave.seqera.io/library/bioconductor-hdf5array_bioconductor-summarizedexperiment_procps-ng_r-base_r-data.table:460ab90a75a0c805' }"

    // One method per statistics file, staged in stats/1, stats/2, ...
    input:
    tuple val(meta), val(methods), path(stats, stageAs: 'stats/?/*')

    output:
    tuple val(meta), path("${prefix}_{methods,pairs,hits}.{tsv,tsv.gz}"), emit: tables
    tuple val(meta), path("*_mqc.tsv")                                  , emit: multiqc, optional: true
    path "versions.yml", emit: versions, topic: versions

    script:
    prefix = task.ext.prefix ?: "methods_ewas_${meta.id}"
    template 'methods_ewas.R'

    stub:
    prefix = task.ext.prefix ?: "methods_ewas_${meta.id}"
    """
    printf 'contrast\\tmethod\\n' > ${prefix}_methods.tsv
    printf 'contrast\\tmethod1\\tmethod2\\n' > ${prefix}_pairs.tsv
    echo cpg_id | gzip -n > ${prefix}_hits.tsv.gz
    printf 'Pair\\tHits\\n' > ${prefix}_mqc.tsv
    printf '"%s":\\n    data.table: stub\\n' "${task.process}" > versions.yml
    """
}
