process IDAT_CHECK {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    // The image of EWASTOOLS_QC, which has illuminaio
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/bioconductor-illuminaio_procps-ng_r-base_r-data.table_pruned:6a3be0c701c401e0' :
        'community.wave.seqera.io/library/bioconductor-illuminaio_procps-ng_r-base_r-data.table_pruned:ef0153fbffb03c9a' }"

    input:
    tuple val(meta), path(samples), path(idats, stageAs: 'idat/*')

    output:
    tuple val(meta), path("${prefix}.tsv"), emit: unreadable
    path "versions.yml", emit: versions, topic: versions

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    template 'idat_check.R'

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    printf 'sample\\treason\\n' > ${prefix}.tsv
    printf '"%s":\\n    illuminaio: stub\\n' "${task.process}" > versions.yml
    """
}
