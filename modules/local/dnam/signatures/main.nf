process DNAM_SIGNATURES {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/bioconductor-hdf5array_bioconductor-summarizedexperiment_procps-ng_r-base_r-data.table:f08a921e65e6bc1c' :
        'community.wave.seqera.io/library/bioconductor-hdf5array_bioconductor-summarizedexperiment_procps-ng_r-base_r-data.table:460ab90a75a0c805' }"

    input:
    tuple val(meta), path(se), path(retained), path(annotation), path(exclusions), path(cell_fractions), path(signatures, stageAs: 'signatures/*')

    output:
    tuple val(meta), path("${prefix}.tsv")        , emit: scores
    tuple val(meta), path("${prefix}_summary.tsv"), emit: summary
    tuple val(meta), path("${prefix}_cpgs.tsv")   , emit: cpgs
    tuple val(meta), path("${prefix}_mqc.tsv")    , emit: multiqc
    path "versions.yml", emit: versions, topic: versions

    script:
    prefix = task.ext.prefix ?: "cpg_signatures"
    template 'dnam_signatures.R'

    stub:
    prefix = task.ext.prefix ?: "cpg_signatures"
    """
    printf 'sample\\tsig_stub\\n' > ${prefix}.tsv
    printf 'signature\\tversion\\n' > ${prefix}_summary.tsv
    printf 'signature\\tcpg\\n' > ${prefix}_cpgs.tsv
    printf 'Signature\\tCpGs\\n' > ${prefix}_mqc.tsv
    printf '"%s":\\n    SummarizedExperiment: stub\\n    data.table: stub\\n' "${task.process}" > versions.yml
    """
}
