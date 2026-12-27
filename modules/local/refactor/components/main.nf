process REFACTOR_COMPONENTS {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    // The image of PROBES_FILTER, which has the same packages
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/bioconductor-hdf5array_bioconductor-summarizedexperiment_procps-ng_r-base_r-data.table:f08a921e65e6bc1c' :
        'community.wave.seqera.io/library/bioconductor-hdf5array_bioconductor-summarizedexperiment_procps-ng_r-base_r-data.table:460ab90a75a0c805' }"

    input:
    tuple val(meta), path(se), path(samples), path(sample_qc), path(ctrl_pcs), path(cell_fractions)

    output:
    tuple val(meta), path("${prefix}_components.tsv")  , emit: components
    tuple val(meta), path("${prefix}_covariates.tsv")  , emit: covariates
    tuple val(meta), path("${prefix}_sites.tsv")       , emit: sites
    tuple val(meta), path("${prefix}_associations.tsv"), emit: associations
    tuple val(meta), path("${prefix}_summary.tsv")     , emit: summary
    path "versions.yml", emit: versions, topic: versions

    script:
    prefix = task.ext.prefix ?: "refactor"
    template 'refactor_components.R'

    stub:
    prefix = task.ext.prefix ?: "refactor"
    """
    printf 'sample\\trefactor_1\\n' > ${prefix}_components.tsv
    printf 'sample\\trefactor_1\\n' > ${prefix}_covariates.tsv
    printf 'cpg_id\\tvariance_explained\\n' > ${prefix}_sites.tsv
    printf 'variable\\tcomponent\\tn\\tr_squared\\tadj_r_squared\\tp_value\\n' > ${prefix}_associations.tsv
    printf 'metric\\tvalue\\n' > ${prefix}_summary.tsv
    printf '"%s":\\n    SummarizedExperiment: stub\\n    HDF5Array: stub\\n    data.table: stub\\n' "${task.process}" > versions.yml
    """
}
