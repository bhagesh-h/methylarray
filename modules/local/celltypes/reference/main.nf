process CELLTYPES_REFERENCE {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/procps-ng_r-base_r-data.table:c9210996d5e64487' :
        'community.wave.seqera.io/library/procps-ng_r-base_r-data.table:ec708683a2a90437' }"

    input:
    tuple val(meta), path(reference, stageAs: 'input/*')

    output:
    tuple val(meta), path("${prefix}.tsv.gz")     , emit: reference
    tuple val(meta), path("${prefix}_samples.tsv"), emit: samples
    path "versions.yml", emit: versions, topic: versions

    script:
    prefix = task.ext.prefix ?: "cell_type_reference"
    template 'celltypes_reference.R'

    stub:
    prefix = task.ext.prefix ?: "cell_type_reference"
    """
    printf '\\x1f\\x8b\\x08\\x00\\x00\\x00\\x00\\x00\\x00\\x03\\x03\\x00\\x00\\x00\\x00\\x00\\x00\\x00\\x00\\x00' > ${prefix}.tsv.gz
    printf 'cell_type\\tsamples\\n' > ${prefix}_samples.tsv
    printf '"%s":\\n    R: stub\\n    data.table: stub\\n' "${task.process}" > versions.yml
    """
}
