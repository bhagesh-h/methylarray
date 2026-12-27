process EWAS_LOOKUP {
    tag "${meta.id}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/procps-ng_r-base_r-data.table:c9210996d5e64487' :
        'community.wave.seqera.io/library/procps-ng_r-base_r-data.table:ec708683a2a90437' }"

    input:
    tuple val(meta), path(stats, stageAs: 'stats/*'), path(annotation), path(clocks_weights), path(scores_weights), path(external, stageAs: 'external/*'), path(cpg_sets, stageAs: 'cpg_sets/*'), path(eqtm, stageAs: 'eqtm/*'), path(celltypes, stageAs: 'celltypes/*')

    output:
    tuple val(meta), path("${prefix}_sets.tsv")                         , emit: sets
    tuple val(meta), path("${prefix}_external.tsv")     , optional: true, emit: external
    tuple val(meta), path("${prefix}_external_cpgs.tsv.gz"), optional: true, emit: external_cpgs
    tuple val(meta), path("${prefix}_eqtm.tsv")         , optional: true, emit: eqtm
    tuple val(meta), path("${prefix}_eqtm_summary.tsv") , optional: true, emit: eqtm_summary
    tuple val(meta), path("${prefix}_eqtm_genes.tsv")   , optional: true, emit: eqtm_genes
    tuple val(meta), path("${prefix}_celltypes.tsv")    , optional: true, emit: celltypes
    tuple val(meta), path("${prefix}_celltypes_levels.tsv"), optional: true, emit: celltypes_levels
    tuple val(meta), path("${prefix}_celltypes_cpgs.tsv"), optional: true, emit: celltypes_cpgs
    path "versions.yml", emit: versions, topic: versions

    script:
    prefix = task.ext.prefix ?: "lookup_${meta.id}"
    template 'ewas_lookup.R'

    stub:
    prefix = task.ext.prefix ?: "lookup_${meta.id}"
    """
    printf 'contrast\\tquery\\tsource\\tset\\n' > ${prefix}_sets.tsv
    if [ -n "${external}" ]; then
        printf 'contrast\\tlabel\\n' > ${prefix}_external.tsv
        printf '\\x1f\\x8b\\x08\\x00\\x00\\x00\\x00\\x00\\x00\\x03\\x03\\x00\\x00\\x00\\x00\\x00\\x00\\x00\\x00\\x00' > ${prefix}_external_cpgs.tsv.gz
    fi
    if [ -n "${eqtm}" ]; then
        printf 'contrast\\tcpg_id\\n' > ${prefix}_eqtm.tsv
        printf 'contrast\\n' > ${prefix}_eqtm_summary.tsv
        printf 'contrast\\teqtm_gene\\tcpgs\\thits\\n' > ${prefix}_eqtm_genes.tsv
    fi
    if [ -n "${celltypes}" ]; then
        printf 'contrast\\tquery\\n' > ${prefix}_celltypes.tsv
        printf 'contrast\\tquery\\tcell_type\\n' > ${prefix}_celltypes_levels.tsv
        printf 'contrast\\tcpg_id\\n' > ${prefix}_celltypes_cpgs.tsv
    fi
    printf '"%s":\\n    R: stub\\n    data.table: stub\\n' "${task.process}" > versions.yml
    """
}
