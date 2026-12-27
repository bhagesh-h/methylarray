process BIOMARKERS_MEDIATION {
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/procps-ng_r-base_r-jsonlite_r-mass_pruned:f718aaad72c279f3' :
        'community.wave.seqera.io/library/procps-ng_r-base_r-jsonlite_r-mass_pruned:181a9c749836e33e' }"

    input:
    tuple val(meta), path(values), path(phenotypes), path(mediation)

    output:
    tuple val(meta), path("${prefix}_mediation.tsv"), emit: mediation
    path "versions.yml", emit: versions, topic: versions

    script:
    prefix = task.ext.prefix ?: "biomarkers"
    template 'biomarkers_mediation.R'

    stub:
    prefix = task.ext.prefix ?: "biomarkers"
    """
    printf 'exposure\\tmediator\\toutcome\\tstratum\\teffect\\testimate\\tci_low\\tci_high\\tp\\tq\\tn\\tsims\\tnote\\n' > ${prefix}_mediation.tsv
    printf '"%s":\\n    R: stub\\n    mediation: stub\\n' "${task.process}" > versions.yml
    """
}
