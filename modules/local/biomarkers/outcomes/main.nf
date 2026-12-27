process BIOMARKERS_OUTCOMES {
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/procps-ng_r-base_r-jsonlite_r-mass_pruned:f718aaad72c279f3' :
        'community.wave.seqera.io/library/procps-ng_r-base_r-jsonlite_r-mass_pruned:181a9c749836e33e' }"

    input:
    tuple val(meta), path(values), path(phenotypes)

    output:
    tuple val(meta), path("${prefix}_outcomes.tsv"), emit: outcomes
    tuple val(meta), path("${prefix}_survival.tsv"), emit: survival
    tuple val(meta), path("${prefix}_outcomes_mqc.json"), emit: multiqc, optional: true
    path "versions.yml", emit: versions, topic: versions

    script:
    prefix = task.ext.prefix ?: "biomarkers"
    template 'biomarkers_outcomes.R'

    stub:
    prefix = task.ext.prefix ?: "biomarkers"
    """
    printf 'set\\tmeasure\\ttrait\\ttype\\tmodel\\teffect\\testimate\\tci_low\\tci_high\\tp\\tq\\tn\\tevents\\tp_assumption\\n' > ${prefix}_outcomes.tsv
    printf 'measure\\ttrait\\tgroup\\tn\\tevents\\ttime\\tsurvival\\tat_risk\\n' > ${prefix}_survival.tsv
    printf '"%s":\\n    R: stub\\n    MASS: stub\\n    survival: stub\\n    jsonlite: stub\\n' "${task.process}" > versions.yml
    """
}
