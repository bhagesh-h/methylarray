process BIOMARKERS_GENOTYPES {
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/procps-ng_r-base_r-jsonlite:c5d69391e11768e2' :
        'community.wave.seqera.io/library/procps-ng_r-base_r-jsonlite:78d6964c424dbe27' }"

    input:
    tuple val(meta), path(values), path(genotypes), path(ancestry_pcs)

    output:
    tuple val(meta), path("${prefix}_genotypes.tsv")        , emit: associations
    tuple val(meta), path("${prefix}_genotypes_summary.tsv"), emit: summary
    path "versions.yml", emit: versions, topic: versions

    script:
    prefix = task.ext.prefix ?: "biomarkers"
    template 'biomarkers_genotypes.R'

    stub:
    prefix = task.ext.prefix ?: "biomarkers"
    """
    printf 'snp\\tmeasure\\tn\\tcarriers\\tallele_frequency\\testimate\\tse\\tp\\tq\\tdetectable\\n' > ${prefix}_genotypes.tsv
    printf 'metric\\tvalue\\n' > ${prefix}_genotypes_summary.tsv
    printf '"%s":\\n    R: stub\\n' "${task.process}" > versions.yml
    """
}
