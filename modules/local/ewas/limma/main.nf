process EWAS_LIMMA {
    tag "${meta.id}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    // Built with containers/conda.Dockerfile from environment.yml (dev/nfdev image), because
    // Wave rate-limited anonymous builds: bhagesh/methylarray-ewas:1.0.0
    container 'docker.io/bhagesh/methylarray-ewas@sha256:e208cdcd0107e83b7aaa316d5d67146f1e780e5e74cd0048a1d1ff277cee4fa2'

    input:
    tuple val(meta), path(model), path(se), path(samples), path(sample_qc), path(phenotypes), path(cell_fractions), path(ctrl_pcs), path(ancestry_pcs), path(dnam_scores)

    output:
    tuple val(meta), path("${prefix}_stats.tsv.gz")    , emit: stats
    tuple val(meta), path("${prefix}_cells.tsv.gz")    , emit: cells
    tuple val(meta), path("${prefix}_top.tsv")         , emit: top
    tuple val(meta), path("${prefix}_design_check.tsv"), emit: design_check
    tuple val(meta), path("${prefix}_characteristics.tsv"), emit: characteristics
    tuple val(meta), path("${prefix}_missing.tsv")     , emit: missing
    tuple val(meta), path("${prefix}_resolved.json")   , emit: resolved
    tuple val(meta), path("${prefix}_summary.json")    , emit: summary
    tuple val(meta), path("${prefix}_top_values.tsv")  , emit: top_values
    tuple val(meta), path("${prefix}_sensitivity*")    , optional: true, emit: sensitivity
    tuple val(meta), path("${prefix}_{strata,strata_top}.tsv"), optional: true, emit: strata
    tuple val(meta), path("${prefix}_meta.tsv.gz")     , optional: true, emit: meta_analysis
    tuple val(meta), path("strata/*.tsv.gz")           , optional: true, emit: strata_stats
    tuple val(meta), path("${prefix}_dose.tsv")        , optional: true, emit: dose
    path "versions.yml", emit: versions, topic: versions

    script:
    prefix = task.ext.prefix ?: "ewas_${meta.id}"
    template 'ewas_limma.R'

    stub:
    prefix = task.ext.prefix ?: "ewas_${meta.id}"
    """
    printf '\\x1f\\x8b\\x08\\x00\\x00\\x00\\x00\\x00\\x00\\x03\\x03\\x00\\x00\\x00\\x00\\x00\\x00\\x00\\x00\\x00' > ${prefix}_stats.tsv.gz
    cp ${prefix}_stats.tsv.gz ${prefix}_cells.tsv.gz
    touch ${prefix}_top.tsv ${prefix}_design_check.tsv ${prefix}_characteristics.tsv
    printf 'missing\\tarrays\\n' > ${prefix}_missing.tsv
    printf 'contrast\\tcpg_id\\tgroup\\n' > ${prefix}_top_values.tsv
    printf '{}\\n' > ${prefix}_resolved.json
    if grep -q '"sensitivity"' ${model}; then printf 'contrast\\tvariant\\tnote\\n' > ${prefix}_sensitivity.tsv; fi
    if grep -q '"stratify_by"' ${model}; then
        printf 'contrast\\tstratum\\n' > ${prefix}_strata.tsv
        cp ${prefix}_stats.tsv.gz ${prefix}_meta.tsv.gz
        mkdir strata
        cp ${prefix}_stats.tsv.gz strata/${prefix}_stub.tsv.gz
    fi
    if grep -q '"dose"' ${model}; then printf 'cpg_id\\tgene\\tcontrast\\n' > ${prefix}_dose.tsv; fi
    printf '{"model": "${meta.id}", "status": "stub"}\\n' > ${prefix}_summary.json
    printf '"%s":\\n    limma: stub\\n    bacon: stub\\n    SummarizedExperiment: stub\\n' "${task.process}" > versions.yml
    """
}
