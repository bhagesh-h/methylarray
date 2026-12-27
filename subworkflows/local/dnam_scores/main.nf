//
// DNA methylation scores: weighted sums over published CpG sets (assets/dnam_scores),
// and the CpG signatures of the user (--cpg_signatures)
//

include { DNAM_SCORES     } from '../../../modules/local/dnam/scores'
include { DNAM_SIGNATURES } from '../../../modules/local/dnam/signatures'

workflow DNAM_SCORE {

    take:
    ch_se           // channel: [ meta, SummarizedExperiment directory ] of the preprocessing route
    ch_retained     // channel: [ meta, list of the arrays that passed sample QC ]
    ch_annotation   // channel: probe annotation table
    ch_exclusions   // channel: [ meta, probes removed by the probe filter ]
    ch_cells        // channel: cell fractions per array, or []
    skip_scores     // boolean: skip the published scores
    signature_table // string: table of CpG signatures (URL or path), or null

    main:
    def ch_input = ch_se
        .combine(ch_retained.map { _meta, retained -> retained })
        .combine(ch_annotation)

    def ch_scores = channel.empty()
    def ch_coverage = channel.empty()
    def ch_weights = channel.empty()
    def ch_multiqc = channel.empty()
    if (!skip_scores) {
        def weight_files = files("${projectDir}/assets/dnam_scores/*.tsv").findAll { f -> f.name != 'sources.tsv' }
        DNAM_SCORES(
            ch_input,
            weight_files,
            file("${projectDir}/assets/dnam_scores/sources.tsv", checkIfExists: true)
        )
        ch_scores = DNAM_SCORES.out.scores
        ch_coverage = DNAM_SCORES.out.coverage
        ch_weights = DNAM_SCORES.out.weights
        ch_multiqc = DNAM_SCORES.out.multiqc
    }

    def ch_signatures = channel.empty()
    def ch_signatures_summary = channel.empty()
    if (signature_table) {
        DNAM_SIGNATURES(
            ch_input
                .combine(ch_exclusions.map { _meta, exclusions -> exclusions })
                .combine(ch_cells.map { cells -> [ cells ] })
                .map { meta, se, retained, annotation, exclusions, cells -> [ meta, se, retained, annotation, exclusions, cells, file(signature_table, checkIfExists: true) ] }
        )
        ch_signatures = DNAM_SIGNATURES.out.scores
        ch_signatures_summary = DNAM_SIGNATURES.out.summary
        ch_multiqc = ch_multiqc.mix(DNAM_SIGNATURES.out.multiqc)
    }

    emit:
    scores             = ch_scores             // channel: [ meta, scores per array ]
    coverage           = ch_coverage           // channel: [ meta, CpG coverage per score ]
    weights            = ch_weights            // channel: [ meta, standardised CpG weights per score ]
    signatures         = ch_signatures         // channel: [ meta, signature scores per array ]
    signatures_summary = ch_signatures_summary // channel: [ meta, coverage and coherence per signature ]
    multiqc            = ch_multiqc            // channel: [ meta, MultiQC table ]
}
