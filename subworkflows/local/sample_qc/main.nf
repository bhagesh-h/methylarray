//
// Sample QC: one summary of the preprocessing QC and the array QC, with a PASS,
// FLAG, FAIL, REPLICATE or EXCLUDED status for every array
//

include { SAMPLEQC_SUMMARY } from '../../../modules/local/sampleqc/summary'

workflow SAMPLE_QC {

    take:
    method              // string: preprocessing method
    ch_samplesheet      // channel: [ meta, idat_red, idat_grn ] for every array, including excluded ones and those with unreadable IDAT files (meta.idat_error)
    ch_preprocessing_qc // channel: QC table of the preprocessing method
    ch_other_qc         // channel: list of the QC tables of the other preprocessing methods, or []
    ch_ewastools_qc     // channel: ewastools QC table, or []
    ch_snp_conflicts    // channel: ewastools identity conflicts, or []

    main:
    // Every samplesheet row, so that excluded and unreadable arrays are listed too
    def ch_samples = ch_samplesheet
        .map { meta, _idat_red, _idat_grn ->
            [ meta.id, meta.reported_sex ?: '', meta.replicate_group ?: '', meta.exclude ? 'true' : 'false', meta.sentrix_id ?: '', meta.idat_error ?: '' ].join('\t')
        }
        .collectFile(name: 'samples.tsv', seed: 'sample\treported_sex\treplicate_group\texclude\tsentrix_id\tidat_error', newLine: true, sort: true)

    SAMPLEQC_SUMMARY(
        ch_samples
            .combine(ch_preprocessing_qc)
            .combine(ch_ewastools_qc.map { qc -> [ qc ] })
            .combine(ch_snp_conflicts.map { conflicts -> [ conflicts ] })
            .combine(ch_other_qc.map { tables -> [ tables ] })
            .map { samples, preprocessing_qc, ewastools_qc, snp_conflicts, other_qc ->
                [ [ id: 'sample_qc', method: method ], samples, preprocessing_qc, ewastools_qc, snp_conflicts, other_qc ]
            }
    )

    emit:
    qc       = SAMPLEQC_SUMMARY.out.qc       // channel: [ meta, sample_qc.tsv ]
    retained = SAMPLEQC_SUMMARY.out.retained // channel: [ meta, sample_qc_retained.txt ]
    multiqc  = SAMPLEQC_SUMMARY.out.multiqc  // channel: [ meta, [ MultiQC custom content ] ]
}
