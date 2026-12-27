//
// Sample QC: ewastools control metrics, sex and SNP genotypes (optional), then
// one summary with a PASS, FLAG, FAIL, REPLICATE or EXCLUDED status for every array
//

include { EWASTOOLS_QC     } from '../../../modules/local/ewastools/qc'
include { SAMPLEQC_SUMMARY } from '../../../modules/local/sampleqc/summary'
include { sampleTable      } from '../utils_nfcore_methylarray_pipeline'

workflow SAMPLE_QC {

    take:
    ch_samplesheet      // channel: [ meta, idat_red, idat_grn ] for every array, including excluded ones
    ch_preprocessing_qc // channel: QC table of the preprocessing route
    ewastools_source    // string: ewastools source tarball (URL or path), or null to skip the ewastools QC
    genotypes           // string: VCF file with the genotypes of the individuals (URL or path), or null
    snp_annotation      // string: Zhou lab EPIC v2 annotation of the SNP probes (URL or path)

    main:
    def ch_arrays = ch_samplesheet.filter { meta, _idat_red, _idat_grn -> !meta.exclude }

    def ch_ewastools_qc = channel.value([])
    def ch_snp_conflicts = channel.value([])
    def ch_controls = channel.value([])
    def ch_snp_report = channel.empty()
    def ch_snp_multiqc = channel.empty()
    if (ewastools_source) {
        def ch_idats = ch_arrays
            .map { _meta, idat_red, idat_grn -> [ idat_red, idat_grn ] }
            .collect()
            .map { files -> [ files ] }
        EWASTOOLS_QC(
            sampleTable(ch_arrays, true, genotypes ? ['genotype_id'] : [])
                .combine(ch_idats)
                .map { samples, idats -> [ [ id: 'ewastools' ], samples, idats ] },
            file(ewastools_source, checkIfExists: true),
            genotypes ? file(genotypes, checkIfExists: true) : [],
            genotypes ? file(snp_annotation, checkIfExists: true) : []
        )
        ch_ewastools_qc = EWASTOOLS_QC.out.qc.map { _meta, qc -> qc }
        ch_snp_conflicts = EWASTOOLS_QC.out.conflicts.map { _meta, conflicts -> conflicts }
        ch_controls = EWASTOOLS_QC.out.controls.map { _meta, controls -> controls }
        ch_snp_report = EWASTOOLS_QC.out.snp_summary
            .mix(EWASTOOLS_QC.out.snp_histograms, EWASTOOLS_QC.out.relatedness, EWASTOOLS_QC.out.relatedness_summary)
            .map { _meta, f -> f }
        ch_snp_multiqc = EWASTOOLS_QC.out.multiqc.map { _meta, f -> f }.flatten()
    }

    // Every samplesheet row, so that excluded arrays are listed too
    def ch_samples = ch_samplesheet
        .map { meta, _idat_red, _idat_grn ->
            [ meta.id, meta.reported_sex ?: '', meta.replicate_group ?: '', meta.exclude ? 'true' : 'false', meta.sentrix_id ?: '' ].join('\t')
        }
        .collectFile(name: 'samples.tsv', seed: 'sample\treported_sex\treplicate_group\texclude\tsentrix_id', newLine: true, sort: true)

    SAMPLEQC_SUMMARY(
        ch_samples
            .combine(ch_preprocessing_qc)
            .combine(ch_ewastools_qc.map { qc -> [ qc ] })
            .combine(ch_snp_conflicts.map { conflicts -> [ conflicts ] })
            .map { samples, preprocessing_qc, ewastools_qc, snp_conflicts ->
                [ [ id: 'sample_qc' ], samples, preprocessing_qc, ewastools_qc, snp_conflicts ]
            }
    )

    emit:
    qc       = SAMPLEQC_SUMMARY.out.qc       // channel: [ meta, sample_qc.tsv ]
    retained = SAMPLEQC_SUMMARY.out.retained // channel: [ meta, sample_qc_retained.txt ]
    multiqc  = SAMPLEQC_SUMMARY.out.multiqc  // channel: [ meta, [ MultiQC custom content ] ]
    controls = ch_controls                   // channel: control-probe intensities, or [] without ewastools
    snp      = ch_snp_report                 // channel: SNP summary, histograms and relatedness (empty without ewastools)
    snp_mqc  = ch_snp_multiqc                // channel: MultiQC SNP and relatedness tables (empty without ewastools)
}
