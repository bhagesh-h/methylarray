//
// Only for the test: ANALYSIS followed by the report, as in workflows/methylarray.nf
//

include { ANALYSIS               } from '../main.nf'
include { REPORT_QUARTO          } from '../../../../modules/local/report/quarto/main.nf'
include { methodsDescriptionText } from '../../utils_nfcore_methylarray_pipeline/main.nf'

workflow ANALYSIS_REPORT {

    take:
    ch_route_se         // channel: [ meta, SummarizedExperiment directory ]
    ch_preprocessing_qc // channel: QC table of the preprocessing method
    ch_samplesheet      // channel: [ meta, idat_red, idat_grn ]
    ch_models           // channel: one map per model
    ch_ewastools_qc     // channel: ewastools QC table
    ch_snp_conflicts    // channel: ewastools identity conflicts
    ch_controls         // channel: control-probe intensities
    ch_annotation       // channel: probe annotation table

    main:
    ANALYSIS(
        'minfi', ch_route_se, ch_preprocessing_qc, channel.value([]), ch_samplesheet, channel.value([]), ch_models, ch_ewastools_qc, ch_snp_conflicts,
        channel.value([]), ch_controls, ch_annotation, channel.value([]), channel.value([]), channel.empty()
    )

    def template = file("${projectDir}/assets/methods_description_template.yml", checkIfExists: true)
    def values = params.collectEntries { name, value -> [ name, value?.toString() ] } + [ pipeline_version: workflow.manifest.version, preprocessing: 'minfi' ]
    REPORT_QUARTO(
        ANALYSIS.out.report_files
            .mix(
                channel.value(methodsDescriptionText(template, [ 'minfi' ])).collectFile(name: 'methods_description_mqc.yaml'),
                channel.value(groovy.json.JsonOutput.toJson(values)).collectFile(name: 'params.json')
            )
            .collect()
            .map { files -> [ [ id: 'methylarray_report', folder: '' ], file("${projectDir}/assets/report/methylarray_report.qmd", checkIfExists: true), files ] }
    )

    emit:
    results = ANALYSIS.out.report_files  // channel: result tables for the report
    report  = REPORT_QUARTO.out.report   // channel: [ meta, HTML report ]
    figures = REPORT_QUARTO.out.figures  // channel: [ meta, folder of the figures ]
}
