/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { MULTIQC                       } from '../modules/nf-core/multiqc/main'
include { PREPROCESS_SESAME             } from '../subworkflows/local/preprocess_sesame'
include { PREPROCESS_MINFI              } from '../subworkflows/local/preprocess_minfi'
include { ARRAY_QC                      } from '../subworkflows/local/array_qc'
include { ANALYSIS as ANALYSIS_MINFI    } from '../subworkflows/local/analysis'
include { ANALYSIS as ANALYSIS_SESAME   } from '../subworkflows/local/analysis'
include { ANALYSIS as ANALYSIS_ENMIX    } from '../subworkflows/local/analysis'
include { ANALYSIS as ANALYSIS_COMBINED } from '../subworkflows/local/analysis'
include { COMPARE_METHODS               } from '../subworkflows/local/compare_methods'
include { IDAT_CHECK                    } from '../modules/local/idat/check'
include { PROBES_ANNOTATE               } from '../modules/local/probes/annotate'
include { MEQTL_PREPARE                 } from '../modules/local/meqtl/prepare'
include { CELLTYPES_REFERENCE           } from '../modules/local/celltypes/reference'
include { KYCG_CACHE                    } from '../modules/local/kycg/cache'
include { REPORT_QUARTO                 } from '../modules/local/report/quarto'
include { paramsSummaryMap              } from 'plugin/nf-schema'
include { paramsSummaryMultiqc          } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { softwareVersionsToYAML        } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { methodsDescriptionText        } from '../subworkflows/local/utils_nfcore_methylarray_pipeline'
include { sampleTable                   } from '../subworkflows/local/utils_nfcore_methylarray_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow METHYLARRAY {

    take:
    ch_samplesheet // channel: samplesheet read in from --input
    ch_phenotypes  // channel: phenotype table, or []
    ch_models      // channel: one map per validated model (empty without --models)
    multiqc_config
    multiqc_logo
    multiqc_methods_description
    outdir

    main:

    def ch_versions = channel.empty()
    def ch_multiqc_files = channel.empty()        // [ method, file ]
    def ch_report_files = channel.empty()         // [ method, file ]
    def ch_shared_multiqc_files = channel.empty() // files that the reports of all methods show
    def ch_shared_report_files = channel.empty()

    //
    // MODULE: Read every IDAT pair once. An array with damaged files gets the status FAIL
    // with the reason in the sample QC, and the run goes on with the others
    //
    def ch_included = ch_samplesheet.filter { meta, _idat_red, _idat_grn -> !meta.exclude }
    IDAT_CHECK(
        sampleTable(ch_included, true)
            .combine(ch_included.map { _meta, idat_red, idat_grn -> [ idat_red, idat_grn ] }.collect().map { files -> [ files ] })
            .map { samples, idats -> [ [ id: 'idat_unreadable' ], samples, idats ] }
    )
    def ch_unreadable = IDAT_CHECK.out.unreadable.map { _meta, table ->
        table.readLines().drop(1).collectEntries { line -> line.split('\t', 2) as List }
    }
    ch_unreadable.subscribe { reasons ->
        if (reasons) log.warn("${reasons.size()} array(s) with unreadable IDAT files get the status FAIL: ${reasons.collect { id, reason -> "${id} (${reason})" }.join(', ')}")
    }
    def ch_samplesheet_checked = ch_samplesheet
        .combine(ch_unreadable.map { reasons -> [ reasons ] })
        .map { meta, idat_red, idat_grn, reasons ->
            [ reasons.containsKey(meta.id) ? meta + [ idat_error: reasons[meta.id] ] : meta, idat_red, idat_grn ]
        }

    //
    // These arrays, and those excluded in the samplesheet, are left out of every step
    //
    def ch_arrays = ch_samplesheet_checked.filter { meta, _idat_red, _idat_grn -> !meta.exclude && !meta.idat_error }

    //
    // SUBWORKFLOW: Preprocessing, with one method or with several side by side
    // sesame: SeSAMe only. minfi, enmix: minfi import. combined: the minfi
    // import with ENmix correction, masked with the SeSAMe result.
    //
    def methods = params.preprocessing == 'parallel' ? params.parallel_methods.tokenize(',') : [ params.preprocessing ]
    def ch_se = channel.empty()
    def ch_preprocessing_qc = channel.empty()
    def ch_sesame_se = channel.empty()
    if ('sesame' in methods || 'combined' in methods) {
        PREPROCESS_SESAME(ch_arrays, params.sesame_cache, params.platform)
        ch_sesame_se = PREPROCESS_SESAME.out.se.map { _meta, se -> se }
        if ('sesame' in methods) {
            ch_se = ch_se.mix(PREPROCESS_SESAME.out.se)
            ch_preprocessing_qc = ch_preprocessing_qc.mix(PREPROCESS_SESAME.out.qc)
            ch_multiqc_files = ch_multiqc_files.mix(PREPROCESS_SESAME.out.multiqc.map { meta, table -> [ meta.id, table ] })
        }
    }
    if (methods - 'sesame') {
        PREPROCESS_MINFI(ch_arrays, methods - 'sesame', ch_sesame_se)
        ch_se = ch_se.mix(PREPROCESS_MINFI.out.se)
        ch_preprocessing_qc = ch_preprocessing_qc.mix(PREPROCESS_MINFI.out.qc)
        ch_multiqc_files = ch_multiqc_files.mix(PREPROCESS_MINFI.out.multiqc.map { meta, table -> [ meta.id, table ] })
    }

    //
    // SUBWORKFLOW: Control metrics, sex and SNP genotypes of the arrays (ewastools)
    //
    def ch_ewastools_qc = channel.value([])
    def ch_snp_conflicts = channel.value([])
    def ch_snp_genotypes = channel.value([])
    def ch_controls = channel.value([])
    if (!params.skip_ewastools) {
        ARRAY_QC(ch_arrays, params.ewastools_source, params.genotypes, params.snp_annotation_source)
        ch_ewastools_qc = ARRAY_QC.out.qc
        ch_snp_conflicts = ARRAY_QC.out.conflicts
        ch_snp_genotypes = ARRAY_QC.out.genotypes
        ch_controls = ARRAY_QC.out.controls
        ch_shared_report_files = ch_shared_report_files.mix(ARRAY_QC.out.snp)
        ch_shared_multiqc_files = ch_shared_multiqc_files.mix(ARRAY_QC.out.multiqc)
    }

    //
    // MODULE: Probe annotation (Peters 2024 manifest and Zhou lab masks, or a saved table)
    //
    def ch_annotation
    if (params.probe_annotation) {
        ch_annotation = channel.value(file(params.probe_annotation, checkIfExists: true))
    } else {
        PROBES_ANNOTATE(channel.value([
            [ id: params.platform ],
            file(params.probe_manifest_source, checkIfExists: true),
            file(params.probe_mask_source, checkIfExists: true),
            params.illumina_flagged_probes ? file(params.illumina_flagged_probes, checkIfExists: true) : [],
            params.illumina_mapping_inaccuracy ? file(params.illumina_mapping_inaccuracy, checkIfExists: true) : []
        ]))
        ch_annotation = PROBES_ANNOTATE.out.annotation.map { _meta, annotation -> annotation }
    }

    //
    // MODULE: CpGs with a cis-meQTL, from a user-supplied meQTL table (--meqtl)
    //
    def ch_meqtl_cpgs = channel.value([])
    if (params.meqtl) {
        MEQTL_PREPARE(
            ch_annotation.map { annotation -> [ [ id: 'meqtl' ], file(params.meqtl, checkIfExists: true), annotation ] }
        )
        ch_meqtl_cpgs = MEQTL_PREPARE.out.cpgs.map { _meta, f -> f }
        ch_shared_report_files = ch_shared_report_files.mix(MEQTL_PREPARE.out.summary.map { _meta, f -> f }, MEQTL_PREPARE.out.cpgs.map { _meta, f -> f })
        ch_shared_multiqc_files = ch_shared_multiqc_files.mix(MEQTL_PREPARE.out.multiqc.map { _meta, f -> f })
    }

    //
    // MODULE: References of the association hits: purified cell types (--cell_type_reference)
    // and the KnowYourCG knowledgebases
    //
    def ch_celltypes = channel.value([])
    if (params.cell_type_reference && params.models) {
        CELLTYPES_REFERENCE(channel.value([ [ id: 'cell_types' ], file(params.cell_type_reference, checkIfExists: true) ]))
        ch_celltypes = CELLTYPES_REFERENCE.out.reference.map { _meta, f -> f }
    }
    def ch_kycg_cache = channel.empty()
    if (params.kycg_cache) {
        ch_kycg_cache = channel.value(file(params.kycg_cache, checkIfExists: true))
    } else if (params.models && !params.skip_enrichment && !params.skip_kycg) {
        KYCG_CACHE(params.platform)
        ch_kycg_cache = KYCG_CACHE.out.cache
    }

    //
    // SUBWORKFLOW: The analysis, once per preprocessing method. Every method sees the QC
    // tables of the others, so that all methods analyse the same arrays
    //
    def ch_stats = channel.empty()
    def ch_results = channel.empty()
    if ('minfi' in methods) {
        ANALYSIS_MINFI(
            'minfi', ch_se.filter { meta, _se -> meta.id == 'minfi' },
            ch_preprocessing_qc.filter { meta, _qc -> meta.id == 'minfi' }.map { _meta, qc -> qc }, otherTables(ch_preprocessing_qc, methods, 'minfi'),
            ch_samplesheet_checked, ch_phenotypes, ch_models, ch_ewastools_qc, ch_snp_conflicts, ch_snp_genotypes, ch_controls, ch_annotation, ch_meqtl_cpgs, ch_celltypes, ch_kycg_cache
        )
        ch_report_files = ch_report_files.mix(ANALYSIS_MINFI.out.report_files.map { f -> [ 'minfi', f ] })
        ch_multiqc_files = ch_multiqc_files.mix(ANALYSIS_MINFI.out.multiqc_files.map { f -> [ 'minfi', f ] })
        ch_stats = ch_stats.mix(ANALYSIS_MINFI.out.stats.map { meta, f -> [ 'minfi', meta, f ] })
        ch_results = ch_results.mix(ANALYSIS_MINFI.out.results)
    }
    if ('sesame' in methods) {
        ANALYSIS_SESAME(
            'sesame', ch_se.filter { meta, _se -> meta.id == 'sesame' },
            ch_preprocessing_qc.filter { meta, _qc -> meta.id == 'sesame' }.map { _meta, qc -> qc }, otherTables(ch_preprocessing_qc, methods, 'sesame'),
            ch_samplesheet_checked, ch_phenotypes, ch_models, ch_ewastools_qc, ch_snp_conflicts, ch_snp_genotypes, ch_controls, ch_annotation, ch_meqtl_cpgs, ch_celltypes, ch_kycg_cache
        )
        ch_report_files = ch_report_files.mix(ANALYSIS_SESAME.out.report_files.map { f -> [ 'sesame', f ] })
        ch_multiqc_files = ch_multiqc_files.mix(ANALYSIS_SESAME.out.multiqc_files.map { f -> [ 'sesame', f ] })
        ch_stats = ch_stats.mix(ANALYSIS_SESAME.out.stats.map { meta, f -> [ 'sesame', meta, f ] })
        ch_results = ch_results.mix(ANALYSIS_SESAME.out.results)
    }
    if ('enmix' in methods) {
        ANALYSIS_ENMIX(
            'enmix', ch_se.filter { meta, _se -> meta.id == 'enmix' },
            ch_preprocessing_qc.filter { meta, _qc -> meta.id == 'enmix' }.map { _meta, qc -> qc }, otherTables(ch_preprocessing_qc, methods, 'enmix'),
            ch_samplesheet_checked, ch_phenotypes, ch_models, ch_ewastools_qc, ch_snp_conflicts, ch_snp_genotypes, ch_controls, ch_annotation, ch_meqtl_cpgs, ch_celltypes, ch_kycg_cache
        )
        ch_report_files = ch_report_files.mix(ANALYSIS_ENMIX.out.report_files.map { f -> [ 'enmix', f ] })
        ch_multiqc_files = ch_multiqc_files.mix(ANALYSIS_ENMIX.out.multiqc_files.map { f -> [ 'enmix', f ] })
        ch_stats = ch_stats.mix(ANALYSIS_ENMIX.out.stats.map { meta, f -> [ 'enmix', meta, f ] })
        ch_results = ch_results.mix(ANALYSIS_ENMIX.out.results)
    }
    if ('combined' in methods) {
        ANALYSIS_COMBINED(
            'combined', ch_se.filter { meta, _se -> meta.id == 'combined' },
            ch_preprocessing_qc.filter { meta, _qc -> meta.id == 'combined' }.map { _meta, qc -> qc }, otherTables(ch_preprocessing_qc, methods, 'combined'),
            ch_samplesheet_checked, ch_phenotypes, ch_models, ch_ewastools_qc, ch_snp_conflicts, ch_snp_genotypes, ch_controls, ch_annotation, ch_meqtl_cpgs, ch_celltypes, ch_kycg_cache
        )
        ch_report_files = ch_report_files.mix(ANALYSIS_COMBINED.out.report_files.map { f -> [ 'combined', f ] })
        ch_multiqc_files = ch_multiqc_files.mix(ANALYSIS_COMBINED.out.multiqc_files.map { f -> [ 'combined', f ] })
        ch_stats = ch_stats.mix(ANALYSIS_COMBINED.out.stats.map { meta, f -> [ 'combined', meta, f ] })
        ch_results = ch_results.mix(ANALYSIS_COMBINED.out.results)
    }

    //
    // SUBWORKFLOW: Comparison of the methods (--preprocessing parallel)
    //
    if (methods.size() > 1) {
        COMPARE_METHODS(methods, ch_results, ch_stats)
        ch_report_files = ch_report_files.mix(COMPARE_METHODS.out.report_files.map { f -> [ 'comparison', f ] })
        ch_multiqc_files = ch_multiqc_files.mix(COMPARE_METHODS.out.multiqc_files.map { f -> [ 'comparison', f ] })
    }

    //
    // Collate and save software versions
    //
    def topic_versions = channel.topic("versions")
        .distinct()
        .branch { entry ->
            versions_file: entry instanceof Path
            versions_tuple: true
        }

    def topic_versions_string = topic_versions.versions_tuple
        .map { process, tool, version ->
            [ process[process.lastIndexOf(':')+1..-1], "  ${tool}: ${version}" ]
        }
        .groupTuple(by:0)
        .map { process, tool_versions ->
            tool_versions.unique().sort()
            "${process}:\n${tool_versions.join('\n')}"
        }

    def ch_collated_versions = softwareVersionsToYAML(ch_versions.mix(topic_versions.versions_file))
        .mix(topic_versions_string)
        .collectFile(
            storeDir: "${outdir}/pipeline_info",
            name:  'methylarray_software_'  + 'mqc_'  + 'versions.yml',
            sort: true,
            newLine: true
        )

    //
    // One report and one MultiQC per method; with several methods, each method has its own
    // folder in the output directory and the comparison has another one
    //
    def reports = methods.size() > 1 ? methods + 'comparison' : methods
    def ch_reports = channel.fromList(reports)
    def ch_summary_params = paramsSummaryMap(workflow, parameters_schema: "nextflow_schema.json")
    def ch_workflow_summary = channel.value(paramsSummaryMultiqc(ch_summary_params)).collectFile(name: 'workflow_summary_mqc.yaml')
    def ch_multiqc_custom_methods_description = multiqc_methods_description
        ? file(multiqc_methods_description, checkIfExists: true)
        : file("${projectDir}/assets/methods_description_template.yml", checkIfExists: true)
    def ch_methods_description = reports.inject(channel.empty()) { files, report ->
        files.mix(channel.value(methodsDescriptionText(ch_multiqc_custom_methods_description, report == 'comparison' ? methods : [ report ]))
            .collectFile(name: 'methods_description_mqc.yaml', sort: true)
            .map { f -> [ report, f ] })
    }
    ch_report_files = ch_report_files.mix(channel.fromList(methods).combine(ch_shared_report_files))
    ch_multiqc_files = ch_multiqc_files.mix(channel.fromList(methods).combine(ch_shared_multiqc_files))

    //
    // MODULE: HTML report (Quarto) from the result tables, versions, methods and parameters
    //
    if (!params.skip_report) {
        def ch_params_json = reports.inject(channel.empty()) { files, report ->
            def values = params.collectEntries { name, value -> [ name, value?.toString() ] }
            values += [ pipeline_version: workflow.manifest.version ] + (report in methods ? [ preprocessing: report ] : [:])
            files.mix(channel.value(groovy.json.JsonOutput.toJson(values)).collectFile(name: 'params.json').map { f -> [ report, f ] })
        }
        REPORT_QUARTO(
            ch_report_files
                .mix(ch_reports.combine(ch_collated_versions), ch_methods_description, ch_params_json)
                .groupTuple()
                .map { report, files ->
                    def id = report == 'comparison' ? 'methods_comparison' : 'methylarray_report'
                    [ [ id: id, folder: reports.size() > 1 ? "${report}/" : '' ], file("${projectDir}/assets/report/${id}.qmd", checkIfExists: true), files ]
                }
        )
    }

    //
    // MODULE: MultiQC
    //
    MULTIQC(
        ch_multiqc_files
            .mix(ch_reports.combine(ch_collated_versions), ch_reports.combine(ch_workflow_summary), ch_methods_description)
            .groupTuple()
            .map { report, files ->
                [
                    [ id: 'methylarray', folder: reports.size() > 1 ? "${report}/" : '' ],
                    files.flatten(),
                    multiqc_config
                        ? file(multiqc_config, checkIfExists: true)
                        : file("${projectDir}/assets/multiqc_config.yml", checkIfExists: true),
                    multiqc_logo ? file(multiqc_logo, checkIfExists: true) : [],
                    [],
                    [],
                ]
            }
    )

    emit:
    multiqc_report = MULTIQC.out.report.map { _meta, report -> [report] }.toList() // channel: /path/to/multiqc_report.html
    versions       = ch_versions                 // channel: [ path(versions.yml) ]
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// The preprocessing QC tables of the other methods, as one list ([] with one method)
//
def otherTables(ch_qc, methods, method) {
    return methods.size() == 1
        ? channel.value([])
        : ch_qc.filter { meta, _qc -> meta.id != method }.map { _meta, qc -> qc }.toSortedList { a, b -> a.name <=> b.name }
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
