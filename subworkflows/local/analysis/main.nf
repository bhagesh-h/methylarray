//
// The analysis of the arrays of one preprocessing method, from the sample QC to
// the gene set enrichment. With --preprocessing parallel it runs once per method.
//

include { SAMPLE_QC            } from '../sample_qc'
include { PROBE_FILTER         } from '../probe_filter'
include { CELL_COMPOSITION     } from '../cell_composition'
include { CLOCKS               } from '../clocks'
include { DNAM_SCORE           } from '../dnam_scores'
include { EXPLORATION          } from '../exploration'
include { EWAS                 } from '../ewas'
include { EWAS_LOOKUP          } from '../../../modules/local/ewas/lookup'
include { DMR                  } from '../dmr'
include { ENRICHMENT           } from '../enrichment'
include { EXPORT_GEO           } from '../../../modules/local/export/geo'
include { ANCESTRY_PCS         } from '../../../modules/local/ancestry/pcs'
include { REFACTOR_COMPONENTS  } from '../../../modules/local/refactor/components'
include { BIOMARKERS_ASSOCIATE } from '../../../modules/local/biomarkers/associate'
include { BIOMARKERS_OUTCOMES  } from '../../../modules/local/biomarkers/outcomes'
include { BIOMARKERS_GENOTYPES } from '../../../modules/local/biomarkers/genotypes'
include { BIOMARKERS_MEDIATION } from '../../../modules/local/biomarkers/mediation'
include { sampleTable          } from '../utils_nfcore_methylarray_pipeline'

workflow ANALYSIS {

    take:
    method              // string: preprocessing method
    ch_route_se         // channel: [ meta, SummarizedExperiment directory ] of the preprocessing method
    ch_preprocessing_qc // channel: QC table of the preprocessing method
    ch_other_qc         // channel: list of the QC tables of the other preprocessing methods, or []
    ch_samplesheet      // channel: [ meta, idat_red, idat_grn ] for every array, including excluded ones and those with unreadable IDAT files (meta.idat_error)
    ch_phenotypes       // channel: phenotype table, or []
    ch_models           // channel: one map per validated model (empty without --models)
    ch_ewastools_qc     // channel: ewastools QC table, or []
    ch_snp_conflicts    // channel: ewastools identity conflicts, or []
    ch_snp_genotypes    // channel: genotypes of the arrays at the SNP probes, or []
    ch_controls         // channel: control-probe intensities, or []
    ch_annotation       // channel: probe annotation table
    ch_meqtl_cpgs       // channel: CpGs with a cis-meQTL, or [] without --meqtl
    ch_celltypes        // channel: methylation of purified cell types, or []
    ch_kycg_cache       // channel: KnowYourCG knowledgebase directory (empty when not used)

    main:
    def ch_multiqc_files = channel.empty()
    def ch_report_files = channel.empty()
    def ch_arrays = ch_samplesheet.filter { meta, _idat_red, _idat_grn -> !meta.exclude && !meta.idat_error }

    //
    // SUBWORKFLOW: Sample QC
    //
    SAMPLE_QC(method, ch_samplesheet, ch_preprocessing_qc, ch_other_qc, ch_ewastools_qc, ch_snp_conflicts)
    ch_multiqc_files = ch_multiqc_files.mix(SAMPLE_QC.out.multiqc.map { _meta, files -> files }.flatten())
    ch_report_files = ch_report_files.mix(SAMPLE_QC.out.qc.map { _meta, qc -> qc })

    //
    // SUBWORKFLOW: Probe filtering
    //
    PROBE_FILTER(ch_route_se, SAMPLE_QC.out.retained, ch_annotation, params.exclude_probes)
    ch_multiqc_files = ch_multiqc_files.mix(PROBE_FILTER.out.multiqc.map { _meta, table -> table })
    ch_report_files = ch_report_files.mix(PROBE_FILTER.out.attrition.map { _meta, table -> table }, PROBE_FILTER.out.exclusions.map { _meta, table -> table },
        PROBE_FILTER.out.snp_like.map { _meta, table -> table }, PROBE_FILTER.out.snp_like_histogram.map { _meta, table -> table })

    //
    // SUBWORKFLOW: Blood cell-type composition
    //
    def ch_cell_fractions = channel.value([])
    if (params.tissue == 'blood') {
        CELL_COMPOSITION(PROBE_FILTER.out.se, ch_annotation, params.skip_idol ? null : params.idol_reference)
        ch_cell_fractions = CELL_COMPOSITION.out.fractions.map { _meta, fractions -> fractions }
        ch_multiqc_files = ch_multiqc_files.mix(CELL_COMPOSITION.out.multiqc.map { _meta, table -> table })
        ch_report_files = ch_report_files.mix(CELL_COMPOSITION.out.fractions.map { _meta, f -> f }, CELL_COMPOSITION.out.coverage.map { _meta, f -> f },
            CELL_COMPOSITION.out.idol.map { _meta, f -> f })
    }

    //
    // SUBWORKFLOW: Epigenetic clocks
    //
    def ch_clocks = channel.value([])
    def ch_clocks_weights = channel.value([])
    def ch_clocks_robust = channel.value([])
    if (!params.skip_clocks) {
        CLOCKS(ch_arrays, PROBE_FILTER.out.se, SAMPLE_QC.out.retained, ch_annotation, ch_cell_fractions, ch_meqtl_cpgs,
            params.dnamethyage_source, params.dunedinpace_source)
        ch_clocks = CLOCKS.out.clocks.map { _meta, f -> f }
        ch_clocks_weights = CLOCKS.out.weights.map { _meta, f -> f }
        if (params.meqtl) {
            ch_report_files = ch_report_files.mix(CLOCKS.out.robust.map { _meta, f -> f })
            // optional output: an empty channel would hold back every step that combines it
            ch_clocks_robust = CLOCKS.out.robust.map { _meta, f -> f }.ifEmpty([])
        }
        ch_multiqc_files = ch_multiqc_files.mix(CLOCKS.out.multiqc.map { _meta, table -> table })
        ch_report_files = ch_report_files.mix(CLOCKS.out.clocks.map { _meta, f -> f }, CLOCKS.out.coverage.map { _meta, f -> f },
            CLOCKS.out.weights.map { _meta, f -> f })
    }

    //
    // SUBWORKFLOW: DNA methylation scores (smoking, alcohol, BMI, IL-6) and CpG signatures (--cpg_signatures)
    //
    def ch_dnam_scores = channel.value([])
    def ch_scores_weights = channel.value([])
    def ch_signatures = channel.value([])
    if (!params.skip_dnam_scores || params.cpg_signatures) {
        DNAM_SCORE(ch_route_se, SAMPLE_QC.out.retained, ch_annotation, PROBE_FILTER.out.exclusions, ch_cell_fractions,
            params.skip_dnam_scores, params.cpg_signatures)
        if (!params.skip_dnam_scores) {
            ch_dnam_scores = DNAM_SCORE.out.scores.map { _meta, scores -> scores }
            ch_scores_weights = DNAM_SCORE.out.weights.map { _meta, f -> f }
        }
        if (params.cpg_signatures) {
            ch_signatures = DNAM_SCORE.out.signatures.map { _meta, f -> f }
        }
        ch_multiqc_files = ch_multiqc_files.mix(DNAM_SCORE.out.multiqc.map { _meta, table -> table })
        ch_report_files = ch_report_files.mix(DNAM_SCORE.out.scores.map { _meta, f -> f }, DNAM_SCORE.out.coverage.map { _meta, f -> f },
            DNAM_SCORE.out.weights.map { _meta, f -> f }, DNAM_SCORE.out.signatures_summary.map { _meta, f -> f })
    }

    //
    // SUBWORKFLOW: Exploratory analysis (control-probe PCs, PCA associations)
    //
    EXPLORATION(ch_arrays, PROBE_FILTER.out.se, SAMPLE_QC.out.qc, ch_controls, ch_cell_fractions, ch_phenotypes, params.skip_variance_partition)
    ch_multiqc_files = ch_multiqc_files.mix(EXPLORATION.out.multiqc)
    ch_report_files = ch_report_files.mix(EXPLORATION.out.variance.map { _meta, f -> f }, EXPLORATION.out.associations.map { _meta, f -> f },
        EXPLORATION.out.scores.map { _meta, f -> f }, EXPLORATION.out.outliers.map { _meta, f -> f }, EXPLORATION.out.variance_partition)

    //
    // MODULE: Reference-free components of the cell composition (ReFACTor), for tissues without a
    // cell-type reference, or on request. The models read them with the cell fractions
    //
    def ch_cell_covariates = ch_cell_fractions
    if (params.tissue != 'blood' || params.refactor) {
        REFACTOR_COMPONENTS(
            PROBE_FILTER.out.se
                .combine(sampleTable(ch_arrays, false))
                .combine(SAMPLE_QC.out.qc.map { _meta, qc -> qc })
                .combine(EXPLORATION.out.ctrl_pcs.map { _meta, pcs -> pcs })
                .combine(ch_cell_fractions.map { f -> [ f ] })
                .map { meta, se, samples, qc, ctrl_pcs, cells -> [ meta, se, samples, qc, ctrl_pcs, cells ] }
        )
        ch_cell_covariates = REFACTOR_COMPONENTS.out.covariates.map { _meta, f -> f }
        ch_report_files = ch_report_files.mix(REFACTOR_COMPONENTS.out.components.map { _meta, f -> f }, REFACTOR_COMPONENTS.out.associations.map { _meta, f -> f },
            REFACTOR_COMPONENTS.out.summary.map { _meta, f -> f })
    }

    //
    // MODULE: Genetic ancestry PCs from the SNP CpGs and rs probes (EpiAnceR+ approach)
    //
    def ch_ancestry_pcs = channel.value([])
    if (!params.skip_ancestry) {
        ANCESTRY_PCS(
            ch_route_se
                .combine(ch_annotation)
                .combine(sampleTable(ch_arrays, false))
                .combine(SAMPLE_QC.out.qc.map { _meta, qc -> qc })
                .combine(EXPLORATION.out.ctrl_pcs.map { _meta, pcs -> pcs })
                .combine(ch_cell_fractions.map { f -> [ f ] })
                .combine(ch_phenotypes.map { f -> [ f ] })
                .map { meta, se, annotation, samples, qc, ctrl_pcs, cells, phenotypes -> [ meta, se, annotation, samples, qc, ctrl_pcs, cells, phenotypes ] }
        )
        ch_ancestry_pcs = ANCESTRY_PCS.out.pcs.map { _meta, f -> f }
        ch_multiqc_files = ch_multiqc_files.mix(ANCESTRY_PCS.out.multiqc.map { _meta, files -> files }.flatten())
        ch_report_files = ch_report_files.mix(ANCESTRY_PCS.out.pcs.map { _meta, f -> f }, ANCESTRY_PCS.out.variance.map { _meta, f -> f },
            ANCESTRY_PCS.out.summary.map { _meta, f -> f }, ANCESTRY_PCS.out.associations.map { _meta, f -> f })
    }

    //
    // MODULE: clocks, scores and cell fractions against each other, the batches and the phenotypes
    //
    if (!params.skip_clocks || !params.skip_dnam_scores || params.cpg_signatures) {
        BIOMARKERS_ASSOCIATE(
            sampleTable(ch_arrays, false)
                .combine(SAMPLE_QC.out.qc.map { _meta, qc -> qc })
                .combine(ch_clocks.map { f -> [ f ] })
                .combine(ch_cell_fractions.map { f -> [ f ] })
                .combine(ch_dnam_scores.map { f -> [ f ] })
                .combine(ch_phenotypes.map { f -> [ f ] })
                .combine(ch_ancestry_pcs.map { f -> [ f ] })
                .combine(ch_clocks_robust.map { f -> [ f ] })
                .combine(ch_signatures.map { f -> [ f ] })
                .map { samples, qc, clocks, cells, scores, phenotypes, ancestry, robust, signatures ->
                    [ [ id: 'biomarkers' ], samples, qc, clocks, cells, scores, phenotypes, ancestry, robust, signatures ]
                }
        )
        ch_multiqc_files = ch_multiqc_files.mix(BIOMARKERS_ASSOCIATE.out.multiqc.map { _meta, files -> files }.flatten())
        def ch_biomarker_tables = BIOMARKERS_ASSOCIATE.out.agreement
            .mix(BIOMARKERS_ASSOCIATE.out.cells_measures, BIOMARKERS_ASSOCIATE.out.cells_phenotypes, BIOMARKERS_ASSOCIATE.out.batch,
                BIOMARKERS_ASSOCIATE.out.phenotypes, BIOMARKERS_ASSOCIATE.out.quartiles, BIOMARKERS_ASSOCIATE.out.contamination,
                BIOMARKERS_ASSOCIATE.out.ancestry, BIOMARKERS_ASSOCIATE.out.robust, BIOMARKERS_ASSOCIATE.out.missing, BIOMARKERS_ASSOCIATE.out.sex,
                BIOMARKERS_ASSOCIATE.out.sex_groups)
            .map { _meta, f -> f }
        ch_report_files = ch_report_files.mix(ch_biomarker_tables)

        //
        // MODULE: phenotypes of a declared type as outcomes, and the named mediation models
        //
        if (params.phenotype_types) {
            BIOMARKERS_OUTCOMES(BIOMARKERS_ASSOCIATE.out.values.combine(ch_phenotypes))
            ch_multiqc_files = ch_multiqc_files.mix(BIOMARKERS_OUTCOMES.out.multiqc.map { _meta, f -> f })
            ch_report_files = ch_report_files.mix(BIOMARKERS_OUTCOMES.out.outcomes.map { _meta, f -> f }, BIOMARKERS_OUTCOMES.out.survival.map { _meta, f -> f })
        }
        if (params.mediation) {
            BIOMARKERS_MEDIATION(BIOMARKERS_ASSOCIATE.out.values.combine(ch_phenotypes).combine(channel.value(file(params.mediation, checkIfExists: true))))
            ch_report_files = ch_report_files.mix(BIOMARKERS_MEDIATION.out.mediation.map { _meta, f -> f })
        }

        //
        // MODULE: genotypes of the SNP probes against the clocks and scores
        //
        if (params.snp_associations) {
            BIOMARKERS_GENOTYPES(BIOMARKERS_ASSOCIATE.out.values.combine(ch_snp_genotypes).combine(ch_ancestry_pcs.map { f -> [ f ] }))
            ch_report_files = ch_report_files.mix(BIOMARKERS_GENOTYPES.out.associations.map { _meta, f -> f }, BIOMARKERS_GENOTYPES.out.summary.map { _meta, f -> f })
        }
    }

    //
    // SUBWORKFLOW: Epigenome-wide association, one model per entry of --models
    //
    EWAS(ch_models, ch_arrays, PROBE_FILTER.out.se, SAMPLE_QC.out.qc, ch_phenotypes, ch_cell_covariates,
        EXPLORATION.out.ctrl_pcs.map { _meta, ctrl_pcs -> ctrl_pcs }, ch_ancestry_pcs, ch_dnam_scores, ch_meqtl_cpgs)
    ch_multiqc_files = ch_multiqc_files.mix(EWAS.out.multiqc)
    ch_report_files = ch_report_files.mix(EWAS.out.summary, EWAS.out.stats.map { _meta, f -> f }, EWAS.out.top.map { _meta, f -> f },
        EWAS.out.design_check.map { _meta, f -> f }, EWAS.out.cells.map { _meta, f -> f }, EWAS.out.cells_summary, EWAS.out.meqtl,
        EWAS.out.characteristics.map { _meta, f -> f }, EWAS.out.missing.map { _meta, f -> f }, EWAS.out.comparison,
        EWAS.out.options.map { _meta, files -> files }.flatten())

    //
    // MODULE: the hits of every model against the CpGs of the clocks and scores, an
    // external study (--external_ewas), CpG sets (--cpg_sets), gene expression (--eqtm)
    // and purified cell types (--cell_type_reference)
    //
    EWAS_LOOKUP(
        EWAS.out.stats
            .combine(ch_annotation)
            .combine(ch_clocks_weights.map { f -> [ f ] })
            .combine(ch_scores_weights.map { f -> [ f ] })
            .combine(ch_celltypes.map { f -> [ f ] })
            .map { meta, stats, annotation, clocks, scores, celltypes ->
                [
                    meta, stats, annotation, clocks, scores,
                    params.external_ewas ? file(params.external_ewas, checkIfExists: true) : [],
                    params.cpg_sets ? file(params.cpg_sets, checkIfExists: true) : [],
                    params.eqtm ? file(params.eqtm, checkIfExists: true) : [],
                    celltypes,
                ]
            }
    )
    ch_report_files = ch_report_files.mix(EWAS_LOOKUP.out.sets.map { _meta, f -> f }, EWAS_LOOKUP.out.external.map { _meta, f -> f },
        EWAS_LOOKUP.out.external_cpgs.map { _meta, f -> f }, EWAS_LOOKUP.out.eqtm.map { _meta, f -> f }, EWAS_LOOKUP.out.eqtm_summary.map { _meta, f -> f },
        EWAS_LOOKUP.out.celltypes.map { _meta, f -> f }, EWAS_LOOKUP.out.celltypes_levels.map { _meta, f -> f }, EWAS_LOOKUP.out.celltypes_cpgs.map { _meta, f -> f })

    //
    // SUBWORKFLOW: Differentially methylated regions of every model
    //
    if (!params.skip_dmr) {
        DMR(EWAS.out.stats, EWAS.out.resolved, PROBE_FILTER.out.se, params.dmrff_source)
        ch_report_files = ch_report_files.mix(DMR.out.consensus.map { _meta, f -> f }, DMR.out.summary.map { _meta, f -> f })
        ch_multiqc_files = ch_multiqc_files.mix(DMR.out.multiqc.map { _meta, f -> f })
    }

    //
    // SUBWORKFLOW: Gene set enrichment of every model
    //
    if (!params.skip_enrichment) {
        ENRICHMENT(EWAS.out.stats, EWAS.out.resolved, EWAS_LOOKUP.out.eqtm_genes, params.gene_set_gmts, ch_annotation, params.skip_kycg, ch_kycg_cache)
        ch_report_files = ch_report_files.mix(ENRICHMENT.out.enrichment.map { _meta, f -> f }, ENRICHMENT.out.summary.map { _meta, f -> f }, ENRICHMENT.out.kycg.map { _meta, f -> f },
            ENRICHMENT.out.egenes.map { _meta, f -> f }, ENRICHMENT.out.egenes_sum.map { _meta, f -> f })
        ch_multiqc_files = ch_multiqc_files.mix(ENRICHMENT.out.multiqc.map { _meta, f -> f }, ENRICHMENT.out.kycg_mqc.map { _meta, f -> f })
    }

    //
    // MODULE: GEO submission files (opt-in)
    //
    if (params.export_geo) {
        EXPORT_GEO(
            ch_route_se
                .combine(sampleTable(ch_arrays, true))
                .combine(ch_arrays.map { _meta, idat_red, idat_grn -> [ idat_red, idat_grn ] }.collect().map { idats -> [ idats ] })
                .combine(SAMPLE_QC.out.retained.map { _meta, retained -> retained })
                .map { meta, se, samples, idats, retained -> [ meta, samples, idats, se, retained ] }
        )
    }

    emit:
    report_files  = ch_report_files  // channel: result tables for the report
    multiqc_files = ch_multiqc_files // channel: MultiQC custom content
    stats         = EWAS.out.stats   // channel: [ meta, full statistics per model ]
    results       = channel.empty()
        .mix(
            ch_route_se.map { _meta, f -> [ method, 'route', f ] },
            PROBE_FILTER.out.se.map { _meta, f -> [ method, 'filtered', f ] },
            PROBE_FILTER.out.attrition.map { _meta, f -> [ method, 'attrition', f ] },
            SAMPLE_QC.out.qc.map { _meta, f -> [ method, 'sample_qc', f ] },
            ch_cell_fractions.filter { f -> f }.map { f -> [ method, 'cells', f ] },
            ch_clocks.filter { f -> f }.map { f -> [ method, 'clocks', f ] },
            ch_dnam_scores.filter { f -> f }.map { f -> [ method, 'scores', f ] },
            ch_signatures.filter { f -> f }.map { f -> [ method, 'signatures', f ] }
        )                            // channel: [ method, kind, file ], for the comparison of the methods
}
