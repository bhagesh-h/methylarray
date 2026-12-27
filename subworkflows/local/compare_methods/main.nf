//
// Comparison of the preprocessing methods that ran side by side (--preprocessing
// parallel): beta values, probes, replicates, sample QC, cell fractions, clocks
// and scores, and the results of every association model
//

include { METHODS_CONCORDANCE } from '../../../modules/local/methods/concordance'
include { METHODS_EWAS        } from '../../../modules/local/methods/ewas'

workflow COMPARE_METHODS {

    take:
    methods    // list: the methods, in the order of the tables
    ch_results // channel: [ method, kind, file ]
    ch_stats   // channel: [ method, meta, EWAS statistics ] per method and model

    main:
    METHODS_CONCORDANCE(
        ch_results
            .toSortedList { a, b -> methods.indexOf(a[0]) <=> methods.indexOf(b[0]) ?: a[1] <=> b[1] }
            .map { rows -> [ [ id: 'methods' ], rows.collect { method, kind, _f -> "${method}:${kind}" }, rows.collect { _method, _kind, f -> f } ] }
    )

    // A model that only one method could test has nothing to compare
    METHODS_EWAS(
        ch_stats
            .map { method, meta, stats -> [ meta, [ method, stats ] ] }
            .groupTuple()
            .filter { _meta, rows -> rows.size() > 1 }
            .map { meta, rows ->
                def sorted = rows.sort(false) { row -> methods.indexOf(row[0]) }
                [ meta, sorted.collect { row -> row[0] }, sorted.collect { row -> row[1] } ]
            }
    )

    emit:
    report_files  = METHODS_CONCORDANCE.out.tables.mix(METHODS_EWAS.out.tables).map { _meta, files -> files }.flatten()   // channel: tables of the comparison
    multiqc_files = METHODS_CONCORDANCE.out.multiqc.mix(METHODS_EWAS.out.multiqc).map { _meta, files -> files }.flatten() // channel: MultiQC custom content
}
