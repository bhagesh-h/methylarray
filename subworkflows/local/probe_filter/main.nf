//
// Probe filtering of the arrays that passed sample QC
//

include { PROBES_FILTER } from '../../../modules/local/probes/filter'

workflow PROBE_FILTER {

    take:
    ch_se          // channel: [ meta, SummarizedExperiment directory ] of the preprocessing route
    ch_retained    // channel: [ meta, list of the arrays that passed sample QC ]
    ch_annotation  // channel: probe annotation table
    exclude_probes // string: list of probes or CpGs to remove (URL or path), or null

    main:
    PROBES_FILTER(
        ch_se
            .combine(ch_retained.map { _meta, retained -> retained })
            .combine(ch_annotation)
            .map { meta, se, retained, annotation -> [ meta, se, retained, annotation, exclude_probes ? file(exclude_probes, checkIfExists: true) : [] ] }
    )

    emit:
    se             = PROBES_FILTER.out.se             // channel: [ meta, filtered SummarizedExperiment, collapsed to CpGs ]
    se_uncollapsed = PROBES_FILTER.out.se_uncollapsed // channel: [ meta, filtered SummarizedExperiment, one row per probe ]
    attrition      = PROBES_FILTER.out.attrition      // channel: [ meta, probe attrition table ]
    exclusions     = PROBES_FILTER.out.exclusions     // channel: [ meta, removed probes with their reasons ]
    snp_like       = PROBES_FILTER.out.snp_like       // channel: [ meta, CpGs with betas like the genotypes of a SNP ]
    snp_like_histogram = PROBES_FILTER.out.snp_like_histogram // channel: [ meta, arrays per beta bin for six of them ]
    multiqc        = PROBES_FILTER.out.multiqc        // channel: [ meta, MultiQC custom content ]
}
