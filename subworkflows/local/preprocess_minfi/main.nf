//
// minfi-based preprocessing (methods minfi, enmix and combined): all arrays are
// read together and written to one HDF5-backed SummarizedExperiment per method
//

include { MINFI_PREPROCESS } from '../../../modules/local/minfi/preprocess'
include { sampleTable      } from '../utils_nfcore_methylarray_pipeline'

workflow PREPROCESS_MINFI {

    take:
    ch_arrays    // channel: [ meta, idat_red, idat_grn ]
    methods      // list: one or more of minfi, enmix and combined
    ch_sesame_se // channel: SeSAMe SummarizedExperiment directory, for combined

    main:
    def ch_samples = sampleTable(ch_arrays, true)
    def ch_idats = ch_arrays
        .map { _meta, idat_red, idat_grn -> [ idat_red, idat_grn ] }
        .collect()
        .map { files -> [ files ] }

    // Only combined waits for the SeSAMe result, whose masks it applies
    def ch_method = channel.fromList(methods - 'combined').map { method -> [ method, [] ] }
    if ('combined' in methods) {
        ch_method = ch_method.mix(ch_sesame_se.map { se -> [ 'combined', se ] })
    }

    MINFI_PREPROCESS(
        ch_samples
            .combine(ch_idats)
            .combine(ch_method)
            .map { samples, idats, method, sesame_se -> [ [ id: method ], samples, idats, sesame_se ] }
    )

    emit:
    se      = MINFI_PREPROCESS.out.se      // channel: [ meta, se directory ]
    qc      = MINFI_PREPROCESS.out.qc      // channel: [ meta, sample QC table ]
    multiqc = MINFI_PREPROCESS.out.multiqc // channel: [ meta, MultiQC general statistics ]
}
