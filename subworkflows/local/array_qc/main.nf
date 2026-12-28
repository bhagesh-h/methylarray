//
// Array QC with ewastools, from the raw intensities: control metrics, sex, SNP
// genotypes and relatedness, and the comparison with external genotypes. It does
// not depend on the preprocessing method, so it runs once.
//

include { EWASTOOLS_QC } from '../../../modules/local/ewastools/qc'
include { sampleTable  } from '../utils_nfcore_methylarray_pipeline'

workflow ARRAY_QC {

    take:
    ch_arrays        // channel: [ meta, idat_red, idat_grn ] of the processed arrays
    ewastools_source // string: ewastools source tarball (URL or path)
    genotypes        // string: VCF file with the genotypes of the individuals (URL or path), or null
    snp_annotation   // string: Zhou lab EPIC v2 annotation of the SNP probes (URL or path)

    main:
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

    emit:
    qc        = EWASTOOLS_QC.out.qc.map { _meta, qc -> qc }                      // channel: ewastools QC table
    conflicts = EWASTOOLS_QC.out.conflicts.map { _meta, conflicts -> conflicts } // channel: identity conflicts
    controls  = EWASTOOLS_QC.out.controls.map { _meta, controls -> controls }    // channel: control-probe intensities
    genotypes = EWASTOOLS_QC.out.genotypes.map { _meta, calls -> calls }         // channel: genotypes of the arrays at the SNP probes
    snp       = EWASTOOLS_QC.out.snp_summary
        .mix(EWASTOOLS_QC.out.snp_histograms, EWASTOOLS_QC.out.relatedness, EWASTOOLS_QC.out.relatedness_summary)
        .map { _meta, f -> f }                                                   // channel: SNP summary, histograms and relatedness
    multiqc   = EWASTOOLS_QC.out.multiqc.map { _meta, f -> f }.flatten()         // channel: MultiQC SNP, relatedness and genotype tables
}
