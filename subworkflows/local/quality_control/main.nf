//
// Quality of the assays (M05) and the samples (M06). Every check reads the same values and
// only reports, so the order of the checks does not matter and nothing is removed here
//

include { NPX_ASSAYQC  } from '../../../modules/local/npx/assayqc'
include { NPX_SAMPLEQC } from '../../../modules/local/npx/sampleqc'

workflow QUALITY_CONTROL {

    take:
    ch_npx           // channel: [ val(meta), path(parquet) ], values with the columns lod and below_lod
    ch_detectability // channel: [ val(meta), path(tsv) ]

    main:
    def ch_input = ch_npx.join(ch_detectability, failOnMismatch: true, failOnDuplicate: true)

    NPX_ASSAYQC(ch_input)
    NPX_SAMPLEQC(ch_input)

    emit:
    assay_metrics  = NPX_ASSAYQC.out.metrics                               // channel: [ val(meta), path(tsv) ]
    sample_metrics = NPX_SAMPLEQC.out.metrics                              // channel: [ val(meta), path(tsv) ]
    flags          = NPX_ASSAYQC.out.flags.mix(NPX_SAMPLEQC.out.flags)     // channel: [ val(meta), path(tsv) ], one per check
    multiqc        = NPX_ASSAYQC.out.multiqc.mix(NPX_SAMPLEQC.out.multiqc) // channel: [ val(meta), path(tsv) ]
}
