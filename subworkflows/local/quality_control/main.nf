//
// Quality of the assays (M05). Every check reads the same values and only reports, so
// the order of the checks does not matter and nothing is removed here
//

include { NPX_ASSAYQC } from '../../../modules/local/npx/assayqc'

workflow QUALITY_CONTROL {

    take:
    ch_npx           // channel: [ val(meta), path(parquet) ], values with the columns lod and below_lod
    ch_detectability // channel: [ val(meta), path(tsv) ]

    main:
    NPX_ASSAYQC(ch_npx.join(ch_detectability, failOnMismatch: true, failOnDuplicate: true))

    emit:
    assay_metrics = NPX_ASSAYQC.out.metrics // channel: [ val(meta), path(tsv) ]
    flags         = NPX_ASSAYQC.out.flags   // channel: [ val(meta), path(tsv) ]
    multiqc       = NPX_ASSAYQC.out.multiqc // channel: [ val(meta), path(tsv) ]
}
