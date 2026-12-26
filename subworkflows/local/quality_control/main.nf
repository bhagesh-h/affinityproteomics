//
// Quality of the assays (M05) and the samples (M06), and identity of the samples (M07). Every check reads the same values and
// only reports, so the order of the checks does not matter. The summary (M08) applies the chosen actions to all findings together
//

include { NPX_ASSAYQC           } from '../../../modules/local/npx/assayqc'
include { NPX_IDENTITY          } from '../../../modules/local/npx/identity'
include { NPX_QCSUMMARY         } from '../../../modules/local/npx/qcsummary'
include { NPX_SAMPLEQC          } from '../../../modules/local/npx/sampleqc'
include { OLINKANALYZE_CLEANNPX } from '../../../modules/local/olinkanalyze/cleannpx'

workflow QUALITY_CONTROL {

    take:
    ch_npx           // channel: [ val(meta), path(parquet) ], values with the columns lod and below_lod
    ch_detectability // channel: [ val(meta), path(tsv) ]
    ch_samples       // channel: [ val(meta), path(tsv) ], matched sample tables, only for datasets that are in the sample table

    main:
    def ch_input = ch_npx.join(ch_detectability, failOnMismatch: true, failOnDuplicate: true)

    NPX_ASSAYQC(ch_input)
    NPX_SAMPLEQC(ch_input)

    // Without a sample table only the haemolysis check is possible
    NPX_IDENTITY(
        ch_npx.join(ch_samples, remainder: true).map { meta, npx, samples -> [meta, npx, samples ?: []] },
        file("${projectDir}/assets/identity_markers.yml", checkIfExists: true)
    )

    // For comparison only: what the vendor package would keep
    def ch_platform = ch_npx.branch { meta, _npx ->
        olink: meta.platform == 'olink'
        other: true
    }
    OLINKANALYZE_CLEANNPX(ch_platform.olink)
    def ch_kept = OLINKANALYZE_CLEANNPX.out.kept.mix(ch_platform.other.map { meta, _npx -> [meta, []] })

    def ch_flags = NPX_ASSAYQC.out.flags
        .join(NPX_SAMPLEQC.out.flags, failOnMismatch: true, failOnDuplicate: true)
        .join(NPX_IDENTITY.out.flags, failOnMismatch: true, failOnDuplicate: true)
        .map { meta, assays, sample_flags, identity -> [meta, [assays, sample_flags, identity]] }
    NPX_QCSUMMARY(
        ch_npx
            .join(NPX_ASSAYQC.out.metrics, failOnMismatch: true, failOnDuplicate: true)
            .join(NPX_SAMPLEQC.out.metrics, failOnMismatch: true, failOnDuplicate: true)
            .join(NPX_IDENTITY.out.identity, failOnMismatch: true, failOnDuplicate: true)
            .join(ch_flags, failOnMismatch: true, failOnDuplicate: true)
            .join(ch_kept, failOnMismatch: true, failOnDuplicate: true)
            .join(ch_samples, remainder: true)
            .map { entry -> entry[0..6] + [entry[7] ?: []] },
        file("${projectDir}/assets/qc_rules.yml", checkIfExists: true)
    )

    emit:
    npx            = NPX_QCSUMMARY.out.npx        // channel: [ val(meta), path(parquet) ], all values with the columns use and excluded_by
    samples        = NPX_QCSUMMARY.out.samples    // channel: [ val(meta), path(tsv) ]
    assays         = NPX_QCSUMMARY.out.assays     // channel: [ val(meta), path(tsv) ]
    findings       = NPX_QCSUMMARY.out.findings   // channel: [ val(meta), path(tsv) ]
    exclusions     = NPX_QCSUMMARY.out.exclusions // channel: [ val(meta), path(tsv) ]
    attrition      = NPX_QCSUMMARY.out.attrition  // channel: [ val(meta), path(tsv) ]
    assay_metrics  = NPX_ASSAYQC.out.metrics      // channel: [ val(meta), path(tsv) ]
    sample_metrics = NPX_SAMPLEQC.out.metrics     // channel: [ val(meta), path(tsv) ]
    identity       = NPX_IDENTITY.out.identity    // channel: [ val(meta), path(tsv) ]
    multiqc        = NPX_QCSUMMARY.out.multiqc.mix(NPX_ASSAYQC.out.multiqc, NPX_SAMPLEQC.out.multiqc, NPX_IDENTITY.out.multiqc) // channel: [ val(meta), path(tsv) ]
}
