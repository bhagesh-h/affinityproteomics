//
// Differences between the plates of a dataset (M09). By default the normalisation of the vendor is kept, and the plates are only
// compared. With intensity normalisation OlinkAnalyze calculates the shifts, and NPX_NORMALISE applies them if they can be trusted
//

include { NPX_NORMALISE          } from '../../../modules/local/npx/normalise'
include { OLINKANALYZE_INTENSITY } from '../../../modules/local/olinkanalyze/intensity'

workflow NORMALISE {

    take:
    ch_npx               // channel: [ val(meta), path(parquet) ], values with the column use
    ch_samples           // channel: [ val(meta), path(tsv) ], matched sample tables, only for datasets that are in the sample table
    traits               //    list: columns of the sample table with their type, for example 'group:categorical'
    within_normalisation //  string: none or intensity

    main:
    def ch_shifts = channel.empty()
    if (within_normalisation == 'intensity') {
        OLINKANALYZE_INTENSITY(ch_npx)
        ch_shifts = OLINKANALYZE_INTENSITY.out.shifts
    }

    NPX_NORMALISE(
        ch_npx
            .join(ch_shifts, remainder: true)
            .join(ch_samples, remainder: true)
            .map { meta, npx, shifts, samples -> [meta, npx, shifts ?: [], samples ?: []] },
        traits
    )

    emit:
    npx     = NPX_NORMALISE.out.npx     // channel: [ val(meta), path(parquet) ], with the column plate_shift
    effects = NPX_NORMALISE.out.effects // channel: [ val(meta), path(tsv) ]
    balance = NPX_NORMALISE.out.balance // channel: [ val(meta), path(tsv) ]
    multiqc = NPX_NORMALISE.out.multiqc // channel: [ val(meta), path(tsv) ]
}
