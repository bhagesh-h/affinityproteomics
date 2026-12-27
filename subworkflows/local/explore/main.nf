//
// Data object, principal components, variance shares and export (M13, M14, M21), and groups of proteins that rise and fall
// together (M29). The groups are found without the traits, and then tested with the same models as the proteins
//

include { NPX_ASSOCIATION as GROUP_ASSOCIATION } from '../../../modules/local/npx/association'
include { NPX_EXPLORE                          } from '../../../modules/local/npx/explore'
include { NPX_MODULES                          } from '../../../modules/local/npx/modules'
include { NPX_VARIANCE                         } from '../../../modules/local/npx/variance'
include { unfinished                           } from '../utils_nfcore_affinityproteomics_pipeline'

workflow EXPLORE {

    take:
    ch_npx       // channel: [ val(meta), path(parquet) ], one element per analysis
    ch_samples   // channel: [ val(meta), path(tsv) ], matched sample tables, can be empty
    ch_sample_qc // channel: [ val(meta), path(tsv) ]
    ch_assay_qc  // channel: [ val(meta), path(tsv) ]
    models       // channel: value, list of the models as maps, empty without models
    skip_modules // boolean: do not look for groups of proteins

    main:
    // The tables of all datasets in a fixed order, so that -resume works
    def ch_tables = [ch_samples, ch_sample_qc, ch_assay_qc].collect { tables ->
        tables.map { _meta, table -> table }.toSortedList { a, b -> a.name <=> b.name }
    }
    def ch_traits = models.map { entries ->
        entries.collectMany { model -> [model.trait_type == 'survival' ? null : model.trait, model.stratify_by, model.interaction] + (model.covariates ?: []) }
            .findAll { name -> name && !name.startsWith('@') }
            .unique()
    }
    NPX_EXPLORE(ch_npx.map { meta, npx -> [meta.subMap('id'), npx] }, ch_tables[0], ch_tables[1], ch_traits, ch_tables[2])

    // Slow with many people, so only the report waits for it
    NPX_VARIANCE(NPX_EXPLORE.out.experiment, ch_traits)
    def ch_unfinished = unfinished('Share of the traits', 'NPX_VARIANCE', NPX_EXPLORE.out.experiment, NPX_VARIANCE.out.variance)

    def ch_groups = channel.empty()
    def ch_members = channel.empty()
    def ch_group_results = channel.empty()
    def ch_group_npx = channel.empty()
    if (!skip_modules) {
        NPX_MODULES(NPX_EXPLORE.out.experiment)
        ch_groups = NPX_MODULES.out.modules
        ch_members = NPX_MODULES.out.members
        ch_group_npx = NPX_MODULES.out.npx
        def ch_joint = models.flatMap { entries -> entries.findAll { model -> model.strategy != 'meta' } }
        def ch_input = NPX_MODULES.out.npx.combine(ch_joint)
        GROUP_ASSOCIATION(ch_input, ch_tables[0], ch_tables[1], [])
        ch_group_results = GROUP_ASSOCIATION.out.results
        ch_unfinished = ch_unfinished
            .mix(unfinished('Proteins that rise and fall together', 'NPX_MODULES', NPX_EXPLORE.out.experiment, NPX_MODULES.out.modules))
            .mix(unfinished('Models for the groups of proteins', 'GROUP_ASSOCIATION', ch_input, ch_group_results))
    }

    emit:
    experiment    = NPX_EXPLORE.out.experiment    // channel: [ val(meta), path(rds) ]
    matrix        = NPX_EXPLORE.out.matrix        // channel: [ val(meta), path(tsv) ]
    samples       = NPX_EXPLORE.out.samples       // channel: [ val(meta), path(tsv) ]
    features      = NPX_EXPLORE.out.features      // channel: [ val(meta), path(tsv) ]
    pca           = NPX_EXPLORE.out.pca           // channel: [ val(meta), path(tsv) ]
    pca_traits    = NPX_EXPLORE.out.pca_traits    // channel: [ val(meta), path(tsv) ]
    pca_stability = NPX_EXPLORE.out.pca_stability // channel: [ val(meta), path(tsv) ]
    variance      = NPX_VARIANCE.out.variance     // channel: [ val(meta), path(tsv) ]
    groups        = ch_groups                     // channel: [ val(meta), path(tsv) ]
    members       = ch_members                    // channel: [ val(meta), path(tsv) ]
    group_npx     = ch_group_npx                  // channel: [ val(meta), path(parquet) ]
    group_results = ch_group_results              // channel: [ val(meta), val(model), path(tsv) ]
    unfinished    = ch_unfinished                 // channel: [ val(what), val(step) ], tasks that stopped with an error
}
