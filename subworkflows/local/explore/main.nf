//
// Data object, principal components, variance shares and export (M13, M14, M21), and groups of proteins that rise and fall
// together (M29). The groups are found without the traits, and then tested with the same models as the proteins
//

include { NPX_ASSOCIATION as GROUP_ASSOCIATION } from '../../../modules/local/npx/association'
include { NPX_EXPLORE                          } from '../../../modules/local/npx/explore'
include { NPX_MODULES                          } from '../../../modules/local/npx/modules'

workflow EXPLORE {

    take:
    ch_npx       // channel: [ val(meta), path(parquet) ], one element per analysis
    ch_samples   // channel: [ val(meta), path(tsv) ], matched sample tables, can be empty
    ch_sample_qc // channel: [ val(meta), path(tsv) ]
    models       // channel: value, list of the models as maps, empty without models
    skip_modules // boolean: do not look for groups of proteins

    main:
    // The tables of all datasets in a fixed order, so that -resume works
    def ch_tables = [ch_samples, ch_sample_qc].collect { tables ->
        tables.map { _meta, table -> table }.toSortedList { a, b -> a.name <=> b.name }
    }
    def ch_traits = models.map { entries ->
        entries.collectMany { model -> [model.trait_type == 'survival' ? null : model.trait, model.stratify_by, model.interaction] + (model.covariates ?: []) }
            .findAll { name -> name && !name.startsWith('@') }
            .unique()
    }
    NPX_EXPLORE(ch_npx.map { meta, npx -> [meta.subMap('id'), npx] }, ch_tables[0], ch_tables[1], ch_traits)

    def ch_groups = channel.empty()
    def ch_group_results = channel.empty()
    if (!skip_modules) {
        NPX_MODULES(NPX_EXPLORE.out.experiment)
        ch_groups = NPX_MODULES.out.modules
        def ch_joint = models.flatMap { entries -> entries.findAll { model -> model.strategy != 'meta' } }
        GROUP_ASSOCIATION(NPX_MODULES.out.npx.combine(ch_joint), ch_tables[0], ch_tables[1], [])
        ch_group_results = GROUP_ASSOCIATION.out.results
    }

    emit:
    experiment    = NPX_EXPLORE.out.experiment // channel: [ val(meta), path(rds) ]
    matrix        = NPX_EXPLORE.out.matrix     // channel: [ val(meta), path(tsv) ]
    samples       = NPX_EXPLORE.out.samples    // channel: [ val(meta), path(tsv) ]
    features      = NPX_EXPLORE.out.features   // channel: [ val(meta), path(tsv) ]
    pca           = NPX_EXPLORE.out.pca        // channel: [ val(meta), path(tsv) ]
    pca_traits    = NPX_EXPLORE.out.pca_traits // channel: [ val(meta), path(tsv) ]
    variance      = NPX_EXPLORE.out.variance   // channel: [ val(meta), path(tsv) ]
    groups        = ch_groups                  // channel: [ val(meta), path(tsv) ]
    group_results = ch_group_results           // channel: [ val(meta), val(model), path(tsv) ]
}
