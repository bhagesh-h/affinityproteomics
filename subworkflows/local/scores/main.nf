//
// One number per sample for each gene set (M31). Sets that the user chose before looking at the data are tested with the
// models. Sets that were found with the same data are only shown, because a new test of them would always look good
//

include { NPX_ASSOCIATION as SCORE_ASSOCIATION } from '../../../modules/local/npx/association'
include { NPX_CLOCKS                           } from '../../../modules/local/npx/clocks'
include { NPX_SCORES                           } from '../../../modules/local/npx/scores'

workflow SCORES {

    take:
    ch_values      // channel: [ val(meta), path(matrix), path(features), path(samples) ], one element per analysis
    ch_products    // channel: value, map with platform and product of each analysis
    ch_gene_sets   // channel: [ val(meta), val(model), path(tsv) or [] ], results of the gene set tests
    ch_collections // channel: value, GMT files of the gene set tests, can be []
    score_sets     //    list: GMT files with the sets that the user chose, or []
    score_models   //    path: published linear models, or []
    aging_clocks   //  string: names of published aging clocks, separated by commas, or null
    ch_samples     // channel: [ val(meta), path(tsv) ], matched sample tables
    ch_sample_qc   // channel: [ val(meta), path(tsv) ]
    models         // channel: value, list of the models as maps, empty without models

    main:
    // The tables of all datasets in a fixed order, so that -resume works
    def ch_tables = [ch_samples, ch_sample_qc].collect { tables ->
        tables.map { _meta, table -> table }.toSortedList { a, b -> a.name <=> b.name }
    }
    def ch_found = ch_gene_sets
        .filter { _meta, _model, table -> table }
        .map { meta, _model, table -> [meta, table] }
        .groupTuple()
        .map { meta, tables -> [meta, tables.sort { a, b -> a.name <=> b.name }] }
    // Results of joined datasets (analysis 'meta') have no values of their own
    def ch_input = ch_values
        .join(ch_found, remainder: true)
        .filter { entry -> entry[1] && (entry.size() > 4 && entry[4] || score_sets || score_models || aging_clocks) }
        .map { entry -> entry[0..3] + [entry.size() > 4 && entry[4] ? entry[4] : []] }
        .combine(ch_products)
        .map { meta, matrix, features, samples, found, products -> [meta + (products[meta.id] ?: [:]), matrix, features, samples, found] }
    def own_models = score_models ? [score_models] : []
    def ch_score_models = channel.value(own_models)
    if (aging_clocks) {
        NPX_CLOCKS(file("${projectDir}/assets/aging_clocks.yml", checkIfExists: true), aging_clocks)
        ch_score_models = NPX_CLOCKS.out.weights.map { weights -> own_models + [weights] }
    }
    NPX_SCORES(ch_input, score_sets, ch_collections, ch_score_models)
    def ch_joint = models.flatMap { entries -> entries.findAll { model -> model.strategy != 'meta' } }
    // Later steps know an analysis by its name only
    def ch_scores = NPX_SCORES.out.npx.map { meta, npx -> [meta.subMap('id'), npx] }
    SCORE_ASSOCIATION(ch_scores.combine(ch_joint), ch_tables[0], ch_tables[1], [])

    emit:
    sets    = NPX_SCORES.out.sets.map { meta, table -> [meta.subMap('id'), table] }   // channel: [ val(meta), path(tsv) ]
    scores  = NPX_SCORES.out.scores.map { meta, table -> [meta.subMap('id'), table] } // channel: [ val(meta), path(tsv) ]
    results = SCORE_ASSOCIATION.out.results                                           // channel: [ val(meta), val(model), path(tsv) ]
}
