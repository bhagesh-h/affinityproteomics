//
// Other data of the same people (M55 to M58): pairs of the same gene, patterns that all data share, and groups that all data separate
//

include { NPX_CLASSIFY } from '../../../modules/local/npx/classify'
include { NPX_FACTORS  } from '../../../modules/local/npx/factors'
include { NPX_OMICS    } from '../../../modules/local/npx/omics'

workflow INTEGRATE {

    take:
    ch_values // channel: [ val(meta), path(matrix), path(features), path(samples) ], one element per analysis
    omics     // channel: value, list of [ meta, path(matrix) ] for each kind of data, empty without other data
    models    // channel: value, list of the models as maps

    main:
    // Without other data there is nothing to connect
    def ch_omics = omics
        .filter { entries -> entries }
        .map { entries -> [entries.collect { _meta, matrix -> matrix }, entries.collect { meta, matrix -> meta + [file: matrix.name] }] }
    NPX_OMICS(ch_values.combine(ch_omics))
    def ch_blocks = NPX_OMICS.out.blocks

    // The patterns are compared with the traits and covariates of all models
    def ch_traits = models.map { entries ->
        [entries.collectMany { model -> [model.trait] + (model.covariates ?: []) }.findAll { name -> !name.startsWith('@') }.unique()]
    }
    NPX_FACTORS(ch_blocks.combine(ch_traits))
    NPX_CLASSIFY(ch_blocks.combine(models.flatMap { entries -> entries.findAll { model -> model.prediction && model.trait_type == 'binary' } }))

    def ch_tables = NPX_OMICS.out.people
        .mix(NPX_OMICS.out.pairs, NPX_OMICS.out.swaps, NPX_OMICS.out.json, NPX_FACTORS.out.patterns, NPX_FACTORS.out.variance, NPX_FACTORS.out.features, NPX_FACTORS.out.traits, NPX_FACTORS.out.json)
        .mix(NPX_CLASSIFY.out.performance.mix(NPX_CLASSIFY.out.features, NPX_CLASSIFY.out.json).map { meta, _model, table -> [meta, table] })

    emit:
    pairs    = NPX_OMICS.out.pairs      // channel: [ val(meta), path(tsv) ]
    patterns = NPX_FACTORS.out.patterns // channel: [ val(meta), path(tsv) ]
    tables   = ch_tables                // channel: [ val(meta), path(tsv or json) ], all tables for the report
}
