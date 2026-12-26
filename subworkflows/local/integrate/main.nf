//
// Other data of the same people (M55 to M58): pairs of the same gene, patterns that all data share, and groups that all data separate.
// The activity of cytokines, pathways and transcription factors is estimated from RNA only (M20)
//

include { NPX_ACTIVITY                            } from '../../../modules/local/npx/activity'
include { NPX_ASSOCIATION as ACTIVITY_ASSOCIATION } from '../../../modules/local/npx/association'
include { NPX_CLASSIFY                            } from '../../../modules/local/npx/classify'
include { NPX_FACTORS                             } from '../../../modules/local/npx/factors'
include { NPX_OMICS                               } from '../../../modules/local/npx/omics'
include { NPX_SIGNATURES                          } from '../../../modules/local/npx/signatures'

workflow INTEGRATE {

    take:
    ch_values     // channel: [ val(meta), path(matrix), path(features), path(samples) ], one element per analysis
    omics         // channel: value, list of [ meta, path(matrix) ] for each kind of data, empty without other data
    models        // channel: value, list of the models as maps
    ch_samples    // channel: [ val(meta), path(tsv) ], matched sample tables
    ch_sample_qc  // channel: [ val(meta), path(tsv) ]
    skip_activity // boolean: do not estimate the activity of cytokines, pathways and transcription factors
    signatures    //    path: published responses of an earlier run, or [] to download them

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

    def ch_activity_results = channel.empty()
    if (!skip_activity) {
        // The download only starts when there is RNA that fits to the samples
        def ch_signatures = signatures ? channel.value(signatures) : channel.empty()
        if (!signatures) {
            NPX_SIGNATURES(NPX_OMICS.out.rna.first().map { _meta, _rna -> file("${projectDir}/assets/activity_sources.yml", checkIfExists: true) })
            ch_signatures = NPX_SIGNATURES.out.signatures
        }
        NPX_ACTIVITY(ch_values.join(NPX_OMICS.out.rna), ch_signatures)
        ch_tables = ch_tables.mix(NPX_ACTIVITY.out.cytokines, NPX_ACTIVITY.out.json)

        // Cytokines, pathways and transcription factors are tested one after another, each kind with its own correction for many tests
        def ch_both = [ch_samples, ch_sample_qc].collect { tables ->
            tables.map { _meta, table -> table }.toSortedList { a, b -> a.name <=> b.name }
        }
        ACTIVITY_ASSOCIATION(
            NPX_ACTIVITY.out.npx.transpose().combine(models.flatMap { entries -> entries.findAll { model -> model.strategy != 'meta' } }),
            ch_both[0],
            ch_both[1],
            []
        )
        ch_activity_results = ACTIVITY_ASSOCIATION.out.results
        ch_tables = ch_tables.mix(ch_activity_results.map { meta, _model, table -> [meta, table] })
    }

    emit:
    activity = ch_activity_results      // channel: [ val(meta), val(model), path(tsv) ]
    pairs    = NPX_OMICS.out.pairs      // channel: [ val(meta), path(tsv) ]
    patterns = NPX_FACTORS.out.patterns // channel: [ val(meta), path(tsv) ]
    tables   = ch_tables                // channel: [ val(meta), path(tsv or json) ], all tables for the report
}
