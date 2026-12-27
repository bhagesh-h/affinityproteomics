//
// Other data of the same people (M55 to M58): pairs of the same gene, patterns that all data share, and groups that all data separate.
// The RNA is tested with the same models and gene sets as the proteins, and both results are compared (M20).
// The activity of cytokines, pathways and transcription factors is estimated from RNA only
//

include { NPX_ACTIVITY                            } from '../../../modules/local/npx/activity'
include { NPX_ASSOCIATION as ACTIVITY_ASSOCIATION } from '../../../modules/local/npx/association'
include { NPX_ASSOCIATION as RNA_ASSOCIATION      } from '../../../modules/local/npx/association'
include { NPX_CLASSIFY                            } from '../../../modules/local/npx/classify'
include { NPX_ENRICHMENT as RNA_ENRICHMENT        } from '../../../modules/local/npx/enrichment'
include { NPX_FACTORS                             } from '../../../modules/local/npx/factors'
include { NPX_JOINT                               } from '../../../modules/local/npx/joint'
include { NPX_OMICS                               } from '../../../modules/local/npx/omics'
include { NPX_RNA                                 } from '../../../modules/local/npx/rna'
include { NPX_SIGNATURES                          } from '../../../modules/local/npx/signatures'
include { unfinished                              } from '../utils_nfcore_affinityproteomics_pipeline'

workflow INTEGRATE {

    take:
    ch_values       // channel: [ val(meta), path(matrix), path(features), path(samples) ], one element per analysis
    omics           // channel: value, list of [ meta, path(matrix) ] for each kind of data, empty without other data
    models          // channel: value, list of the models as maps
    ch_samples      // channel: [ val(meta), path(tsv) ], matched sample tables
    ch_sample_qc    // channel: [ val(meta), path(tsv) ]
    skip_activity   // boolean: do not estimate the activity of cytokines, pathways and transcription factors
    signatures      //    path: published responses of an earlier run, or [] to download them
    skip_rna_models // boolean: do not test the RNA with the models
    ch_results      // channel: [ val(meta), val(model), path(tsv) ], results of the proteins
    ch_gene_sets    // channel: [ val(meta), val(model), path(tsv) or [] ], gene sets of the proteins
    ch_collections  // channel: value, GMT files of the gene set tests, can be []

    main:
    // Without other data there is nothing to connect
    def ch_omics = omics
        .filter { entries -> entries }
        .map { entries -> [entries.collect { _meta, matrix -> matrix }, entries.collect { meta, matrix -> meta + [file: matrix.name] }] }
    def ch_connected = ch_values.combine(ch_omics)
    NPX_OMICS(ch_connected)
    def ch_blocks = NPX_OMICS.out.blocks

    // The patterns are compared with the traits and covariates of all models
    def ch_traits = models.map { entries ->
        [entries.collectMany { model -> [model.trait] + (model.covariates ?: []) }.findAll { name -> !name.startsWith('@') }.unique()]
    }
    NPX_FACTORS(ch_blocks.combine(ch_traits))
    def ch_groups = ch_blocks.combine(models.flatMap { entries -> entries.findAll { model -> model.prediction && model.trait_type == 'binary' } })
    NPX_CLASSIFY(ch_groups)
    def ch_unfinished = unfinished('Other data of the same people', 'NPX_OMICS', ch_connected, NPX_OMICS.out.json)
        .mix(unfinished('Patterns of all data', 'NPX_FACTORS', ch_blocks, NPX_FACTORS.out.json))
        .mix(unfinished('Prediction with all data', 'NPX_CLASSIFY', ch_groups, NPX_CLASSIFY.out.json))

    def ch_tables = NPX_OMICS.out.people
        .mix(NPX_OMICS.out.pairs, NPX_OMICS.out.swaps, NPX_OMICS.out.json, NPX_FACTORS.out.patterns, NPX_FACTORS.out.variance, NPX_FACTORS.out.features, NPX_FACTORS.out.traits, NPX_FACTORS.out.json)
        .mix(NPX_CLASSIFY.out.performance.mix(NPX_CLASSIFY.out.features, NPX_CLASSIFY.out.json).map { meta, _model, table -> [meta, table] })

    // The tables of all datasets in a fixed order, so that -resume works
    def ch_both = [ch_samples, ch_sample_qc].collect { tables ->
        tables.map { _meta, table -> table }.toSortedList { a, b -> a.name <=> b.name }
    }
    def ch_joint_models = models.flatMap { entries -> entries.findAll { model -> model.strategy != 'meta' } }

    // The same models and gene sets for the RNA, and then both results side by side
    if (!skip_rna_models) {
        def ch_rna = NPX_OMICS.out.rna
            .flatMap { meta, tables -> [tables].flatten().collect { table -> [meta, table] } }
            .combine(ch_values.map { meta, _matrix, _features, samples -> [meta, samples] }, by: 0)
            .map { meta, table, samples -> [meta + [data: table.name.replaceFirst(/^rna_/, '').replaceFirst(/\.tsv\.gz$/, '')], table, samples] }
        NPX_RNA(ch_rna)
        def ch_rna_models = NPX_RNA.out.npx.combine(ch_joint_models)
        RNA_ASSOCIATION(ch_rna_models, ch_both[0], ch_both[1], [])
        def ch_given_sets = ch_collections.filter { files -> files }
        RNA_ENRICHMENT(RNA_ASSOCIATION.out.results, ch_given_sets)
        def ch_proteins = ch_results
            .join(ch_gene_sets, by: [0, 1], remainder: true)
            .filter { entry -> entry[2] }
            .map { meta, model, results, sets -> [meta.id, model.name, results, sets ?: []] }
        def ch_of_rna = RNA_ASSOCIATION.out.results
            .join(RNA_ENRICHMENT.out.gene_sets, by: [0, 1], remainder: true)
            .map { meta, model, results, sets -> [meta.id, model.name, meta, model, results, sets ?: []] }
        def ch_pairs = ch_proteins.combine(ch_of_rna, by: [0, 1]).map { _id, _name, results, sets, meta, model, rna_results, rna_sets -> [meta, model, results, sets, rna_results, rna_sets] }
        NPX_JOINT(ch_pairs)
        ch_unfinished = ch_unfinished
            .mix(unfinished('RNA', 'NPX_RNA', ch_rna, NPX_RNA.out.npx))
            .mix(unfinished('Models for the RNA', 'RNA_ASSOCIATION', ch_rna_models, RNA_ASSOCIATION.out.results))
            .mix(unfinished('Gene sets of the RNA', 'RNA_ENRICHMENT', RNA_ASSOCIATION.out.results.combine(ch_given_sets.map { _files -> true }), RNA_ENRICHMENT.out.gene_sets))
            .mix(unfinished('Proteins and RNA together', 'NPX_JOINT', ch_pairs, NPX_JOINT.out.json))
        ch_tables = ch_tables.mix(NPX_JOINT.out.sets.mix(NPX_JOINT.out.genes, NPX_JOINT.out.json).map { meta, _model, table -> [meta.subMap('id'), table] })
    }

    def ch_activity_results = channel.empty()
    if (!skip_activity) {
        // The download only starts when there is RNA that fits to the samples
        def ch_signatures = signatures ? channel.value(signatures) : channel.empty()
        if (!signatures) {
            def ch_sources = NPX_OMICS.out.rna.first().map { _meta, _rna -> file("${projectDir}/assets/activity_sources.yml", checkIfExists: true) }
            NPX_SIGNATURES(ch_sources)
            ch_signatures = NPX_SIGNATURES.out.signatures
            ch_unfinished = ch_unfinished.mix(unfinished('Published responses of cells', 'NPX_SIGNATURES', ch_sources, ch_signatures))
        }
        def ch_with_rna = ch_values.join(NPX_OMICS.out.rna)
        NPX_ACTIVITY(ch_with_rna, ch_signatures)
        ch_tables = ch_tables.mix(NPX_ACTIVITY.out.cytokines, NPX_ACTIVITY.out.json)

        // Cytokines, pathways and transcription factors are tested one after another, each kind with its own correction for many tests
        def ch_activities = NPX_ACTIVITY.out.npx.transpose().combine(ch_joint_models)
        ACTIVITY_ASSOCIATION(
            ch_activities,
            ch_both[0],
            ch_both[1],
            []
        )
        ch_activity_results = ACTIVITY_ASSOCIATION.out.results
        ch_tables = ch_tables.mix(ch_activity_results.map { meta, _model, table -> [meta, table] })
        ch_unfinished = ch_unfinished
            .mix(unfinished('Activity of cytokines, pathways and transcription factors', 'NPX_ACTIVITY', ch_with_rna.combine(ch_signatures.map { _table -> true }), NPX_ACTIVITY.out.json))
            .mix(unfinished('Models for the activities', 'ACTIVITY_ASSOCIATION', ch_activities, ch_activity_results))
    }

    emit:
    activity = ch_activity_results      // channel: [ val(meta), val(model), path(tsv) ]
    pairs    = NPX_OMICS.out.pairs      // channel: [ val(meta), path(tsv) ]
    patterns = NPX_FACTORS.out.patterns // channel: [ val(meta), path(tsv) ]
    tables   = ch_tables                // channel: [ val(meta), path(tsv or json) ], all tables for the report
    unfinished = ch_unfinished          // channel: [ val(what), val(step) ], tasks that stopped with an error
}
