//
// Grades the results by fixed rules, explains them in sentences and writes the study report (M23, M32 and M33)
//

include { NPX_COMPARE     } from '../../../modules/local/npx/compare'
include { NPX_CONTEXT     } from '../../../modules/local/npx/context'
include { NPX_EVIDENCE    } from '../../../modules/local/npx/evidence'
include { NPX_INTERPRET   } from '../../../modules/local/npx/interpret'
include { QUARTO_REPORT   } from '../../../modules/local/quarto/report'
include { unfinished      } from '../utils_nfcore_affinityproteomics_pipeline'
include { unfinishedTable } from '../utils_nfcore_affinityproteomics_pipeline'

workflow INTERPRET {

    take:
    ch_results        // channel: [ val(meta), val(model), path(tsv) ]
    ch_model          // channel: [ val(meta), val(model), path(json) ]
    ch_design         // channel: [ val(meta), val(model), path(tsv) ]
    ch_context        // channel: [ val(meta), val(model), path(tsv) ]
    ch_robustness     // channel: [ val(meta), val(model), path(tsv) ]
    ch_gene_sets      // channel: [ val(meta), val(model), path(tsv) or [] ]
    ch_assay_qc       // channel: [ val(meta), path(tsv) ]
    ch_bridge_quality // channel: [ val(meta), path(tsv) ]
    ch_explore        // channel: [ val(meta), path(tsv) ], tables of the exploration for the report
    ch_samples        // channel: [ val(meta), path(tsv) ], matched sample tables
    models            // channel: value, list of the models as maps
    replication       //    path: results of an independent study, or []
    ch_features       // channel: [ val(meta), path(tsv) ], measured proteins of each analysis
    skip_context      // boolean: no information about the proteins
    annotation        //    path: information about the proteins, or [] to download it
    disease_profiles  //    path: published effects of diseases, or [] (more diseases are added with --disease_atlas)
    ch_genetics       // channel: [ val(meta), path(tsv) ], results of the genetic studies
    ch_mediation      // channel: [ val(meta), path(tsv) ], results of the mediation
    ch_regions        // channel: [ val(meta), path(tsv) ], places in the genome that change the proteins of this study
    ch_missing        // channel: [ val(what), val(step) ], tasks of the earlier steps that stopped with an error

    main:
    def ch_tables = [ch_assay_qc, ch_bridge_quality, ch_samples].collect { tables ->
        tables.map { _meta, table -> table }.toSortedList { a, b -> a.name <=> b.name }
    }
    def ch_joined = [ch_model, ch_design, ch_context, ch_robustness].inject(ch_results) { joined, one ->
        joined.join(one, by: [0, 1], failOnMismatch: true, failOnDuplicate: true)
    }
        // The gene sets are optional
        .join(ch_gene_sets, by: [0, 1], remainder: true)
        .map { entry -> entry[0..-2] + [entry[-1] ?: []] }
    NPX_INTERPRET(ch_joined, ch_tables[0], ch_tables[1], file("${projectDir}/assets/evidence_rules.yml", checkIfExists: true), replication)

    // What is known about the measured proteins. Nothing is downloaded if there is no result to explain
    def ch_known = channel.empty()
    def ch_links = channel.value([])
    def ch_protein = channel.value([])
    def ch_diseases = channel.value([])
    def ch_unfinished = channel.empty()
    if (!skip_context) {
        def ch_measured = ch_features
            .map { _meta, table -> table }
            .toSortedList { a, b -> a.name <=> b.name }
            .map { tables -> [tables] }
            .combine(ch_results.map { _meta, _model, _table -> true }.first())
            .map { tables, _ready -> tables }
        NPX_CONTEXT(ch_measured, file("${projectDir}/assets/context_sources.yml", checkIfExists: true), annotation)
        ch_links = NPX_CONTEXT.out.links.ifEmpty { [] }.first()
        ch_protein = NPX_CONTEXT.out.context.ifEmpty { [] }.first()
        ch_diseases = NPX_CONTEXT.out.diseases.ifEmpty { [] }.first()
        ch_known = NPX_CONTEXT.out.context.mix(NPX_CONTEXT.out.links, NPX_CONTEXT.out.sources)
        ch_unfinished = unfinished('Information about the proteins', 'NPX_CONTEXT', ch_measured, NPX_CONTEXT.out.context)
    }

    // Do several models describe the same finding, and is it known from other diseases?
    def ch_traits = models.map { entries ->
        entries.collectMany { model -> [model.trait, model.stratify_by, model.interaction] + (model.covariates ?: []) }
            .findAll { name -> name && !name.startsWith('@') }
            .unique()
    }
    def ch_all_models = NPX_INTERPRET.out.graded.map { _meta, _model, table -> table }.toSortedList { a, b -> a.name <=> b.name }.filter { tables -> tables }
    NPX_COMPARE(
        ch_all_models,
        ch_tables[2],
        ch_traits,
        ch_links,
        ch_diseases.map { atlas -> [disease_profiles, atlas].flatten() }
    )

    // All lines of evidence for each outcome of the genetic studies, side by side
    def ch_sorted = [ch_genetics, ch_mediation, ch_regions].collect { tables ->
        tables.toSortedList { a, b -> a[1].name <=> b[1].name }
    }
    def ch_outcomes = ch_sorted[0].filter { entries -> entries }.map { entries -> [entries.collect { meta, _table -> meta }] }.combine(models.map { entries -> [entries] })
    NPX_EVIDENCE(
        ch_outcomes,
        ch_sorted[0].map { entries -> entries.collect { _meta, table -> table } },
        NPX_INTERPRET.out.graded.map { _meta, _model, table -> table }.toSortedList { a, b -> a.name <=> b.name },
        ch_sorted[1].map { entries -> entries.collect { _meta, table -> table } },
        ch_sorted[2].map { entries -> entries.collect { _meta, table -> table } },
        ch_protein
    )

    ch_unfinished = ch_unfinished
        .mix(unfinished('Comparison of the models', 'NPX_COMPARE', ch_all_models, NPX_COMPARE.out.models))
        .mix(unfinished('All evidence for a cause', 'NPX_EVIDENCE', ch_outcomes, NPX_EVIDENCE.out.evidence))

    // One report for all models, with the tables in a fixed order. Without a model there is no question to answer, and no report
    def ch_extra = ch_explore.map { _meta, table -> table }.mix(NPX_COMPARE.out.models, NPX_COMPARE.out.traits, NPX_COMPARE.out.pairs, NPX_COMPARE.out.profiles.flatten(), NPX_EVIDENCE.out.evidence, NPX_EVIDENCE.out.assumptions, ch_known, unfinishedTable(ch_missing.mix(ch_unfinished))).toSortedList { a, b -> a.name <=> b.name }
    def ch_report = NPX_INTERPRET.out.graded
        .mix(NPX_INTERPRET.out.json, ch_design)
        .map { _meta, _model, table -> table }
        .toSortedList { a, b -> a.name <=> b.name }
        .filter { tables -> tables }
        .map { tables -> [tables] }
        .combine(ch_extra.map { tables -> [tables] })
        .map { tables, extra -> tables + extra }
    QUARTO_REPORT(file("${projectDir}/assets/report.qmd", checkIfExists: true), ch_report)

    emit:
    graded   = NPX_INTERPRET.out.graded   // channel: [ val(meta), val(model), path(tsv) ]
    json     = NPX_INTERPRET.out.json     // channel: [ val(meta), val(model), path(json) ]
    markdown = NPX_INTERPRET.out.markdown // channel: [ val(meta), val(model), path(md) ]
    compared = NPX_COMPARE.out.models     // channel: path(tsv)
    traits   = NPX_COMPARE.out.traits     // channel: path(tsv)
    pairs    = NPX_COMPARE.out.pairs      // channel: path(tsv), measured proteins that bind each other
    profiles = NPX_COMPARE.out.profiles   // channel: path(tsv), comparison with published diseases
    evidence = NPX_EVIDENCE.out.evidence  // channel: path(tsv), all lines of evidence for a cause
    known    = ch_known                   // channel: path(tsv)
    report   = QUARTO_REPORT.out.html     // channel: path(html)
    unfinished = ch_unfinished            // channel: [ val(what), val(step) ], tasks that stopped with an error
}
