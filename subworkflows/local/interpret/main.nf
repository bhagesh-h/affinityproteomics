//
// Grades the results by fixed rules, explains them in sentences and writes the study report (M23, M32 and M33)
//

include { NPX_INTERPRET } from '../../../modules/local/npx/interpret'
include { QUARTO_REPORT } from '../../../modules/local/quarto/report'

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

    main:
    def ch_tables = [ch_assay_qc, ch_bridge_quality].collect { tables ->
        tables.map { _meta, table -> table }.toSortedList { a, b -> a.name <=> b.name }
    }
    def ch_joined = [ch_model, ch_design, ch_context, ch_robustness, ch_gene_sets].inject(ch_results) { joined, one ->
        joined.join(one, by: [0, 1], failOnMismatch: true, failOnDuplicate: true)
    }
    NPX_INTERPRET(ch_joined, ch_tables[0], ch_tables[1], file("${projectDir}/assets/evidence_rules.yml", checkIfExists: true))

    // One report for all models, with the tables in a fixed order. Without a model there is no question to answer, and no report
    def ch_extra = ch_explore.map { _meta, table -> table }.toSortedList { a, b -> a.name <=> b.name }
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
    report   = QUARTO_REPORT.out.html     // channel: path(html)
}
