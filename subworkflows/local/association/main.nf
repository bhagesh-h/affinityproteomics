//
// Fits every model of the user to every protein (M15 to M19 and M24 to M26). A model runs once for each analysis: the connected
// datasets together, and every other dataset on its own. Models with 'strategy: meta' use all datasets and join their results
//

include { NPX_ASSOCIATION } from '../../../modules/local/npx/association'

workflow ASSOCIATION {

    take:
    ch_npx       // channel: [ val(meta), path(parquet) ], one element per analysis
    ch_samples   // channel: [ val(meta), path(tsv) ], matched sample tables
    ch_sample_qc // channel: [ val(meta), path(tsv) ]
    ch_assay_qc  // channel: [ val(meta), path(tsv) ]
    models       // channel: value, list of the models as maps

    main:
    def ch_models = models.flatMap { entries -> entries }.branch { model ->
        meta: model.strategy == 'meta'
        joint: true
    }
    def ch_all = ch_npx
        .toSortedList { a, b -> a[0].id <=> b[0].id }
        .filter { entries -> entries }
        .map { entries -> [[id: 'meta'], entries.collect { _meta, npx -> npx }] }
    // The tables of all datasets in a fixed order, so that -resume works
    def ch_tables = [ch_samples, ch_sample_qc, ch_assay_qc].collect { tables ->
        tables.map { _meta, table -> table }.toSortedList { a, b -> a.name <=> b.name }
    }

    NPX_ASSOCIATION(
        ch_npx.map { meta, npx -> [meta.subMap('id'), npx] }.combine(ch_models.joint)
            .mix(ch_all.combine(ch_models.meta)),
        ch_tables[0],
        ch_tables[1],
        ch_tables[2]
    )

    // One row for each comparison
    def ch_summary = NPX_ASSOCIATION.out.context
        .flatMap { _meta, _model, table -> table.splitCsv(header: true, sep: '\t') }
        .filter { row -> row.contrast }
        .map { row -> [[row.analysis, row.model, row.contrast].join(', '), row.tested, row.significant, row.up, row.down, row.detectable_effect].join('\t') + '\n' }
        .collectFile(
            name: 'association_mqc.tsv',
            sort: true,
            seed: [
                "# id: 'npx_association'",
                "# section_name: 'Models'",
                "# description: 'Proteins that differ, for each comparison of the models. The detectable effect is the smallest difference in NPX that the study can find with a probability of 80 percent, for a typical protein.'",
                "# plot_type: 'table'",
                "# pconfig:",
                "#     id: 'npx_association_table'",
                "#     title: 'Models'",
                "#     col1_header: 'Analysis, model and comparison'",
                "#     no_violin: true",
                "Comparison\tProteins tested\tSignificant\tHigher\tLower\tDetectable effect"
            ].join('\n') + '\n'
        )

    emit:
    results    = NPX_ASSOCIATION.out.results    // channel: [ val(meta), val(model), path(tsv) ]
    model      = NPX_ASSOCIATION.out.model      // channel: [ val(meta), val(model), path(json) ]
    design     = NPX_ASSOCIATION.out.design     // channel: [ val(meta), val(model), path(tsv) ]
    context    = NPX_ASSOCIATION.out.context    // channel: [ val(meta), val(model), path(tsv) ]
    robustness = NPX_ASSOCIATION.out.robustness // channel: [ val(meta), val(model), path(tsv) ]
    untested   = NPX_ASSOCIATION.out.untested   // channel: [ val(meta), val(model), path(tsv) ]
    plots      = NPX_ASSOCIATION.out.values.mix(NPX_ASSOCIATION.out.noise).map { meta, _model, table -> [meta, table] } // channel: [ val(meta), path(tsv) ], for the report
    multiqc    = ch_summary                     // channel: path(tsv)
}
