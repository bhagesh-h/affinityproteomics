//
// Does genetics support that a protein influences an outcome? (M45 to M47)
// The protein study is a file, or the result of the genotypes of this run
//

include { NPX_GENETICS } from '../../../modules/local/npx/genetics'
include { unfinished   } from '../utils_nfcore_affinityproteomics_pipeline'

workflow GENETICS {

    take:
    ch_studies     // channel: [ val(meta), path(protein study) or [], path(outcome study), path(linkage reference) or [] ], one element for each pair
    ch_statistics  // channel: [ val(meta), path(tsv.gz) ], own variants of each analysis
    ch_summary     // channel: [ val(meta), path(json) ], number of people of each analysis
    ch_results     // channel: [ val(meta), val(model), path(tsv) ]

    main:
    def ch_split = ch_studies.branch { meta, _proteins, _outcome, _linkage ->
        own: meta.own
        file: true
    }
    // The number of people is only known now, and every analysis is a protein study of its own
    def ch_own = ch_split.own
        .combine(ch_statistics.join(ch_summary))
        .map { meta, _none, outcome, linkage, analysis, statistics, summary ->
            def name = "${meta.proteins}_${analysis.id}".toString()
            [meta + [id: "${name}_${meta.outcome}".toString(), proteins: name, protein_n: new groovy.json.JsonSlurper().parseText(summary.text).people], statistics, outcome, linkage]
        }

    // With the results of the model for the same outcome
    def ch_observed = ch_results
        .map { _meta, model, table -> [model.name, table] }
        .toSortedList { a, b -> a[1].name <=> b[1].name }
        .map { entries -> [entries] }
    def ch_input = ch_split.file.mix(ch_own).combine(ch_observed).map { meta, proteins, outcome, linkage, entries ->
        [meta, proteins, outcome, entries.findAll { name, _table -> name == meta.model }.collect { _name, table -> table }, linkage]
    }
    NPX_GENETICS(ch_input)

    // The genotypes can be refused, for example with too few people. The report says it
    def ch_absent = ch_split.own
        .map { meta, _none, _outcome, _linkage -> meta.proteins }
        .unique()
        .combine(ch_own.count())
        .filter { _name, count -> count == 0 }
        .collectFile { name, _count -> ['genetics_not_possible.txt', "${name}\n"] }
        .map { list -> [[id: 'genetics'], list] }

    emit:
    genetics = NPX_GENETICS.out.genetics // channel: [ val(meta), path(tsv) ]
    absent   = ch_absent                 // channel: [ val(meta), path(txt) ], name of the own study if it has no result
    unfinished = unfinished('Genetic support', 'NPX_GENETICS', ch_input, NPX_GENETICS.out.genetics) // channel: [ val(what), val(step) ], tasks that stopped with an error
}
