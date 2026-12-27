//
// Gene sets whose proteins change together, for every model (M20, M27 and M28). The tested proteins are the background
//

include { NPX_ENRICHMENT } from '../../../modules/local/npx/enrichment'
include { NPX_GENESETS   } from '../../../modules/local/npx/genesets'
include { NPX_MODULESETS } from '../../../modules/local/npx/modulesets'
include { unfinished     } from '../utils_nfcore_affinityproteomics_pipeline'

workflow ENRICHMENT {

    take:
    ch_results  // channel: [ val(meta), val(model), path(tsv) ]
    ch_members  // channel: [ val(meta), path(tsv) ], group of each protein, can be empty
    gene_sets   //    list: GMT files of the user, or []
    collections //  string: names of the collections to download, separated by commas

    main:
    // Nothing is downloaded if there is no result to test
    def ch_sources = ch_results.map { _meta, _model, _table -> file("${projectDir}/assets/gene_set_sources.yml", checkIfExists: true) }.first()
    NPX_GENESETS(ch_sources, gene_sets, collections)
    NPX_ENRICHMENT(ch_results, NPX_GENESETS.out.gmt.first())
    NPX_MODULESETS(ch_members, NPX_GENESETS.out.gmt.first())
    def ch_unfinished = unfinished('Gene sets', 'NPX_GENESETS', ch_sources, NPX_GENESETS.out.table)
        .mix(unfinished('Tests of the gene sets', 'NPX_ENRICHMENT', ch_results.combine(NPX_GENESETS.out.table.map { _table -> true }), NPX_ENRICHMENT.out.gene_sets))
        .mix(unfinished('Gene sets of the groups of proteins', 'NPX_MODULESETS', ch_members.combine(NPX_GENESETS.out.table.map { _table -> true }), NPX_MODULESETS.out.sets))

    emit:
    gene_sets   = NPX_ENRICHMENT.out.gene_sets                 // channel: [ val(meta), val(model), path(tsv) ]
    notes       = NPX_ENRICHMENT.out.notes                     // channel: [ val(meta), val(model), path(tsv) ]
    group_sets  = NPX_MODULESETS.out.sets                      // channel: [ val(meta), path(tsv) ]
    collections = NPX_GENESETS.out.gmt.ifEmpty { [] }.first() // channel: value, GMT files that were used
    unfinished  = ch_unfinished                                // channel: [ val(what), val(step) ], tasks that stopped with an error
}
