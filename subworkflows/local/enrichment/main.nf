//
// Gene sets whose proteins change together, for every model (M20, M27 and M28). The tested proteins are the background
//

include { NPX_ENRICHMENT } from '../../../modules/local/npx/enrichment'
include { NPX_GENESETS   } from '../../../modules/local/npx/genesets'

workflow ENRICHMENT {

    take:
    ch_results  // channel: [ val(meta), val(model), path(tsv) ]
    gene_sets   //    list: GMT files of the user, or []
    collections //  string: names of the collections to download, separated by commas

    main:
    // Nothing is downloaded if there is no result to test
    def ch_sources = ch_results.map { _meta, _model, _table -> file("${projectDir}/assets/gene_set_sources.yml", checkIfExists: true) }.first()
    NPX_GENESETS(ch_sources, gene_sets, collections)
    NPX_ENRICHMENT(ch_results, NPX_GENESETS.out.gmt.first())

    emit:
    gene_sets   = NPX_ENRICHMENT.out.gene_sets                 // channel: [ val(meta), val(model), path(tsv) ]
    notes       = NPX_ENRICHMENT.out.notes                     // channel: [ val(meta), val(model), path(tsv) ]
    collections = NPX_GENESETS.out.gmt.ifEmpty { [] }.first() // channel: value, GMT files that were used
}
