//
// Connects datasets through samples that were measured in both (M10 to M12). Datasets without enough bridge samples are never
// merged. The result is one table for each analysis: the connected datasets together, and every other dataset on its own
//

include { NPX_BRIDGE          } from '../../../modules/local/npx/bridge'
include { NPX_BRIDGEPLAN      } from '../../../modules/local/npx/bridgeplan'
include { NPX_PLATFORMS       } from '../../../modules/local/npx/platforms'
include { OLINKANALYZE_BRIDGE } from '../../../modules/local/olinkanalyze/bridge'

workflow BRIDGE {

    take:
    ch_npx        // channel: [ val(meta), path(parquet) ], one element per dataset
    ch_samples    // channel: [ val(meta), path(tsv) ], matched sample tables. Empty without a sample table, then nothing is bridged
    id_map        //    path: samples that are the same material in two datasets, or []
    skip_bridging // boolean: analyse every dataset on its own

    main:
    // All datasets in a fixed order, so that -resume works
    def ch_all = ch_npx
        .toSortedList { a, b -> a[0].id <=> b[0].id }
        .filter { entries -> !skip_bridging && entries.size() > 1 }
    def ch_datasets = ch_all.map { entries -> groovy.json.JsonOutput.toJson(entries.collect { meta, _npx -> meta.subMap('id', 'product', 'matrix', 'quant_type') }) }.first()

    NPX_BRIDGEPLAN(
        ch_all.map { entries -> [[id: 'bridged'], entries.collect { _meta, npx -> npx }] },
        ch_datasets,
        ch_samples.map { _meta, table -> table }.toSortedList { a, b -> a.name <=> b.name }.filter { tables -> tables },
        file("${projectDir}/assets/bridge_guidance.yml", checkIfExists: true),
        id_map
    )

    // Names of the connected datasets with the reference, empty if no dataset can be connected
    def ch_members = NPX_BRIDGEPLAN.out.plan
        .map { _meta, plan ->
            def rows = plan.splitCsv(header: true, sep: '\t').findAll { row -> row.connected == 'yes' }
            [rows ? ([rows[0].reference] + rows.collect { row -> row.dataset }) : []]
        }
        .ifEmpty([[]])
        .first()

    def ch_connected = ch_all
        .map { entries -> [[id: 'bridged'], entries.collect { _meta, npx -> npx }] }
        .join(NPX_BRIDGEPLAN.out.plan)
        .join(NPX_BRIDGEPLAN.out.bridges)
        .combine(ch_members)
        .filter { _meta, _npx, _plan, _bridges, members -> members }
        .map { meta, npx, plan, bridges, _members -> [meta, npx, plan, bridges] }
    OLINKANALYZE_BRIDGE(ch_connected, ch_datasets)
    NPX_BRIDGE(ch_connected.join(OLINKANALYZE_BRIDGE.out.shifts, failOnMismatch: true, failOnDuplicate: true))

    // Different products that measured the same people are compared, their values are never joined
    NPX_PLATFORMS(
        ch_npx.toSortedList { a, b -> a[0].id <=> b[0].id }.filter { entries -> entries.collect { meta, _npx -> meta.product }.unique().size() > 1 }.map { entries -> entries.collect { _meta, npx -> npx } },
        ch_samples.map { _meta, table -> table }.toSortedList { a, b -> a.name <=> b.name }.filter { tables -> tables }
    )

    def ch_single = ch_npx
        .combine(ch_members)
        .filter { meta, _npx, members -> !(meta.id in members) }
        .map { meta, npx, _members -> [meta, npx] }

    // Platform and product of each analysis. Joined datasets have a product only if it is the same in all of them
    def ch_products = ch_npx
        .map { meta, _npx -> meta.subMap('id', 'platform', 'product') }
        .toList()
        .map { datasets -> [datasets] }
        .combine(ch_members)
        .map { datasets, members ->
            def joined = datasets.findAll { dataset -> dataset.id in members }
            def products = joined.collect { dataset -> dataset.product }.unique()
            def all = datasets + (joined ? [[id: 'bridged', platform: joined[0].platform, product: products.size() == 1 ? products[0] : '']] : [])
            all.collectEntries { dataset -> [dataset.id, dataset.subMap('platform', 'product')] }
        }
        .first()

    emit:
    npx       = ch_single.mix(NPX_BRIDGE.out.npx) // channel: [ val(meta), path(parquet) ], one element per analysis
    products  = ch_products                       // channel: value, map with platform and product of each analysis
    plan      = NPX_BRIDGEPLAN.out.plan           // channel: [ val(meta), path(tsv) ]
    quality   = NPX_BRIDGE.out.quality            // channel: [ val(meta), path(tsv) ]
    summary   = NPX_BRIDGE.out.summary            // channel: [ val(meta), path(tsv) ]
    plots     = NPX_BRIDGE.out.components.mix(NPX_BRIDGE.out.summary, NPX_BRIDGE.out.quality) // channel: [ val(meta), path(tsv) ], for the report
    agreement = NPX_PLATFORMS.out.agreement       // channel: path(tsv), only if different products measured the same people
    multiqc   = NPX_BRIDGE.out.multiqc            // channel: [ val(meta), path(tsv) ]
}
