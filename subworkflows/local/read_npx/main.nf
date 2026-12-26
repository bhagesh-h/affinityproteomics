//
// Read vendor exports into one table with fixed columns and check them (M01 to M03)
//

include { NPX_MASSSPEC          } from '../../../modules/local/npx/massspec'
include { NPX_INSPECT           } from '../../../modules/local/npx/inspect'
include { OLINKANALYZE_READWIDE } from '../../../modules/local/olinkanalyze/readwide'
include { NPX_HARMONISE         } from '../../../modules/local/npx/harmonise'
include { OLINKANALYZE_CHECKNPX } from '../../../modules/local/olinkanalyze/checknpx'
include { NPX_CHECK             } from '../../../modules/local/npx/check'

workflow READ_NPX {

    take:
    ch_files         // channel: [ val(meta), path(npx_file) ], meta has id, product, matrix, quant_type, platform, file_index and n_files
    samples          //    path: sample table, or []
    panel_annotation //    path: table with corrected names, or []
    id_match         //  string: exact or relaxed
    check_only       // boolean: report errors in the data and go on

    main:
    def platforms = file("${projectDir}/assets/platforms.yml", checkIfExists: true)
    def synonyms  = file("${projectDir}/assets/column_synonyms.tsv", checkIfExists: true)
    def rules     = file("${projectDir}/assets/check_rules.yml", checkIfExists: true)

    NPX_INSPECT(ch_files)

    // Wide exports are changed to the long layout by the vendor package first, and peptides to proteins
    def ch_inspected = ch_files
        .join(NPX_INSPECT.out.json, failOnMismatch: true, failOnDuplicate: true)
        .branch { _meta, _npx_file, json ->
            wide: new groovy.json.JsonSlurper().parseText(json.text).layout == 'wide'
            peptides: new groovy.json.JsonSlurper().parseText(json.text).layout == 'peptides'
            long_format: true
        }
    OLINKANALYZE_READWIDE(ch_inspected.wide.map { meta, npx_file, _json -> [meta, npx_file] })
    def ch_wide = OLINKANALYZE_READWIDE.out.npx
        .join(ch_inspected.wide.map { meta, _npx_file, json -> [meta, json] }, failOnMismatch: true, failOnDuplicate: true)

    NPX_MASSSPEC(ch_inspected.peptides.map { meta, npx_file, _json -> [meta, npx_file] })
    def ch_proteins = NPX_MASSSPEC.out.proteins
        .join(ch_inspected.peptides.map { meta, _npx_file, json -> [meta, json] }, failOnMismatch: true, failOnDuplicate: true)

    NPX_HARMONISE(ch_inspected.long_format.mix(ch_wide, ch_proteins), platforms, synonyms, panel_annotation)

    // The vendor package only knows its own platform
    def ch_platform = NPX_HARMONISE.out.npx.branch { meta, _npx ->
        olink: meta.platform == 'olink'
        other: true
    }
    OLINKANALYZE_CHECKNPX(ch_platform.olink)
    def ch_vendor = OLINKANALYZE_CHECKNPX.out.check.mix(ch_platform.other.map { meta, _npx -> [meta, []] })

    // All files of one dataset together, in a fixed order so that -resume works
    def by_name = { a, b -> (a ? a.name : '') <=> (b ? b.name : '') }
    def ch_datasets = NPX_HARMONISE.out.npx
        .join(NPX_HARMONISE.out.log, failOnMismatch: true, failOnDuplicate: true)
        .join(NPX_INSPECT.out.json, failOnMismatch: true, failOnDuplicate: true)
        .join(ch_vendor, failOnMismatch: true, failOnDuplicate: true)
        .map { meta, npx, changes, json, vendor ->
            [groupKey(meta.subMap('id', 'product', 'matrix', 'quant_type', 'platform'), meta.n_files), npx, changes, json, vendor]
        }
        .groupTuple(sort: by_name)
        .map { key, npx, changes, json, vendor -> [key.target, npx, changes, json, vendor.findAll { table -> table }] }

    NPX_CHECK(ch_datasets, samples, platforms, rules, id_match)

    // Errors of all datasets are reported together, after the check tables were written
    def ch_passed = NPX_CHECK.out.status
        .map { _meta, status -> new groovy.json.JsonSlurper().parseText(status.text) }
        .toSortedList { a, b -> a.dataset <=> b.dataset }
        .map { statuses ->
            def problems = statuses.collectMany { status -> status.errors.collect { text -> "dataset '${status.dataset}': ${text}" } }
            if (problems && !check_only) {
                error("The input checks found ${problems.size()} error(s):\n  - ${problems.join('\n  - ')}\nAll findings are in the folder 'checks'. Use --check_only to see every finding without stopping.")
            }
            true
        }

    emit:
    npx          = NPX_CHECK.out.npx.combine(ch_passed).map { meta, npx, _passed -> [meta, npx] } // channel: [ val(meta), path(parquet) ], after the checks passed
    check        = NPX_CHECK.out.check        // channel: [ val(meta), path(tsv) ]
    completeness = NPX_CHECK.out.completeness // channel: [ val(meta), path(tsv) ]
    samples      = NPX_CHECK.out.samples      // channel: [ val(meta), path(tsv) ]
    multiqc      = NPX_CHECK.out.multiqc      // channel: [ val(meta), path(tsv) ]
}
