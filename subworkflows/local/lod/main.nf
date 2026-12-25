//
// Limit of detection and share of values below it (M04). Runs before anything is
// removed, because the calculation needs the negative controls
//

include { OLINKANALYZE_LOD } from '../../../modules/local/olinkanalyze/lod'
include { NPX_LOD          } from '../../../modules/local/npx/lod'

workflow LOD {

    take:
    ch_npx       // channel: [ val(meta), path(parquet) ], one checked table per dataset
    ch_lod_files // channel: [ val(dataset), path(lod_file) ], only datasets with a fixed LOD file
    lod_method   //  string: auto, negative_controls, fixed, imported or none

    main:
    def platforms = new org.yaml.snakeyaml.Yaml().load(file("${projectDir}/assets/platforms.yml", checkIfExists: true).text)

    // The vendor package is needed for products with an LOD from negative controls and for fixed LOD files
    def ch_input = ch_npx
        .map { meta, npx -> [meta.id, meta, npx] }
        .join(ch_lod_files, remainder: true)
        .filter { _dataset, meta, _npx, _lod_file -> meta }
        .branch { _dataset, meta, npx, lod_file ->
            vendor: lod_method in ['auto', 'negative_controls', 'fixed'] && (lod_file || platforms[meta.platform].products[meta.product].negative_control_lod)
                return [meta, npx, lod_file ?: []]
            export: true
                return [meta, npx, [], []]
        }
    OLINKANALYZE_LOD(ch_input.vendor)

    def ch_vendor = ch_input.vendor
        .map { meta, npx, _lod_file -> [meta, npx] }
        .join(OLINKANALYZE_LOD.out.lod, failOnMismatch: true, failOnDuplicate: true)
        .join(OLINKANALYZE_LOD.out.status, failOnMismatch: true, failOnDuplicate: true)

    NPX_LOD(ch_vendor.mix(ch_input.export), lod_method)

    emit:
    npx           = NPX_LOD.out.npx           // channel: [ val(meta), path(parquet) ], with the columns lod, lod_source and below_lod
    detectability = NPX_LOD.out.detectability // channel: [ val(meta), path(tsv) ]
    sources       = NPX_LOD.out.sources       // channel: [ val(meta), path(tsv) ]
    multiqc       = NPX_LOD.out.multiqc       // channel: [ val(meta), path(tsv) ]
}
