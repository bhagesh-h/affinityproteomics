//
// Which genetic variants of the people change the level of a protein? (M42 to M44)
//

include { NPX_GENOTYPES  } from '../../../modules/local/npx/genotypes'
include { NPX_PHENOTYPES } from '../../../modules/local/npx/phenotypes'
include { NPX_POSITIONS  } from '../../../modules/local/npx/positions'
include { NPX_PQTL       } from '../../../modules/local/npx/pqtl'
include { NPX_PQTLSCAN   } from '../../../modules/local/npx/pqtlscan'
include { REGENIE_STEP1  } from '../../../modules/nf-core/regenie/step1'

workflow GENOTYPES {

    take:
    ch_npx       // channel: [ val(meta), path(parquet) ]
    ch_samples   // channel: [ val(meta), path(tsv) ], matched sample tables
    ch_features  // channel: [ val(meta), path(tsv) ], measured proteins of each analysis
    genotypes    // channel: value, map with the files of the genotypes and their tables, empty without genotypes

    main:
    // Without genotypes nothing is downloaded and nothing runs
    def ch_given = genotypes.filter { given -> given }

    NPX_POSITIONS(
        ch_features.map { _meta, table -> table }.toSortedList { a, b -> a.name <=> b.name }.combine(ch_given).map { row -> row[0..-2] },
        file("${projectDir}/assets/context_sources.yml", checkIfExists: true),
        ch_given.map { given -> given.positions }
    )

    NPX_PHENOTYPES(
        ch_npx.combine(ch_given).map { meta, npx, _given -> [meta.subMap('id'), npx] },
        ch_samples.map { _meta, table -> table }.toSortedList { a, b -> a.name <=> b.name },
        ch_given.map { given -> given.samples },
        NPX_POSITIONS.out.positions.first()
    )

    NPX_GENOTYPES(
        NPX_PHENOTYPES.out.phenotypes.map { meta, _values, covariates, people, _proteins -> [meta, people, covariates] },
        ch_given.map { given -> given.files }
    )

    // First step of regenie: one model of the whole genome for each protein
    def ch_model = NPX_GENOTYPES.out.model
        .join(NPX_PHENOTYPES.out.phenotypes, failOnDuplicate: true)
        .join(NPX_GENOTYPES.out.covariates, failOnDuplicate: true)
        .multiMap { meta, pgen, pvar, psam, values, _own, _people, _proteins, covariates ->
            genotypes: [meta, pgen, pvar, psam]
            values: [meta, values]
            covariates: [meta, covariates]
        }
    REGENIE_STEP1(ch_model.genotypes, ch_model.values, ch_model.covariates, 1000)

    // Second step: every variant, with 25 proteins in each task
    def ch_ready = NPX_GENOTYPES.out.genotypes
        .join(NPX_PHENOTYPES.out.phenotypes, failOnDuplicate: true)
        .join(NPX_GENOTYPES.out.covariates, failOnDuplicate: true)
        .map { meta, pgen, pvar, psam, values, _own, people, proteins, covariates -> [meta, pgen, pvar, psam, values, covariates, people, proteins] }
    def ch_parts = ch_ready
        .join(REGENIE_STEP1.out.predictions, failOnDuplicate: true, failOnMismatch: true)
        .join(REGENIE_STEP1.out.loco, failOnDuplicate: true, failOnMismatch: true)
        .flatMap { meta, pgen, pvar, psam, values, covariates, _people, proteins, predictions, loco ->
            def count = proteins.countLines() - 1
            (0..<Math.max(1, Math.ceil(count / 25) as int)).collect { part ->
                [groupKey(meta, Math.max(1, Math.ceil(count / 25) as int)), pgen, pvar, psam, values, covariates, predictions, loco, proteins, part * 25 + 1, Math.min(count, (part + 1) * 25)]
            }
        }
    NPX_PQTLSCAN(ch_parts)

    NPX_PQTL(
        NPX_PQTLSCAN.out.results
            .groupTuple()
            .map { key, kept, counts -> [key.target, kept.sort { file -> file.name }, counts.sort { file -> file.name }] }
            .join(ch_ready, failOnDuplicate: true, failOnMismatch: true),
        ch_given.map { given -> given.consequences },
        ch_given.map { given -> given.published ?: [] }
    )

    emit:
    regions    = NPX_PQTL.out.regions    // channel: [ val(meta), path(tsv) ]
    causal     = NPX_PQTL.out.causal     // channel: [ val(meta), path(tsv) ]
    proteins   = NPX_PQTL.out.proteins   // channel: [ val(meta), path(tsv) ]
    swaps      = NPX_PQTL.out.swaps      // channel: [ val(meta), path(tsv) ]
    published  = NPX_PQTL.out.published  // channel: [ val(meta), path(tsv) ], variants of a published study in the own data
    statistics = NPX_PQTL.out.statistics // channel: [ val(meta), path(tsv.gz) ], summary statistics
    summary    = NPX_PQTL.out.json       // channel: [ val(meta), path(json) ], number of people, proteins and regions
    tables     = NPX_PQTL.out.regions.mix(NPX_PQTL.out.proteins, NPX_PQTL.out.swaps, NPX_PQTL.out.published, NPX_PQTL.out.json, NPX_PHENOTYPES.out.json, NPX_GENOTYPES.out.json) // channel: [ val(meta), path(table) ], for the report
}
