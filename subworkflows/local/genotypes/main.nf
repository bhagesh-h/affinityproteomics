//
// Which genetic variants of the people change the level of a protein? (M42 to M44)
//

include { NPX_GENOTYPES  } from '../../../modules/local/npx/genotypes'
include { NPX_PHENOTYPES } from '../../../modules/local/npx/phenotypes'
include { NPX_POSITIONS  } from '../../../modules/local/npx/positions'
include { NPX_PQTL       } from '../../../modules/local/npx/pqtl'
include { NPX_PQTLSCAN   } from '../../../modules/local/npx/pqtlscan'
include { REGENIE_STEP1  } from '../../../modules/nf-core/regenie/step1'
include { unfinished     } from '../utils_nfcore_affinityproteomics_pipeline'

workflow GENOTYPES {

    take:
    ch_npx       // channel: [ val(meta), path(parquet) ]
    ch_samples   // channel: [ val(meta), path(tsv) ], matched sample tables
    ch_features  // channel: [ val(meta), path(tsv) ], measured proteins of each analysis
    genotypes    // channel: value, map with the files of the genotypes and their tables, empty without genotypes

    main:
    // Without genotypes nothing is downloaded and nothing runs
    def ch_given = genotypes.filter { given -> given }

    def ch_measured = ch_features.map { _meta, table -> table }.toSortedList { a, b -> a.name <=> b.name }.combine(ch_given).map { row -> row[0..-2] }
    NPX_POSITIONS(
        ch_measured,
        file("${projectDir}/assets/context_sources.yml", checkIfExists: true),
        ch_given.map { given -> given.positions }
    )

    def ch_values = ch_npx.combine(ch_given).map { meta, npx, _given -> [meta.subMap('id'), npx] }
    NPX_PHENOTYPES(
        ch_values,
        ch_samples.map { _meta, table -> table }.toSortedList { a, b -> a.name <=> b.name },
        ch_given.map { given -> given.samples },
        NPX_POSITIONS.out.positions.first()
    )

    def ch_people = NPX_PHENOTYPES.out.phenotypes.map { meta, _values, covariates, people, _proteins -> [meta, people, covariates] }
    NPX_GENOTYPES(
        ch_people,
        ch_given.map { given -> given.files }
    )

    // First step of regenie: one model of the whole genome for each protein. regenie keeps one file open for each protein,
    // and 1024 open files is a common limit, so each task gets 500 proteins
    def ch_model = NPX_GENOTYPES.out.model
        .join(NPX_PHENOTYPES.out.phenotypes, failOnDuplicate: true)
        .join(NPX_GENOTYPES.out.covariates, failOnDuplicate: true)
        .flatMap { meta, pgen, pvar, psam, values, _own, _people, proteins, covariates ->
            def count = proteins.countLines() - 1
            (1..Math.max(1, count)).step(500).collect { first ->
                [meta + [first: first, last: Math.min(count, first + 499)], pgen, pvar, psam, values, covariates]
            }
        }
        .multiMap { meta, pgen, pvar, psam, values, covariates ->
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
    def ch_parts = REGENIE_STEP1.out.predictions
        .join(REGENIE_STEP1.out.loco, failOnDuplicate: true, failOnMismatch: true)
        .map { meta, predictions, loco -> [meta.subMap('id'), meta.first, meta.last, predictions, loco] }
        .combine(ch_ready, by: 0)
        .flatMap { meta, first, last, predictions, loco, pgen, pvar, psam, values, covariates, _people, proteins ->
            def tasks = Math.max(1, Math.ceil((proteins.countLines() - 1) / 25) as int)
            (first..Math.max(first, last)).step(25).collect { from ->
                [groupKey(meta, tasks), pgen, pvar, psam, values, covariates, predictions, loco, proteins, from, Math.min(last, from + 24)]
            }
        }
    NPX_PQTLSCAN(ch_parts)

    // An analysis with a missing part has no result, because its regions would not be complete
    def ch_scanned = NPX_PQTLSCAN.out.results
        .groupTuple()
        .map { key, kept, counts -> [key.target, kept.sort { file -> file.name }, counts.sort { file -> file.name }] }
        .join(ch_ready, failOnDuplicate: true)
    NPX_PQTL(
        ch_scanned,
        ch_given.map { given -> given.consequences },
        ch_given.map { given -> given.published ?: [] }
    )

    def ch_unfinished = unfinished('Positions of the genes', 'NPX_POSITIONS', ch_measured, NPX_POSITIONS.out.positions)
        .mix(unfinished('Values for the genetic variants', 'NPX_PHENOTYPES', ch_values.combine(NPX_POSITIONS.out.positions.map { _table -> true }), NPX_PHENOTYPES.out.json))
        .mix(unfinished('Genotypes', 'NPX_GENOTYPES', ch_people, NPX_GENOTYPES.out.json))
        .mix(unfinished('Genetic variants, first step', 'REGENIE_STEP1', ch_model.genotypes, REGENIE_STEP1.out.predictions))
        .mix(unfinished('Genetic variants, second step', 'NPX_PQTLSCAN', ch_parts.map { row -> [row[0].target] }, NPX_PQTLSCAN.out.results.map { key, _kept, _counts -> [key.target] }))
        .mix(unfinished('Genetic variants', 'NPX_PQTL', ch_scanned, NPX_PQTL.out.json))

    emit:
    regions    = NPX_PQTL.out.regions    // channel: [ val(meta), path(tsv) ]
    causal     = NPX_PQTL.out.causal     // channel: [ val(meta), path(tsv) ]
    proteins   = NPX_PQTL.out.proteins   // channel: [ val(meta), path(tsv) ]
    swaps      = NPX_PQTL.out.swaps      // channel: [ val(meta), path(tsv) ]
    published  = NPX_PQTL.out.published  // channel: [ val(meta), path(tsv) ], variants of a published study in the own data
    statistics = NPX_PQTL.out.statistics // channel: [ val(meta), path(tsv.gz) ], summary statistics
    summary    = NPX_PQTL.out.json       // channel: [ val(meta), path(json) ], number of people, proteins and regions
    tables     = NPX_PQTL.out.regions.mix(NPX_PQTL.out.proteins, NPX_PQTL.out.swaps, NPX_PQTL.out.published, NPX_PQTL.out.json, NPX_PHENOTYPES.out.json, NPX_GENOTYPES.out.json) // channel: [ val(meta), path(table) ], for the report
    unfinished = ch_unfinished            // channel: [ val(what), val(step) ], tasks that stopped with an error
}
