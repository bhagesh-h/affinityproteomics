/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { READ_NPX               } from '../subworkflows/local/read_npx'
include { LOD                    } from '../subworkflows/local/lod'
include { QUALITY_CONTROL        } from '../subworkflows/local/quality_control'
include { NORMALISE              } from '../subworkflows/local/normalise'
include { BRIDGE                 } from '../subworkflows/local/bridge'
include { EXPLORE                } from '../subworkflows/local/explore'
include { ASSOCIATION            } from '../subworkflows/local/association'
include { ENRICHMENT             } from '../subworkflows/local/enrichment'
include { INTERPRET              } from '../subworkflows/local/interpret'
include { GENETICS               } from '../subworkflows/local/genetics'
include { GENOTYPES              } from '../subworkflows/local/genotypes'
include { INTEGRATE              } from '../subworkflows/local/integrate'
include { SCORES                 } from '../subworkflows/local/scores'
include { NPX_ASSOCIATION as MODEL_CHECK } from '../modules/local/npx/association'
include { NPX_MEDIATION          } from '../modules/local/npx/mediation'
include { NPX_PREDICTION         } from '../modules/local/npx/prediction'
include { NPX_SDRF               } from '../modules/local/npx/sdrf'
include { MULTIQC                } from '../modules/nf-core/multiqc/main'
include { paramsSummaryMap       } from 'plugin/nf-schema'
include { paramsSummaryMultiqc   } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { softwareVersionsToYAML } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { methodsDescriptionText } from '../subworkflows/local/utils_nfcore_affinityproteomics_pipeline'
include { unfinished             } from '../subworkflows/local/utils_nfcore_affinityproteomics_pipeline'
include { unfinishedTable        } from '../subworkflows/local/utils_nfcore_affinityproteomics_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow AFFINITYPROTEOMICS {

    take:
    ch_samplesheet       // channel: [ val(meta), path(npx_file) ], one element per NPX file
    ch_lod_files         // channel: [ val(dataset), path(lod_file) ], only datasets with a fixed LOD file
    samples              //    path: sample table, or []
    panel_annotation     //    path: table with corrected names, or []
    id_match             //  string: exact or relaxed
    check_only           // boolean: report errors in the data and stop after the checks
    sdrf                 // boolean: write a draft of the sample table for a submission to PRIDE
    lod_method           //  string: auto, negative_controls, fixed, imported or none
    qc_only              // boolean: stop after the quality control
    within_normalisation //  string: none or intensity
    skip_bridging        // boolean: analyse every dataset on its own
    id_map               //    path: samples that are the same material in two datasets, or []
    models               // channel: value, list of the models as maps, empty without models
    skip_modules         // boolean: do not look for groups of proteins
    skip_differential    // boolean: do not fit the models
    skip_enrichment      // boolean: do not test gene sets
    gene_sets            //    list: GMT files of the user, or []
    gene_set_collections //  string: gene sets to download, separated by commas
    score_sets           //    list: GMT files with sets that were chosen before, or []
    score_models         //    path: published linear models, or []
    aging_clocks         //  string: names of published aging clocks, separated by commas, or null
    replication          //    path: results of an independent study, or []
    ch_genetics          // channel: [ val(meta), path(protein study) or [], path(outcome study), path(linkage reference) or [] ], summary statistics
    genotypes            // channel: value, map with the files of the genotypes and their tables, empty without genotypes
    omics                // channel: value, list of [ meta, matrix ] for each kind of other data of the same people
    skip_activity        // boolean: do not estimate activities from RNA
    activity_signatures  //    path: published responses of cells in their RNA, or [] to download them
    skip_rna_models      // boolean: do not test the RNA with the models
    skip_context         // boolean: no information about the proteins
    context_annotation   //    path: information about the proteins, or [] to download it
    disease_profiles     //    path: published effects of diseases, or []
    multiqc_config
    multiqc_logo
    multiqc_methods_description
    outdir

    main:

    def ch_versions = channel.empty()
    def ch_multiqc_files = channel.empty()
    def ch_unfinished = channel.empty()

    //
    // SUBWORKFLOW: Read and check the exports
    //
    READ_NPX(ch_samplesheet, samples, panel_annotation, id_match, check_only)
    ch_multiqc_files = ch_multiqc_files.mix(READ_NPX.out.multiqc.map { _meta, tables -> tables })

    //
    // MODULE: Draft of the sample table for a submission to PRIDE. Mass spectrometry has other rules
    //
    if (sdrf) {
        def ch_described = READ_NPX.out.npx
            .join(READ_NPX.out.samples, remainder: true)
            .map { meta, npx, table -> [meta, npx, table ?: []] }
            .filter { meta, _npx, _table -> meta.platform != 'massspec' }
        NPX_SDRF(ch_described, models.map { entries -> entries.collectMany { model -> [model.trait, model.time, model.event, model.stratify_by] }.findAll().unique() })
        ch_unfinished = ch_unfinished.mix(unfinished('Draft of the sample table for PRIDE', 'NPX_SDRF', ch_described, NPX_SDRF.out.sdrf))
    }

    //
    // SUBWORKFLOW: Limit of detection, before anything is removed
    //
    def ch_npx = READ_NPX.out.npx
    if (check_only) {
        //
        // MODULE: Can the models answer their questions with these samples? All datasets together, as if they were connected
        //
        MODEL_CHECK(
            READ_NPX.out.npx.toSortedList { a, b -> a[0].id <=> b[0].id }.map { entries -> [[id: 'all'], entries.collect { _meta, npx -> npx }] }.combine(models.flatMap { entries -> entries }),
            READ_NPX.out.samples.map { _meta, table -> table }.toSortedList { a, b -> a.name <=> b.name },
            [],
            []
        )
        ch_multiqc_files = ch_multiqc_files.mix(
            MODEL_CHECK.out.design
                .flatMap { _meta, model, table -> table.splitCsv(header: true, sep: '\t').collect { row -> ["${model.name}: ${row.check}", row.status, row.detail].join('\t') + '\n' } }
                .collectFile(
                    name: 'model_check_mqc.tsv',
                    sort: true,
                    seed: [
                        "# id: 'model_check'",
                        "# section_name: 'Models'",
                        "# description: 'Can the models answer their questions with these samples? A serious problem has to be solved before the run. With several datasets, the check assumes that samples measured in both connect them. Nothing was calculated yet.'",
                        "# plot_type: 'table'",
                        "# pconfig:",
                        "#     id: 'model_check_table'",
                        "#     title: 'Models'",
                        "#     col1_header: 'Model and check'",
                        "#     no_violin: true",
                        "Check\tResult\tDetails"
                    ].join('\n') + '\n'
                )
        )
    } else {
        LOD(READ_NPX.out.npx, ch_lod_files, lod_method)
        ch_npx = LOD.out.npx
        ch_multiqc_files = ch_multiqc_files.mix(LOD.out.multiqc.map { _meta, tables -> tables })

        //
        // SUBWORKFLOW: Quality of the assays and the samples, and identity of the samples
        //
        QUALITY_CONTROL(LOD.out.npx, LOD.out.detectability, READ_NPX.out.samples)
        ch_npx = QUALITY_CONTROL.out.npx
        ch_multiqc_files = ch_multiqc_files.mix(QUALITY_CONTROL.out.multiqc.map { _meta, tables -> tables })

        //
        // SUBWORKFLOW: Differences between the plates
        //
        if (!qc_only) {
            // The traits of the models are compared between the plates. The trait of a survival model is a number
            def traits = models.map { entries -> entries.collect { model -> "${model.trait}:${model.trait_type in ['continuous', 'survival'] ? 'continuous' : 'categorical'}".toString() }.unique() }
            NORMALISE(QUALITY_CONTROL.out.npx, READ_NPX.out.samples, traits, within_normalisation)
            ch_multiqc_files = ch_multiqc_files.mix(NORMALISE.out.multiqc.map { _meta, tables -> tables })

            //
            // SUBWORKFLOW: Connect datasets that share samples
            //
            BRIDGE(NORMALISE.out.npx, READ_NPX.out.samples, id_map, skip_bridging)
            ch_npx = BRIDGE.out.npx
            ch_multiqc_files = ch_multiqc_files.mix(BRIDGE.out.multiqc.map { _meta, tables -> tables })

            //
            // SUBWORKFLOW: Data object, principal components and groups of proteins
            //
            EXPLORE(BRIDGE.out.npx, READ_NPX.out.samples, QUALITY_CONTROL.out.samples, QUALITY_CONTROL.out.assays, skip_differential ? channel.value([]) : models, skip_modules)

            //
            // SUBWORKFLOW: Genetic variants that change the level of a protein
            //
            GENOTYPES(BRIDGE.out.npx, READ_NPX.out.samples, EXPLORE.out.features, genotypes)
            ch_unfinished = EXPLORE.out.unfinished.mix(GENOTYPES.out.unfinished)

            //
            // SUBWORKFLOW: Fit the models of the user
            //
            if (!skip_differential) {
                ASSOCIATION(BRIDGE.out.npx, READ_NPX.out.samples, QUALITY_CONTROL.out.samples, QUALITY_CONTROL.out.assays, models)
                ch_multiqc_files = ch_multiqc_files.mix(ASSOCIATION.out.multiqc)

                //
                // MODULE: How well the proteins predict the trait, for the models that ask for it
                //
                def ch_prediction = BRIDGE.out.npx.map { meta, npx -> [meta.subMap('id'), npx] }.combine(models.flatMap { entries -> entries.findAll { model -> model.prediction } })
                NPX_PREDICTION(
                    ch_prediction,
                    READ_NPX.out.samples.map { _meta, table -> table }.toSortedList { a, b -> a.name <=> b.name }
                )

                //
                // MODULE: Proteins, and groups of them, that could lie between an exposure and an outcome, for the models that ask for it
                //
                def ch_mediation = BRIDGE.out.npx.map { meta, npx -> [meta.subMap('id'), npx] }
                    .mix(EXPLORE.out.group_npx.map { meta, npx -> [[id: "${meta.id}_groups".toString(), groups: true], npx] })
                    .combine(models.flatMap { entries -> entries.findAll { model -> model.mediation } })
                NPX_MEDIATION(
                    ch_mediation,
                    READ_NPX.out.samples.map { _meta, table -> table }.toSortedList { a, b -> a.name <=> b.name }
                )
                ch_unfinished = ch_unfinished
                    .mix(unfinished('Prediction', 'NPX_PREDICTION', ch_prediction, NPX_PREDICTION.out.json))
                    .mix(unfinished('Proteins that could lie in between', 'NPX_MEDIATION', ch_mediation, NPX_MEDIATION.out.json))

                //
                // SUBWORKFLOW: Does genetics support that a protein influences an outcome?
                //
                GENETICS(ch_genetics, GENOTYPES.out.statistics, GENOTYPES.out.summary, ASSOCIATION.out.results)
                ch_unfinished = ch_unfinished.mix(GENETICS.out.unfinished)

                //
                // SUBWORKFLOW: Gene sets whose proteins change together
                //
                def ch_collections = channel.value([])
                def ch_group_sets = channel.empty()
                def ch_gene_sets = ASSOCIATION.out.results.map { meta, model, _table -> [meta, model, []] }
                if (!skip_enrichment) {
                    ENRICHMENT(ASSOCIATION.out.results, EXPLORE.out.members, gene_sets, gene_set_collections)
                    ch_gene_sets = ENRICHMENT.out.gene_sets
                    ch_group_sets = ENRICHMENT.out.group_sets
                    ch_collections = ENRICHMENT.out.collections
                    ch_unfinished = ch_unfinished.mix(ENRICHMENT.out.unfinished)
                }

                //
                // SUBWORKFLOW: One number per sample for each gene set
                //
                SCORES(
                    EXPLORE.out.matrix.join(EXPLORE.out.features).join(EXPLORE.out.samples),
                    BRIDGE.out.products,
                    ch_gene_sets,
                    ch_collections,
                    score_sets,
                    score_models,
                    aging_clocks,
                    READ_NPX.out.samples,
                    QUALITY_CONTROL.out.samples,
                    models
                )

                //
                // SUBWORKFLOW: Other data of the same people
                //
                INTEGRATE(
                    EXPLORE.out.matrix.join(EXPLORE.out.features).join(EXPLORE.out.samples),
                    omics,
                    models,
                    READ_NPX.out.samples,
                    QUALITY_CONTROL.out.samples,
                    skip_activity,
                    activity_signatures,
                    skip_rna_models,
                    ASSOCIATION.out.results,
                    ch_gene_sets,
                    ch_collections
                )

                ch_unfinished = ch_unfinished.mix(SCORES.out.unfinished, INTEGRATE.out.unfinished)

                //
                // SUBWORKFLOW: Evidence grades, sentences and the study report
                //
                INTERPRET(
                    ASSOCIATION.out.results,
                    ASSOCIATION.out.model,
                    ASSOCIATION.out.design,
                    ASSOCIATION.out.context,
                    ASSOCIATION.out.robustness,
                    ch_gene_sets,
                    QUALITY_CONTROL.out.assays,
                    BRIDGE.out.quality,
                    EXPLORE.out.pca.mix(NPX_PREDICTION.out.json.mix(NPX_PREDICTION.out.performance, NPX_PREDICTION.out.calibration, NPX_PREDICTION.out.decisions, NPX_PREDICTION.out.subgroups, NPX_PREDICTION.out.proteins, NPX_PREDICTION.out.panels, NPX_PREDICTION.out.small_panel).map { meta, _model, table -> [meta, table] }, GENETICS.out.genetics, GENETICS.out.absent, GENOTYPES.out.tables, INTEGRATE.out.tables, NPX_MEDIATION.out.json.mix(NPX_MEDIATION.out.mediation).map { meta, _model, table -> [meta, table] }, SCORES.out.sets, SCORES.out.scores, SCORES.out.results.map { meta, _model, table -> [meta, table] }, EXPLORE.out.samples, EXPLORE.out.pca_traits, EXPLORE.out.pca_stability, EXPLORE.out.variance, EXPLORE.out.groups, ch_group_sets, EXPLORE.out.group_results.map { meta, _model, table -> [meta, table] }, BRIDGE.out.agreement.map { table -> [[id: 'platforms'], table] }, BRIDGE.out.plots, ASSOCIATION.out.plots, QUALITY_CONTROL.out.findings, QUALITY_CONTROL.out.identity),
                    READ_NPX.out.samples,
                    models,
                    replication,
                    EXPLORE.out.features,
                    skip_context,
                    context_annotation,
                    disease_profiles,
                    GENETICS.out.genetics,
                    NPX_MEDIATION.out.mediation.filter { meta, _model, _table -> !meta.groups }.map { meta, _model, table -> [meta, table] },
                    GENOTYPES.out.regions,
                    ch_unfinished
                )
                ch_unfinished = ch_unfinished.mix(INTERPRET.out.unfinished)
            }
        }
    }

    //
    // Optional analyses that stopped with an error. The run goes on without them, so they must be easy to see
    //
    ch_unfinished.subscribe { what, step -> log.warn("${what}: ${step} stopped with an error, so this result is missing. The other results are complete. Its message is above. After solving it, start the run again with -resume") }
    ch_multiqc_files = ch_multiqc_files.mix(unfinishedTable(ch_unfinished))

    //
    // Collate and save software versions
    //
    def topic_versions = channel.topic("versions")
        .distinct()
        .branch { entry ->
            versions_file: entry instanceof Path
            versions_tuple: true
        }

    def topic_versions_string = topic_versions.versions_tuple
        .map { process, tool, version ->
            [ process[process.lastIndexOf(':')+1..-1], "  ${tool}: ${version}" ]
        }
        .groupTuple(by:0)
        .map { process, tool_versions ->
            tool_versions.unique().sort()
            "${process}:\n${tool_versions.join('\n')}"
        }

    def ch_collated_versions = softwareVersionsToYAML(ch_versions.mix(topic_versions.versions_file))
        .mix(topic_versions_string)
        .collectFile(
            storeDir: "${outdir}/pipeline_info",
            name:  'affinityproteomics_software_'  + 'mqc_'  + 'versions.yml',
            sort: true,
            newLine: true
        )

    //
    // MODULE: MultiQC
    //
    ch_multiqc_files = ch_multiqc_files.mix(ch_collated_versions)
    def ch_summary_params = paramsSummaryMap(workflow, parameters_schema: "nextflow_schema.json")
    def ch_workflow_summary = channel.value(paramsSummaryMultiqc(ch_summary_params))
    ch_multiqc_files = ch_multiqc_files.mix(ch_workflow_summary.collectFile(name: 'workflow_summary_mqc.yaml'))
    def ch_multiqc_custom_methods_description = multiqc_methods_description
        ? file(multiqc_methods_description, checkIfExists: true)
        : file("${projectDir}/assets/methods_description_template.yml", checkIfExists: true)
    def ch_methods_description = channel.value(methodsDescriptionText(ch_multiqc_custom_methods_description))
    ch_multiqc_files = ch_multiqc_files.mix(ch_methods_description.collectFile(name: 'methods_description_mqc.yaml', sort: true))
    MULTIQC(
        ch_multiqc_files.flatten().collect().map { files ->
            [
                [id: 'affinityproteomics'],
                files,
                multiqc_config
                    ? file(multiqc_config, checkIfExists: true)
                    : file("${projectDir}/assets/multiqc_config.yml", checkIfExists: true),
                multiqc_logo ? file(multiqc_logo, checkIfExists: true) : [],
                [],
                [],
            ]
        }
    )

    emit:
    npx            = ch_npx                      // channel: [ val(meta), path(parquet) ]
    multiqc_report = MULTIQC.out.report.map { _meta, report -> [report] }.toList() // channel: /path/to/multiqc_report.html
    versions       = ch_versions                 // channel: [ path(versions.yml) ]
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
