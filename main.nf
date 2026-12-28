#!/usr/bin/env nextflow
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    bhagesh-h/affinityproteomics
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Github : https://github.com/bhagesh-h/affinityproteomics
----------------------------------------------------------------------------------------
*/

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS / WORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { AFFINITYPROTEOMICS  } from './workflows/affinityproteomics'
include { PIPELINE_INITIALISATION } from './subworkflows/local/utils_nfcore_affinityproteomics_pipeline'
include { PIPELINE_COMPLETION     } from './subworkflows/local/utils_nfcore_affinityproteomics_pipeline'
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    NAMED WORKFLOWS FOR PIPELINE
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// WORKFLOW: Run main analysis pipeline depending on type of input
//
workflow BHAGESHH_AFFINITYPROTEOMICS {

    take:
    samplesheet // channel: [ val(meta), path(npx_file) ], one element per row of --input
    lod_files   // channel: [ val(dataset), path(lod_file) ]
    samples     //    path: sample table, or []
    models      // channel: value, list of the models as maps
    replication //    path: results of an independent study, or []
    genetics    // channel: [ val(meta), path(protein study) or [], path(outcome study), path(linkage reference) or [] ], summary statistics
    genotypes   // channel: value, map with the files of the genotypes, empty without genotypes
    omics       // channel: value, list of [ meta, matrix ] for each kind of other data of the same people

    main:

    //
    // WORKFLOW: Run pipeline
    //
    AFFINITYPROTEOMICS (
        samplesheet,
        lod_files,
        samples,
        params.panel_annotation ? file(params.panel_annotation, checkIfExists: true) : [],
        params.id_match,
        params.check_only,
        params.sdrf,
        params.lod_method,
        params.qc_only,
        params.within_normalisation,
        params.skip_bridging,
        params.id_map ? file(params.id_map, checkIfExists: true) : [],
        models,
        params.skip_modules,
        params.skip_differential,
        params.skip_enrichment,
        params.gene_sets ? files(params.gene_sets, checkIfExists: true).sort { gmt -> gmt.name } : [],
        params.gene_set_collections,
        params.score_sets ? [file(params.score_sets, checkIfExists: true)] : [],
        params.score_models ? file(params.score_models, checkIfExists: true) : [],
        params.aging_clocks,
        replication,
        genetics,
        genotypes,
        omics,
        params.skip_activity,
        params.activity_signatures ? file(params.activity_signatures, checkIfExists: true) : [],
        params.skip_rna_models,
        params.skip_context,
        params.context_annotation ? file(params.context_annotation, checkIfExists: true) : [],
        params.disease_profiles ? file(params.disease_profiles, checkIfExists: true) : [],
        params.multiqc_config,
        params.multiqc_logo,
        params.multiqc_methods_description,
        params.outdir,
    )
    emit:
    multiqc_report = AFFINITYPROTEOMICS.out.multiqc_report // channel: /path/to/multiqc_report.html
}
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow {

    main:
    //
    // SUBWORKFLOW: Run initialisation tasks
    //
    PIPELINE_INITIALISATION (
        params.version,
        params.validate_params,
        params.monochrome_logs,
        args,
        params.outdir,
        params.input,
        params.samples,
        params.models,
        params.replication,
        params.disease_profiles,
        params.score_models,
        params.aging_clocks,
        params.accept_noncommercial_clocks,
        params.genetic_studies,
        params.confirm_genetic_assumptions,
        params.genotypes,
        params.genotype_build,
        params.genotype_samples,
        params.genotype_covariates,
        params.gene_positions,
        params.variant_consequences,
        params.published_pqtl,
        params.omics,
        params.id_map,
        params.lod_method,
        params.lod_group,
        params.within_normalisation,
        params.allow_unrandomised_intensity,
        params.help,
        params.help_full,
        params.show_hidden
    )

    //
    // WORKFLOW: Run main workflow
    //
    BHAGESHH_AFFINITYPROTEOMICS (
        PIPELINE_INITIALISATION.out.samplesheet,
        PIPELINE_INITIALISATION.out.lod_files,
        PIPELINE_INITIALISATION.out.samples,
        PIPELINE_INITIALISATION.out.models,
        PIPELINE_INITIALISATION.out.replication,
        PIPELINE_INITIALISATION.out.genetics,
        PIPELINE_INITIALISATION.out.genotypes,
        PIPELINE_INITIALISATION.out.omics
    )
    //
    // SUBWORKFLOW: Run completion tasks
    //
    PIPELINE_COMPLETION (
        params.email,
        params.email_on_fail,
        params.plaintext_email,
        params.outdir,
        params.monochrome_logs,
        BHAGESHH_AFFINITYPROTEOMICS.out.multiqc_report
    )
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
