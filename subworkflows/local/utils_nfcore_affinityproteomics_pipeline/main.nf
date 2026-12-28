//
// Subworkflow with functionality specific to the bhagesh-h/affinityproteomics pipeline
//

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { UTILS_NFSCHEMA_PLUGIN     } from '../../nf-core/utils_nfschema_plugin'
include { paramsSummaryMap          } from 'plugin/nf-schema'
include { samplesheetToList         } from 'plugin/nf-schema'
include { paramsHelp                } from 'plugin/nf-schema'
include { completionEmail           } from '../../nf-core/utils_nfcore_pipeline'
include { completionSummary         } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NFCORE_PIPELINE     } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NEXTFLOW_PIPELINE   } from '../../nf-core/utils_nextflow_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW TO INITIALISE PIPELINE
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PIPELINE_INITIALISATION {

    take:
    version                      // boolean: Display version and exit
    validate_params              // boolean: Boolean whether to validate parameters against the schema at runtime
    monochrome_logs              // boolean: Do not use coloured log outputs
    nextflow_cli_args            //   array: List of positional nextflow CLI args
    outdir                       //  string: The output directory where the results will be saved
    input                        //  string: Path to input samplesheet
    samples                      //  string: Path to the sample table (optional)
    models                       //  string: Path to the model definitions (optional)
    replication                  //  string: Path to the results of an independent study (optional)
    disease_profiles             //  string: Path to published effects of diseases (optional)
    score_models                 //  string: Path to a table with published linear models (optional)
    aging_clocks                 //  string: Names of published aging clocks, separated by commas (optional)
    accept_noncommercial_clocks  // boolean: The user has read the licences that forbid commercial use
    genetic_studies              //  string: Path to a table with genetic studies (optional)
    confirm_genetic_assumptions  // boolean: The user knows the assumptions of Mendelian randomisation
    genotypes                    //  string: Path to the genotypes of the people (optional)
    genotype_build               //  string: GRCh37 or GRCh38
    genotype_samples             //  string: Path to a table that links the IDs (optional)
    genotype_covariates          //  string: Columns of the sample table, separated by commas (optional)
    gene_positions               //  string: Path to the positions of the genes (optional)
    variant_consequences         //  string: Path to the consequences of the variants (optional)
    published_pqtl               //  string: Path to the variants of a published protein study (optional)
    omics                        //  string: Path to a table with other data of the same people (optional)
    id_map                       //  string: Path to a table with samples that are the same material in two datasets (optional)
    lod_method                   //  string: Source of the limit of detection
    lod_group                    //  string: Column of the sample table for the share below the limit of detection (optional)
    within_normalisation         //  string: none or intensity
    allow_unrandomised_intensity // boolean: Intensity normalisation without proof that the samples were randomised
    help                         // boolean: Display help message and exit
    help_full                    // boolean: Show the full help message
    show_hidden                  // boolean: Show hidden parameters in the help message

    main:

    ch_versions = channel.empty()

    //
    // Print version and exit if required and dump pipeline parameters to JSON file
    //
    UTILS_NEXTFLOW_PIPELINE (
        version,
        true,
        outdir,
        workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1
    )

    //
    // Validate parameters and generate parameter summary to stdout
    //

    def before_text = ""
    def after_text = ""
    if (monochrome_logs) {
        before_text = before_text.replaceAll(/\033\[[0-9;]*m/, '')
    }

    command = "nextflow run ${workflow.manifest.name} -profile <docker/singularity/.../institute> --input samplesheet.csv --outdir <OUTDIR>"

    UTILS_NFSCHEMA_PLUGIN (
        workflow,
        validate_params,
        null,
        help,
        help_full,
        show_hidden,
        before_text,
        after_text,
        command,
        null
    )

    //
    // Check config provided to the pipeline
    //
    UTILS_NFCORE_PIPELINE (
        nextflow_cli_args
    )

    //
    // Samplesheet: one element per NPX file, [ meta, npx_file ], and the fixed LOD file of each dataset
    //
    def sheet = validateDatasets(samplesheetToList(input, "${projectDir}/assets/schema_input.json"), file(input).parent, lod_method)
    def files = sheet.files

    //
    // Sample table and models: check that they agree with the samplesheet and
    // with each other before any task starts
    //
    if (models && !samples) {
        error("--models needs --samples, the table with one row per sample.")
    }
    if (replication && !models) {
        error("--replication needs --models. The results of the independent study are compared with the results of the models.")
    }
    if (disease_profiles && !models) {
        error("--disease_profiles needs --models. The published effects are compared with the results of the models.")
    }
    if (lod_group && !samples) {
        error("--lod_group needs --samples, the table with one row per sample.")
    }
    if (within_normalisation == 'intensity' && !models && !allow_unrandomised_intensity) {
        error("--within_normalisation intensity needs --models, so that the traits can be compared between the plates. If you know that the samples were randomised over the plates, use --allow_unrandomised_intensity.")
    }
    def concentrations = files.findAll { meta, _npx_file -> meta.quant_type == 'QUANT' }.collect { meta, _npx_file -> meta.id }.unique()
    if (within_normalisation == 'intensity' && concentrations) {
        error("--within_normalisation intensity is for NPX values only. These datasets have concentrations: ${shortList(concentrations)}")
    }
    def others = files.findAll { meta, _npx_file -> meta.platform != 'olink' }.collect { meta, _npx_file -> meta.id }.unique()
    if (within_normalisation == 'intensity' && others) {
        error("--within_normalisation intensity uses the method of Olink. These datasets come from another platform and are already normalised by the vendor: ${shortList(others)}")
    }
    def sample_rows = samples ? validateSamples(samples, files.collect { meta, _npx_file -> meta.id }.unique(), lod_group) : []
    if (id_map) {
        if (!samples) {
            error("--id_map needs --samples, the table with one row per sample.")
        }
        validateIdMap(id_map, files.collect { meta, _npx_file -> meta.id }.unique())
    }
    def model_list = models ? validateModels(models, sample_rows) : []
    if (replication) {
        validateReplication(replication, model_list)
    }

    if (disease_profiles) {
        samplesheetToList(disease_profiles, "${projectDir}/assets/schema_disease_profiles.json")
    }
    if (score_models) {
        validateScoreModels(score_models)
    }
    if (aging_clocks) {
        validateClocks(aging_clocks, accept_noncommercial_clocks)
    }

    if (genotypes && !samples) {
        error("--genotypes needs --samples, the table with one row per sample. It links the proteins and the genotypes of the same people.")
    }
    if (published_pqtl && !genotypes) {
        error("--published_pqtl needs --genotypes. The published variants are compared with those of your own study. To use a published study without own genotypes, see --genetic_studies.")
    }
    def genotype_files = genotypes ? validateGenotypes(genotypes, genotype_build, genotype_samples, genotype_covariates, gene_positions, variant_consequences, published_pqtl, sample_rows) : [:]
    def genetic_pairs = genetic_studies ? validateGenetics(genetic_studies, confirm_genetic_assumptions, model_list, genotypes ? genotype_build : null, genotype_files.files) : []

    if (omics && !samples) {
        error("--omics needs --samples, the table with one row per sample. It links the data of the same people.")
    }
    def omics_list = omics ? validateOmics(omics, sample_rows) : []

    emit:
    samplesheet = channel.fromList(files)                                         // channel: [ val(meta), path(npx_file) ]
    lod_files   = channel.fromList(sheet.lod_files)               // channel: [ val(dataset), path(lod_file) ], only datasets with a fixed LOD file
    samples     = samples ? file(samples, checkIfExists: true) : [] //    path: sample table, or []
    models      = channel.value(model_list)                       // channel: value, list of the models as maps
    replication = replication ? file(replication, checkIfExists: true) : [] //    path: results of an independent study, or []
    genetics    = channel.fromList(genetic_pairs)                 // channel: [ val(meta), path(protein study) or [], path(outcome study), path(linkage reference) or [] ]
    genotypes   = channel.value(genotype_files)                   // channel: value, map with the files of the genotypes and their tables
    omics       = channel.value(omics_list)                       // channel: value, list of [ meta, matrix ] for each kind of other data
    versions    = ch_versions
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW FOR PIPELINE COMPLETION
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PIPELINE_COMPLETION {

    take:
    email           //  string: email address
    email_on_fail   //  string: email address sent on pipeline failure
    plaintext_email // boolean: Send plain-text email instead of HTML
    outdir          //    path: Path to output directory where results will be published
    monochrome_logs // boolean: Disable ANSI colour codes in log output
    multiqc_report  //  string: Path to MultiQC report

    main:
    summary_params = paramsSummaryMap(workflow, parameters_schema: "nextflow_schema.json")
    def multiqc_reports = multiqc_report.toList()

    //
    // Completion email and summary
    //
    workflow.onComplete {
        if (email || email_on_fail) {
            completionEmail(
                summary_params,
                email,
                email_on_fail,
                plaintext_email,
                outdir,
                monochrome_logs,
                multiqc_reports.isBound() ? multiqc_reports.getVal() : [],
            )
        }

        completionSummary(monochrome_logs)

    }

    workflow.onError {
        log.error "Pipeline failed. Please refer to troubleshooting docs for common issues: https://nf-co.re/docs/running/troubleshooting"
    }
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// Tasks of an optional analysis that started and gave no result, because an error was ignored.
// Both channels have the meta map first if there is one, and the model as a second map if there is one
//
def unfinished(what, step, ch_started, ch_finished) {
    return ch_started
        .map { entry -> [taskName(entry), 1] }
        .mix(ch_finished.map { entry -> [taskName(entry), -1] })
        .groupTuple()
        .filter { _name, counts -> counts.sum() > 0 }
        .map { label, _counts -> [label ? "${what} (${label})".toString() : what, step] }
}

//
// Name of a task: the analysis, the kind of other data and the model, as far as it has them
//
def taskName(entry) {
    def maps = (entry instanceof List ? entry : [entry]).findAll { part -> part instanceof Map }
    return [maps ? maps[0].id : null, maps ? maps[0].data : null, maps.size() > 1 ? maps[1].name : null].findAll().join(', ')
}

//
// Table of these tasks for the reports. There is no file if everything is complete
//
def unfinishedTable(ch_unfinished) {
    return ch_unfinished
        .map { what, step -> "${what}\t${step}\n" }
        .collectFile(
            name: 'not_finished_mqc.tsv',
            sort: true,
            seed: [
                "# id: 'not_finished'",
                "# section_name: 'Not finished'",
                "# description: 'These optional analyses stopped with an error, so their results are missing. The other results are complete. The error is in the messages of the run. After solving it, start the run again with -resume.'",
                "# plot_type: 'table'",
                "# pconfig:",
                "#     id: 'not_finished_table'",
                "#     title: 'Not finished'",
                "#     col1_header: 'What is missing'",
                "#     no_violin: true",
                "What\tStep"
            ].join('\n') + '\n'
        )
}

//
// Every file of a dataset must describe the same project: one product, one sample
// material and one kind of values. Adds the platform and a fixed file number.
//
def validateDatasets(sheet, folder, lod_method) {
    def problems = []
    // Each product belongs to one platform
    def platforms = new org.yaml.snakeyaml.Yaml().load(file("${projectDir}/assets/platforms.yml", checkIfExists: true).text).findAll { _name, rules -> rules.products }
    def platform_of = { product -> platforms.find { _name, rules -> product in rules.products.keySet() }.key }
    // Relative paths start at the folder of the samplesheet
    def resolved = { path -> path ==~ /^(\/|[A-Za-z][A-Za-z0-9+.-]*:\/\/).*/ ? file(path) : folder.resolve(path) }
    def rows = sheet.collect { meta, npx_file, _lod_file -> [meta, resolved.call(npx_file)] }
    def lod_files = sheet.findAll { _meta, _npx_file, lod_file -> lod_file }
        .groupBy { meta, _npx_file, _lod_file -> meta.id }
        .collectEntries { dataset, entries -> [dataset, entries.collect { _meta, _npx_file, lod_file -> resolved.call(lod_file) }.unique()] }
    rows.collect { meta, _npx_file -> meta.id }.unique().findAll { id -> id in ['bridged', 'meta'] }.each { id ->
        problems << "the name '${id}' is used by the pipeline, choose another name for this dataset"
    }
    problems.addAll(missingFiles(rows.collect { _meta, npx_file -> npx_file } + lod_files.values().flatten()))
    rows.groupBy { meta, _npx_file -> meta.id }.each { dataset, entries ->
        ['product', 'matrix', 'quant_type'].each { column ->
            def found = entries.collect { meta, _npx_file -> meta[column] }.unique()
            if (found.size() > 1) {
                def advice = column == 'matrix' ? ' Values of different sample materials cannot be analysed as one dataset. Use one dataset for each.' : ''
                problems << "dataset '${dataset}' has several values in column '${column}': ${found.join(', ')}.${advice}"
            }
        }
    }
    def foreign = rows.findAll { meta, _npx_file -> platform_of.call(meta.product) != 'olink' && (meta.quant_type == 'QUANT' || lod_files.containsKey(meta.id)) }.collect { meta, _npx_file -> meta.id }.unique()
    if (foreign) {
        problems << "'quant_type' QUANT and 'lod_file' are for Olink data only. Remove them for: ${foreign.join(', ')}"
    }
    lod_files.findAll { _dataset, paths -> paths.size() > 1 }.each { dataset, paths ->
        problems << "dataset '${dataset}' has several files in column 'lod_file': ${paths.collect { path -> path.name }.join(', ')}. Give one file for the whole dataset"
    }
    def without = lod_method == 'fixed' ? rows.collect { meta, _npx_file -> meta.id }.unique() - lod_files.keySet() : []
    if (without) {
        problems << "--lod_method fixed needs the column 'lod_file' for: ${without.join(', ')}"
    }
    def repeated = rows.countBy { _meta, npx_file -> npx_file.toString() }.findAll { _path, n -> n > 1 }.keySet()
    if (repeated) {
        problems << "these files are listed more than once: ${repeated.collect { path -> file(path).name }.join(', ')}"
    }
    if (problems) {
        error("Samplesheet:\n  - ${problems.join('\n  - ')}")
    }
    def sizes = rows.countBy { meta, _npx_file -> meta.id }
    def number = [:]
    def files = rows.collect { meta, npx_file ->
        number[meta.id] = (number[meta.id] ?: 0) + 1
        [meta + [platform: platform_of.call(meta.product), file_index: number[meta.id], n_files: sizes[meta.id]], npx_file]
    }
    return [files: files, lod_files: lod_files.collect { dataset, paths -> [dataset, paths[0]] }]
}

//
// Messages for files that cannot be opened. A server can refuse a connection for a moment, so online files are asked for again
//
def missingFiles(paths) {
    def online = { path -> path.toUriString() ==~ /^(https?|ftp):.*/ }
    def absent = paths.findAll { path -> !path.exists() }
    (1..4).each { _again ->
        if (absent.any(online)) {
            sleep(8000)
            absent = absent.findAll { path -> !online.call(path) || !path.exists() }
        }
    }
    def (remote, local) = absent.split(online)
    return (local ? ["these files do not exist: ${shortList(local)}"] : []) +
        (remote ? ["these files do not exist, or their server does not answer: ${shortList(remote.collect { path -> path.toUriString() })}"] : [])
}

//
// The first five entries of a list, for messages
//
def shortList(entries) {
    return entries.take(5).join(', ') + (entries.size() > 5 ? " and ${entries.size() - 5} more" : '')
}

//
// Sample table: unique IDs, known datasets, a reason for every exclusion.
// Read as text, so that IDs keep their leading zeros. Messages name columns and
// samples, never phenotype values.
//
def validateSamples(samples, datasets, lod_group) {
    def path = file(samples, checkIfExists: true)
    def rows = path.splitCsv(header: true, sep: path.name.toLowerCase().endsWith('.tsv') ? '\t' : ',', strip: true)
    def problems = []
    def reserved = ['sample_id_table', 'match', 'sample_uid', 'value', 'feature_id']
    def clashes = reserved.intersect(rows[0].keySet() as List)
    if (clashes) {
        problems << "these column names are used by the pipeline, rename them: ${clashes.join(', ')}"
    }
    def repeated = rows.countBy { row -> [row.dataset, row.sample_id] }.findAll { _key, n -> n > 1 }.keySet().collect { key -> key[1] }
    if (repeated) {
        problems << "these samples appear more than once in their dataset: ${shortList(repeated)}"
    }
    def unknown = rows.collect { row -> row.dataset }.unique() - datasets
    if (unknown) {
        problems << "these datasets are not in the samplesheet: ${shortList(unknown)}"
    }
    def unexplained = rows.findAll { row -> row.exclude?.toLowerCase() == 'true' && !row.exclude_reason }.collect { row -> row.sample_id }
    if (unexplained) {
        problems << "these samples are excluded without an exclude_reason: ${shortList(unexplained)}"
    }
    if (lod_group && !rows[0].containsKey(lod_group)) {
        problems << "it has no column '${lod_group}', which --lod_group asks for"
    }
    else if (lod_group) {
        def ungrouped = datasets.findAll { dataset -> !rows.any { row -> row.dataset == dataset && row[lod_group] } }
        if (ungrouped) {
            problems << "the column '${lod_group}' of --lod_group is empty for the dataset(s): ${shortList(ungrouped)}"
        }
    }
    if (problems) {
        error("Sample table:\n  - ${problems.join('\n  - ')}")
    }
    def without = datasets - rows.collect { row -> row.dataset }
    if (without) {
        log.warn("Sample table: no rows for the dataset(s) ${without.join(', ')}")
    }
    log.info("Sample table: ${rows.size()} samples of ${rows.collect { row -> row.subject_id }.unique().size()} subjects, ${rows[0].size()} columns")
    return rows
}

//
// Models: columns exist, levels exist, enough samples, and repeated samples of one
// subject are not treated as independent. Returns the models
//
def validateModels(models, sample_rows) {
    def path = file(models, checkIfExists: true)
    def entries = new org.yaml.snakeyaml.Yaml().load(path.text)
    def columns = sample_rows[0].keySet()
    def problems = []
    def repeated = entries.countBy { model -> model.name }.findAll { _name, n -> n > 1 }.keySet()
    if (repeated) {
        problems << "these model names are used more than once: ${repeated.join(', ')}"
    }
    entries.each { model ->
        def fixed = (model.covariates ?: []).findAll { covariate -> !covariate.startsWith('@') }
        def causes = (model.mediation?.common_causes ?: [:]).values().flatten().unique()
        def named = [model.trait, model.time, model.event, model.interaction, model.stratify_by, model.subset?.column, model.mediation?.outcome] + fixed + causes + (model.random ?: [])
        def missing = named.findAll { column -> column && !(column in columns) }.unique()
        if (missing) {
            problems << "model '${model.name}' uses columns that are not in the sample table: ${missing.join(', ')}"
            return
        }
        if (model.trait in fixed) {
            problems << "model '${model.name}' has its trait '${model.trait}' among the covariates"
        }
        if (model.validate_on && !model.prediction) {
            problems << "model '${model.name}' has 'validate_on', which needs 'prediction: true'"
        }
        if (model.prediction && !(model.trait_type in ['binary', 'continuous', 'survival'])) {
            problems << "model '${model.name}': a prediction needs a binary, continuous or survival trait"
        }
        if (model.mediation && !(model.trait_type in ['binary', 'continuous'])) {
            problems << "model '${model.name}': for a mediation the trait is the exposure, and it must be binary or continuous"
        }
        if (model.mediation && model.random) {
            problems << "model '${model.name}': a mediation needs one sample for each person. Choose one time point with 'subset' and leave out 'random'"
        }
        if (model.mediation && model.mediation.outcome in [model.trait] + fixed) {
            problems << "model '${model.name}': the outcome of the mediation is also the trait or a covariate"
        }
        if (causes.any { cause -> cause in [model.trait, model.mediation.outcome] }) {
            problems << "model '${model.name}': the exposure or the outcome of the mediation is also among its 'common_causes'"
        }
        if (model.prediction && model.random) {
            problems << "model '${model.name}': a prediction needs one sample for each person. Choose one time point with 'subset' and leave out 'random'"
        }
        def unknown = (model.validate_on ?: []) - sample_rows.collect { row -> row.dataset }.unique()
        if (unknown) {
            problems << "model '${model.name}': these datasets of 'validate_on' are not in the sample table: ${unknown.join(', ')}"
        }
        def accepted = model.subset ? (model.subset.in ?: [model.subset.equals]).collect { value -> value.toString() } : []
        def rows = sample_rows.findAll { row -> row.exclude?.toLowerCase() != 'true' && row[model.trait] && (!model.subset || row[model.subset.column] in accepted) }
        if (model.trait_type in ['continuous', 'survival'] && rows.any { row -> !row[model.trait].isNumber() }) {
            problems << "model '${model.name}': the trait '${model.trait}' has values that are not numbers"
        }
        def levels = rows.collect { row -> row[model.trait] }.unique()
        if (model.trait_type == 'binary' && levels.size() != 2) {
            problems << "model '${model.name}': the binary trait '${model.trait}' has ${levels.size()} levels instead of 2"
        }
        def wanted = ((model.reference != null ? [model.reference] : []) + (model.levels ?: [])).collect { level -> level.toString() }
        if (model.trait_type in ['binary', 'categorical', 'ordinal'] && !levels.containsAll(wanted)) {
            problems << "model '${model.name}': the reference or levels given in the model do not all occur in the column '${model.trait}'"
        }
        def min_n = model.min_n ?: 20
        if (rows.size() < min_n) {
            problems << "model '${model.name}' has ${rows.size()} samples with a value for '${model.trait}', fewer than min_n (${min_n})"
        }
        // Replicates count once; the same sample measured in two datasets is a bridge sample
        def units = rows.groupBy { row -> [row.dataset, row.subject_id] }
            .collectEntries { key, group -> [key, group.collect { row -> row.replicate_group ?: row.sample_id }.unique().size()] }
        def several = units.count { _key, n -> n > 1 }
        if (several && !('subject_id' in (model.random ?: []))) {
            problems << "model '${model.name}': ${several} subject(s) have more than one sample. They are not independent. Add 'random: [subject_id]', choose one time point with 'subset', or give repeated measurements of one sample the same 'replicate_group'"
        }
    }
    if (problems) {
        error("Models:\n  - ${problems.join('\n  - ')}")
    }
    log.info("Models: ${entries.size()} checked (${entries.collect { model -> model.name }.join(', ')})")
    return entries
}

//
// Independent study: every row belongs to a model, and names it if there are several
//
def validateReplication(replication, model_list) {
    def path = file(replication, checkIfExists: true)
    def rows = path.splitCsv(header: true, sep: path.name.toLowerCase().endsWith('.tsv') ? '\t' : ',', strip: true)
    def names = model_list.collect { model -> model.name }
    def problems = []
    if (names.size() > 1 && rows.any { row -> !row.model }) {
        problems << "there are several models, so the column 'model' must name one of them in every row: ${shortList(names)}"
    }
    def unknown = rows.collect { row -> row.model }.findAll { name -> name }.unique() - names
    if (unknown) {
        problems << "these models are not in --models: ${shortList(unknown)}"
    }
    def repeated = rows.countBy { row -> [row.model, row.contrast, row.uniprot] }.findAll { _key, n -> n > 1 }.keySet().collect { key -> key[2] }
    if (repeated) {
        problems << "these proteins have more than one row for the same model and comparison: ${shortList(repeated)}"
    }
    if (problems) {
        error("Independent study:\n  - ${problems.join('\n  - ')}")
    }
    log.info("Independent study: ${rows.size()} results")
}

//
// Samples that are the same material in two datasets
//
def validateIdMap(id_map, datasets) {
    def path = file(id_map, checkIfExists: true)
    def rows = path.splitCsv(header: true, sep: path.name.toLowerCase().endsWith('.tsv') ? '\t' : ',', strip: true)
    def problems = []
    def unknown = rows.collectMany { row -> [row.dataset_1, row.dataset_2] }.unique() - datasets
    if (unknown) {
        problems << "these datasets are not in the samplesheet: ${shortList(unknown)}"
    }
    def alone = rows.findAll { row -> row.dataset_1 == row.dataset_2 }.collect { row -> row.sample_id_1 }
    if (alone) {
        problems << "both samples of a row are in the same dataset: ${shortList(alone)}. Repeated measurements in one dataset get the same 'replicate_group' in the sample table"
    }
    // A sample can be in several pairs only if they lead to different datasets
    def repeated = rows.collectMany { row -> [[row.dataset_1, row.sample_id_1, row.dataset_2], [row.dataset_2, row.sample_id_2, row.dataset_1]] }
        .countBy { side -> side }
        .findAll { _side, n -> n > 1 }
        .keySet()
        .collect { side -> side[1] }
    if (repeated) {
        problems << "these samples are linked more than once with the same dataset: ${shortList(repeated)}"
    }
    if (problems) {
        error("--id_map:\n  - ${problems.join('\n  - ')}")
    }
    log.info("Samples linked by --id_map: ${rows.size()}")
}

//
// Other data of the same people: one finished matrix for each kind
//
def validateOmics(omics, sample_rows) {
    def path = file(omics, checkIfExists: true)
    def rows = path.splitCsv(header: true, sep: path.name.toLowerCase().endsWith('.tsv') ? '\t' : ',', strip: true)
    def problems = []
    def resolved = { name -> name ==~ /^(\/|[A-Za-z][A-Za-z0-9+.-]*:\/\/).*/ ? file(name) : path.parent.resolve(name) }
    problems.addAll(missingFiles(rows.collect { row -> resolved.call(row.matrix) }))
    def repeated = rows.countBy { row -> row.name }.findAll { _name, n -> n > 1 }.keySet()
    if (repeated) {
        problems << "these names are used more than once: ${shortList(repeated)}"
    }
    def same_file = rows.countBy { row -> resolved.call(row.matrix).name }.findAll { _name, n -> n > 1 }.keySet()
    if (same_file) {
        problems << "several matrices have the same file name, also in different folders: ${shortList(same_file)}"
    }
    if (rows.any { row -> row.name == 'proteins' }) {
        problems << "the name 'proteins' is used by the pipeline, choose another name"
    }
    def missing = rows.collect { row -> row.sample_column ?: 'subject_id' }.unique().findAll { column -> !(column in sample_rows[0].keySet()) }
    if (missing) {
        problems << "these columns are not in the sample table: ${shortList(missing)}"
    }
    if (problems) {
        error("Other data of the same people:\n  - ${problems.join('\n  - ')}")
    }
    log.info("Other data of the same people: ${rows.collect { row -> row.name }.join(', ')}")
    return rows.collect { row -> [[name: row.name, type: row.type, is_log_scale: row.is_log_scale.toBoolean(), sample_column: row.sample_column ?: 'subject_id'], resolved.call(row.matrix)] }
}

//
// All files of genotypes in PLINK or BGEN format, or the one VCF or BCF file
//
def genotypeFiles(main_file) {
    def stem = main_file.name.replaceFirst(/\.(pgen|bed|bgen|vcf|vcf\.gz|bcf)$/, '')
    def partners = main_file.name.endsWith('.pgen') ? [['pvar', 'pvar.zst'], ['psam']] : main_file.name.endsWith('.bed') ? [['bim'], ['fam']] : main_file.name.endsWith('.bgen') ? [['sample']] : []
    return [main_file] + partners.collect { endings ->
        def found = endings.collect { ending -> main_file.parent.resolve("${stem}.${ending}") }.find { one -> one.exists() }
        if (!found) {
            error("The file ${stem}.${endings.join(' or ')} is missing. It must lie next to ${main_file.name}.")
        }
        found
    }
}

//
// Genotypes of the people: all files of the format, the build, and IDs that fit to the sample table
//
def validateGenotypes(genotypes, build, genotype_samples, covariates, positions, consequences, published, sample_rows) {
    if (!build) {
        error("--genotypes needs --genotype_build, GRCh37 or GRCh38. Variants and genes can only be compared in the same build.")
    }
    if (build == 'GRCh37' && !positions) {
        error("--genotype_build GRCh37 needs --gene_positions, a table with the columns uniprot, chromosome, start and end. The built-in positions belong to GRCh38.")
    }
    def files = genotypeFiles(file(genotypes, checkIfExists: true))
    def absent = (covariates ? covariates.tokenize(',') : []).findAll { column -> !(column in sample_rows[0].keySet()) }
    if (absent) {
        error("The sample table has no column ${shortList(absent)} (--genotype_covariates).")
    }
    def links = genotype_samples ? file(genotype_samples, checkIfExists: true) : null
    if (links) {
        def rows = links.splitCsv(header: true, sep: links.name.toLowerCase().endsWith('.tsv') ? '\t' : ',', strip: true)
        if (!rows || !rows[0].keySet().containsAll(['genotype_id', 'subject_id'])) {
            error("The table ${links.name} needs the columns genotype_id and subject_id.")
        }
        def repeated = ['genotype_id', 'subject_id'].collectMany { column -> rows.countBy { row -> row[column] }.findAll { _id, n -> n > 1 }.keySet() }
        if (repeated) {
            error("In ${links.name}, these IDs are listed more than once: ${shortList(repeated)}")
        }
    }
    return [
        files: files,
        samples: links ?: [],
        positions: positions ? file(positions, checkIfExists: true) : [],
        consequences: consequences ? file(consequences, checkIfExists: true) : [],
        published: published ? file(published, checkIfExists: true) : []
    ]
}

//
// Genetic studies: every protein study is combined with every outcome study of the same genome build and ancestry.
// The file 'own' stands for the results of the genotypes of this run, which do not exist yet, or for these genotypes as
// linkage reference. A linkage reference is used for all studies of its build and ancestry
//
def validateGenetics(genetic_studies, confirmed, model_list, own_build, own_files) {
    if (!confirmed) {
        error("""\
            --genetic_studies tests if a protein influences an outcome. The result is only valid if these points are true, and data alone cannot show them:
              - the variants change the protein in people like those of the outcome study
              - the variants are not linked to the outcome through ancestry, relatives or the choice of the people
              - the variants act on the outcome only through this protein
            Read 'Genetic support' in docs/usage.md. If the points are reasonable for your studies, add --confirm_genetic_assumptions.""".stripIndent())
    }
    if (!model_list) {
        error("--genetic_studies needs --models, because the genetic results are shown next to the results of your models")
    }
    def path = file(genetic_studies, checkIfExists: true)
    def rows = path.splitCsv(header: true, sep: path.name.toLowerCase().endsWith('.tsv') ? '\t' : ',', strip: true)
    def problems = []
    def resolved = { name -> name ==~ /^(\/|[A-Za-z][A-Za-z0-9+.-]*:\/\/).*/ ? file(name) : path.parent.resolve(name) }
    problems.addAll(missingFiles(rows.findAll { row -> row.file != 'own' }.collect { row -> resolved.call(row.file) }))
    def repeated = rows.countBy { row -> row.name }.findAll { _name, n -> n > 1 }.keySet()
    if (repeated) {
        problems << "these names are used more than once: ${shortList(repeated)}"
    }
    def panels = rows.findAll { row -> row.role == 'linkage' }
    def studies = rows - panels
    def genotyped = ~/.*\.(pgen|bed|bgen|vcf|vcf\.gz|bcf)$/
    def misplaced = rows.findAll { row -> row.file != 'own' && (row.role == 'linkage') != (row.file ==~ genotyped) }.collect { row -> row.name }
    if (misplaced) {
        problems << "a linkage reference needs genotypes (.pgen, .bed, .bgen, .vcf, .vcf.gz or .bcf), and the studies need summary statistics (.tsv, .csv or .txt, also .gz): ${shortList(misplaced)}"
    }
    def several = panels.countBy { row -> "${row.build} ${row.ancestry}".toString() }.findAll { _group, n -> n > 1 }.keySet()
    if (several) {
        problems << "only one linkage reference is possible for each build and ancestry: ${shortList(several)}"
    }
    def untyped = studies.findAll { row -> !row.type }.collect { row -> row.name }
    if (untyped) {
        problems << "these studies need 'type', binary or quantitative: ${shortList(untyped)}"
    }
    def uncounted = studies.findAll { row -> row.file != 'own' && !row.n }.collect { row -> row.name }
    if (uncounted) {
        problems << "these studies need 'n', the number of people: ${shortList(uncounted)}"
    }
    def own = rows.findAll { row -> row.file == 'own' }
    def own_studies = own - panels
    if (own_studies.size() > 1 || own_studies.any { row -> row.role != 'protein' }) {
        problems << "the file 'own' is only possible for one protein study: ${shortList(own_studies.collect { row -> row.name })}"
    }
    if (own && !own_build) {
        problems << "the file 'own' stands for the results of --genotypes, but no genotypes were given"
    }
    if (own_build && own.any { row -> row.build != own_build }) {
        problems << "the genotypes have the build ${own_build} (--genotype_build), but the row with the file 'own' has another one"
    }
    def unnamed = rows.findAll { row -> row.type == 'binary' && !row.case_fraction }.collect { row -> row.name }
    if (unnamed) {
        problems << "binary studies need 'case_fraction', the part of the people with the disease: ${shortList(unnamed)}"
    }
    def unknown = rows.collect { row -> row.model }.findAll { name -> name }.unique() - model_list.collect { model -> model.name }
    if (unknown) {
        problems << "these models are not in --models: ${shortList(unknown)}"
    }
    def proteins = rows.findAll { row -> row.role == 'protein' }
    def pairs = rows.findAll { row -> row.role == 'outcome' }.collectMany { outcome ->
        def partners = proteins.findAll { row -> row.build == outcome.build && row.ancestry == outcome.ancestry }
        if (!partners) {
            problems << "the outcome '${outcome.name}' has no protein study with the same build (${outcome.build}) and ancestry (${outcome.ancestry})"
        }
        def panel = panels.find { row -> row.build == outcome.build && row.ancestry == outcome.ancestry }
        def linkage = !panel ? [] : panel.file == 'own' ? own_files : genotypeFiles(resolved.call(panel.file))
        partners.collect { row ->
            [
                [
                    id: "${row.name}_${outcome.name}".toString(), proteins: row.name, protein_n: row.n, outcome: outcome.name, outcome_type: outcome.type, outcome_n: outcome.n,
                    case_fraction: outcome.case_fraction, people: outcome.people ?: 'unknown', model: outcome.model
                ] + (row.file == 'own' ? [own: true] : [:]) + (panel ? [linkage: panel.name] : [:]),
                row.file == 'own' ? [] : resolved.call(row.file),
                resolved.call(outcome.file),
                linkage ?: []
            ]
        }
    }
    def unused = panels.findAll { panel -> !studies.any { row -> row.build == panel.build && row.ancestry == panel.ancestry } }.collect { row -> row.name }
    if (unused) {
        problems << "no study has the same build and ancestry as the linkage reference: ${shortList(unused)}"
    }
    if (!problems && !pairs) {
        problems << "at least one row with the role 'protein' and one with the role 'outcome' are needed"
    }
    if (problems) {
        error("Genetic studies:\n  - ${problems.join('\n  - ')}")
    }
    log.info("Genetic studies: ${pairs.size()} pair(s) of a protein study and an outcome, ${pairs.count { pair -> pair[3] }} with a linkage reference")
    return pairs
}

//
// Published linear models: one row for each protein of a score. What describes the whole score is the same in all its rows
//
def validateScoreModels(score_models) {
    def path = file(score_models, checkIfExists: true)
    def rows = path.splitCsv(header: true, sep: path.name.toLowerCase().endsWith('.tsv') ? '\t' : ',', strip: true)
    def problems = []
    // A protein is given by its assay ID, its UniProt ID or its name. A score can have one set of numbers for each product
    def protein = { row -> row.feature_id ?: row.uniprot ?: row.assay }
    def nameless = rows.findAll { row -> !protein.call(row) }.collect { row -> row.score }.unique()
    if (nameless) {
        problems << "these scores have rows without a protein, which needs a value in 'uniprot', 'assay' or 'feature_id': ${shortList(nameless)}"
    }
    def repeated = rows.countBy { row -> [row.score, row.product, protein.call(row)] }.findAll { _key, n -> n > 1 }.keySet().collect { key -> "${key[2]} in ${key[0]}" }.unique()
    if (repeated) {
        problems << "these proteins have more than one row in the same score: ${shortList(repeated)}"
    }
    rows.groupBy { row -> row.score }.each { score, entries ->
        def products = entries.groupBy { row -> row.product }.values()
        if (products.collect { part -> part.collect { row -> protein.call(row) }.toSet() }.unique().size() > 1) {
            problems << "the score '${score}' has several values in 'product', but not the same proteins for each of them"
        }
        def changing = ['platform', 'source', 'licence', 'intercept', 'predicts'].findAll { column -> entries.collect { row -> row[column] }.unique().size() > 1 }
        if (changing) {
            problems << "the score '${score}' has different values in these columns, which must be the same in all its rows: ${changing.join(', ')}"
        }
    }
    if (problems) {
        error("Published scores:\n  - ${problems.join('\n  - ')}")
    }
    log.info("Published scores: ${rows.collect { row -> row.score }.unique().size()}")
}

//
// Published aging clocks: names and licences, before anything is downloaded
//
def validateClocks(aging_clocks, accept_noncommercial_clocks) {
    def sources = new org.yaml.snakeyaml.Yaml().load(file("${projectDir}/assets/aging_clocks.yml").text)
    def names = aging_clocks.tokenize(',').collect { name -> name.trim() }
    def unknown = names - sources.keySet()
    if (unknown) {
        error("--aging_clocks has unknown names: ${shortList(unknown)}. Possible: ${sources.keySet().join(', ')}.")
    }
    def restricted = names.findAll { name -> !sources[name].commercial }
    if (restricted && !accept_noncommercial_clocks) {
        error("The licence of these aging clocks forbids commercial use: ${restricted.join(', ')}. Read it (docs/usage.md, 'Aging clocks'). If it fits your work, add --accept_noncommercial_clocks.")
    }
}

//
// Generate methods description for MultiQC
//
def toolCitationText() {
    return [
        "Olink exports were read and checked with pandas (McKinney 2010), Apache Arrow and OlinkAnalyze.",
        "Results of the checks were summarised with MultiQC (Ewels et al. 2016)."
    ].join(' ')
}

def toolBibliographyText() {
    return [
        "<li>McKinney W. Data structures for statistical computing in Python. Proceedings of the 9th Python in Science Conference. 2010:56-61. doi: <a href='https://doi.org/10.25080/Majora-92bf1922-00a'>10.25080/Majora-92bf1922-00a</a></li>",
        "<li>Nevola K, Sun J, Guess M, et al. OlinkAnalyze: facilitate analysis of proteomic data from Olink. R package. <a href='https://cran.r-project.org/package=OlinkAnalyze'>cran.r-project.org/package=OlinkAnalyze</a></li>",
        "<li>Ewels P, Magnusson M, Lundin S, Käller M. MultiQC: summarize analysis results for multiple tools and samples in a single report. Bioinformatics. 2016;32(19):3047-3048. doi: <a href='https://doi.org/10.1093/bioinformatics/btw354'>10.1093/bioinformatics/btw354</a></li>"
    ].join(' ')
}

def methodsDescriptionText(mqc_methods_yaml) {
    // Convert  to a named map so can be used as with familiar NXF ${workflow} variable syntax in the MultiQC YML file
    def meta = [:]
    meta.workflow = workflow.toMap()
    meta["manifest_map"] = workflow.manifest.toMap()

    // Pipeline DOI
    if (meta.manifest_map.doi) {
        // Using a loop to handle multiple DOIs
        // Removing `https://doi.org/` to handle pipelines using DOIs vs DOI resolvers
        // Removing ` ` since the manifest.doi is a string and not a proper list
        def temp_doi_ref = ""
        def manifest_doi = meta.manifest_map.doi.tokenize(",")
        manifest_doi.each { doi_ref ->
            temp_doi_ref += "(doi: <a href=\'https://doi.org/${doi_ref.replace("https://doi.org/", "").replace(" ", "")}\'>${doi_ref.replace("https://doi.org/", "").replace(" ", "")}</a>), "
        }
        meta["doi_text"] = temp_doi_ref.substring(0, temp_doi_ref.length() - 2)
    } else meta["doi_text"] = ""
    meta["nodoi_text"] = meta.manifest_map.doi ? "" : "<li>If available, make sure to update the text to include the Zenodo DOI of version of the pipeline used. </li>"

    // Tool references
    meta["tool_citations"] = toolCitationText()
    meta["tool_bibliography"] = toolBibliographyText()


    def methods_text = mqc_methods_yaml.text

    def engine =  new groovy.text.SimpleTemplateEngine()
    def description_html = engine.createTemplate(methods_text).make(meta)

    return description_html.toString()
}
