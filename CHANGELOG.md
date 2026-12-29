# bhagesh-h/affinityproteomics: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## v0.1.6dev

### `Changed`

- Shorter README with a summary of the steps in the order of the map. The documentation describes the current version only, changes between versions are in this file

### `Fixed`

- Documentation: `-resume` compares the path, the size and the time of a file and not its content, a step that needs more memory is repeated once and not twice, and advice for Conda is removed, because the pipeline cannot run with it

## v0.1.5 - 2026-12-29

### `Added`

- Checks with made-up studies whose answer is known for the protein groups, the shared patterns and the separation of the groups in several kinds of data, and the prediction (`dev/validation/run.sh`)
- A note for a prediction with fewer than 200 people, because its uncertainty is often larger than the intervals say

### `Changed`

- Shared patterns that explain less than 2% of the differences in every kind of data are left out. In studies with a known answer, these were patterns that do not exist
- **Evidence grades:** one failed check now gives the grade D instead of C, unless the protein was found again in an independent study. Many values below the detection limit alone give a C instead of a D. In studies with a known answer, 13 to 22% of the results with grade D are right, before it was 91 to 94%

### `Fixed`

- **The 95% intervals of the predictions were too narrow in all versions up to v0.1.4**, for the prediction from proteins and for the separation of the groups with several kinds of data. They did not contain the uncertainty of the training. The results themselves (AUC, R2 and C-index) are the same, but three statements depend on the intervals and can change: that the proteins add something to the clinical variables, that the combination of several kinds of data is better, and whether a small panel is reported. The list of proteins of the final model can change slightly, because other random numbers are used
- The number of CPUs changed the results of the prediction slightly (in one study the AUC was 0.652 to 0.665), and the intervals of the mediation. Now every number of CPUs gives the same results
- Samples without the name of a person counted as one person together, in the number of people of the association and in the share of each trait. The P values are not affected

## v0.1.4 - 2026-12-28

### `Added`

- The study report names samples that were probably swapped, and samples that do not fit the reported sex, before the first result
- Another method of bridging for datasets of one product, BAMBOO (`--bridge_method bamboo`). The median stays the default. Both are compared with samples that were not used for the calculation
- Table with samples of two datasets that are the same material, if the person and the time point cannot show it (`--id_map`)
- Exact list of all packages in every image (`containers/locks/`), and a monthly test that the images can still be made and start without root and without a network
- Table of all parts that are optional, with the options that start or stop them, and a test for it
- Test profile that combines two products, with public plasma data of Explore HT and Explore 3072 (`-profile test_bridge`)
- Several files with gene sets, given as a pattern in quotes. Each file is a collection of its own (`--gene_sets 'folder/*.gmt'`)
- Explanation how to run without a network. The positions of the genes are kept in the results for this (`pqtl/gene_positions.tsv`)

### `Changed`

- The larger steps ask for 4 CPUs and 16 GB instead of 6 CPUs and 36 GB, so the pipeline runs on a normal computer. In public studies no step needed more than 7.1 GB
- The test profiles need at most 8 GB of memory instead of 12 GB

### `Fixed`

- The images for the aging clocks and for the activity of cytokines, pathways and transcription factors can be used with Apptainer. Versions 0.1.0 and 0.1.1 stop with `blob is not correct mediatype`. The contents of the images are the same
- Clear messages for damaged exports: numbers changed by a spreadsheet program, single values without their decimal sign, a wide export without its first lines, and an Excel file with several tables, of which only the first was read
- The check of the reported sex leaves out people below 14 years. Boys before puberty have as little of the proteins as girls, and most of them were flagged
- A file on a server that refuses a connection for a moment is asked for again. Before, the message said that the file does not exist
- The protein complexes can be chosen as gene sets. The name was in the documentation, but the check of the options refused it (`--gene_set_collections complexes`)
- Licence table: eleven packages were missing, and the licences of limpa and variancePartition were wrong. A test keeps it complete

## v0.1.1 - 2026-12-28

### `Fixed`

- **Files of the user could be overwritten.** If a file had the name of an output, the step wrote into the original: a sample table `<dataset>_samples.tsv`, the `protein_context.tsv` of another run given with `--context_annotation`, and a few more. Every file of the user now has its own folder in the step, and a test checks it for all steps. Version 0.1.0 has this fault
- The check of a release on GitHub accepts a tag with a "v" in front of the version

## v0.1.0 - 2026-12-27

Initial release of bhagesh-h/affinityproteomics, created with the [nf-core](https://nf-co.re/) template.

### `Added`

- Reading of Olink exports: CSV, TXT, Parquet and Excel, also in zip and gz files, long and wide layouts
- Reading of mass spectrometry results from DIA-NN and quantms, with protein values from limpa that take missing peptides into account (`product` = `massspec`). The matrix of the peptides of DIA-NN works as well, and pooled samples named `QC` are used as controls
- Reading of SomaScan ADAT files and NULISA exports, with the same checks, quality control and models (`product` in the samplesheet)
- Other data of the same people such as RNA, methylation or metabolites (`--omics`): agreement of the same gene, swapped samples, shared patterns (MOFA2), and groups that all data separate together (DIABLO)
- The same models and gene sets for the RNA, and a joint test of each gene set over proteins and RNA that respects the background of both
- Activity of cytokines, pathways and transcription factors from the RNA of the same people, with your models, and a comparison of the cytokines in plasma with the response of the cells (decoupleR, CytoSig, PROGENy, CollecTRI). The container has the published responses, so this step needs no network
- Documentation website, made from the files of the repository
- Test profile with a complete study that is downloaded automatically: real data of COVID-19 patients, and made-up genotypes (`-profile test`). The former test is `-profile test_small`
- Control wells of a plate that share one ID are told apart by the column `Index`, if the export has no wells
- Mediation with groups of proteins, and with common causes of single relations (`common_causes`). A mediation without covariates no longer stops with an error
- Genotypes can be a BGEN file
- Groups of proteins that rise and fall together are described by known gene sets, and compared with the score for broken red blood cells
- The models check if the groups differ in tube type, processing times, storage time or freeze and thaw cycles
- The R object and the table of the assays have the result of the quality control, and the report says if the poorly detected assays would change the main directions
- Draft of the sample table (SDRF) that PRIDE asks for when the data are submitted (`--sdrf`)
- `--check_only` also checks if the samples can answer the questions of the models, before anything is calculated
- The report shows single values of the clearest proteins, all samples before and after the bridging, and the spread of the values over their level
- The share of the traits in the differences of each protein is calculated next to the other steps, which had to wait for it before
- An optional analysis that fails no longer stops the run. The reports say what is missing. `--stop_on_error` turns this off
- A model with subgroups is left out, with the reason, if the data have only one of the groups, for example RNA of a single visit
- Validation with studies whose answer is known (`dev/validation/run.sh`, `docs/validation.md`), and a warning if the groups are not spread evenly over the plates and the model has no covariate for them
- Proteins that could lie between an exposure and an outcome (`mediation` in a model), with intervals and a check against unknown common causes
- Genetic variants that change the level of a protein (`--genotypes`), with PLINK 2, regenie and susieR: near the gene and far away, the variants that could be the reason, variants that change the protein itself, and swapped samples
- Comparison with a published protein study (`--published_pqtl`): which variants are found again, how many can be expected, and which regions are new
- Genetic support: effect of a protein on an outcome from the summary statistics of two genetic studies, with the direction and with colocalisation (`--genetic_studies`). The protein study can be a published one or your own genotypes
- Linkage reference for the genetic support (role `linkage` in `--genetic_studies`): several independent variants for each region, and shared variants next to others with susieR and coloc. A reference of another ancestry is found by its allele frequencies and not used
- All evidence for a cause side by side: your model, genetics, mediation and own genotypes, with the assumptions that passed, failed or cannot be tested, and a draft for the STROBE-MR checklist
- Prediction of a trait from proteins (`prediction: true` in a model), always compared with the clinical variables alone, with a random forest as a comparison, calibration, net benefit, datasets that are kept back, the smallest panel of proteins that is good enough, and a draft for the TRIPOD+AI checklist
- Published linear scores such as an age estimated from proteins, only if the platform fits and nearly all proteins were measured (`--score_models`)
- Published aging clocks for Olink Explore 3072 and SomaScan, for the whole body and for single organs (`--aging_clocks`)
- Comparison of different products, or of two versions of SomaScan, that measured the same people, protein by protein
- One common format for all exports, saved as Parquet, with a log of every change
- Checks of the values, the sample IDs and the sample table, with severity, meaning and advice for each finding
- `check_npx()` of OlinkAnalyze as a second opinion
- Checks of the samplesheet, the sample table and the models before the first task
- Template of the sample table with the IDs filled in, if `--samples` is not given
- Profile `cohort25` with the stricter filters of published cohort studies
- `--check_only` to list all findings without stopping
- MultiQC tables of the datasets, the findings and the samples, the status of each block, and a picture of the plates
- Limit of detection from negative controls, a fixed LOD file or the export (`--lod_method`), with the share of samples below it for each assay
- Precision, vendor warnings and agreement between assays of the same protein for each assay (`--max_intra_cv`, `--max_inter_cv`)
- Unusual samples by spread, median, principal components and internal controls, with the vendor status of each block (`--outlier_sd`, `--max_control_deviation`)
- Identity of the samples: reported sex, swapped samples of repeated measurements, and proteins of broken red blood cells
- Summary of the quality control: one result for each sample and assay, values marked as used or not used with the reason, and what is left after each rule, next to the default of `clean_npx()`
- Actions for rejected blocks, unusual samples, doubtful identity, repeated measurements, assay warnings and assays below the limit of detection (`--sample_fail_action`, `--max_failed_fraction`, `--outlier_action`, `--identity_action`, `--replicate_handling`, `--assay_warn_action`, `--lod_action`, `--max_below_lod`, `--lod_group`, `--lod_group_rule`)
- Comparison of the plates: differences of samples and controls for each assay, and a test whether the traits of the models are spread over the plates
- Intensity normalisation with OlinkAnalyze, which stops if the samples were not randomised or a plate is too small (`--within_normalisation`, `--min_plate_samples`, `--allow_unrandomised_intensity`)
- Bridging of datasets that share samples, with OlinkAnalyze within a product and median centring between products, tested with samples that were not used for the calculation (`--min_bridges`, `--bridge_reference`, `--skip_bridging`)
- Models for groups, numbers, ordered levels, repeated measurements, subgroups and survival, with limma, variancePartition and survival, and meta-analysis with metafor (`--fdr`, `--skip_differential`)
- Checks of the study design, of values below the limit of detection, and of the robustness of significant proteins (`--skip_robustness`)
- Gene sets with cameraPR and the measured proteins as background, from Hallmark, Reactome, WikiPathways, KEGG MEDICUS, Gene Ontology, the complexes of Complex Portal, the tissues and blood cells of the Human Protein Atlas, or your own file (`--gene_sets`, `--gene_set_collections`, `--enrichment_min_set`, `--enrichment_max_set`, `--enrichment_min_coverage`, `--enrichment_min_proteins`, `--set_overlap`, `--skip_enrichment`)
- One R object (SummarizedExperiment) and plain tables with all values, samples and proteins
- Principal components, the traits that they follow, and the share of the differences that each trait explains
- Groups of proteins that rise and fall together with WGCNA, checked in random halves of the samples and tested with your models (`--skip_modules`, `--module_min_samples`)
- Comparison with an independent study, for proteins that are found again (`--replication`)
- Comparison of the models with each other and of their traits, to see which results are the same finding
- Comparison with published diseases, to see if a protein is specific or a general sign of illness: 49 diseases of the Human Disease Blood Atlas (`--disease_atlas`) or a table of your own (`--disease_profiles`), and proteins that bind each other side by side
- Function, usual place, tissues, blood cells, drug targets and binding partners of the significant proteins, from the Human Protein Atlas and STRING (`--skip_context`, `--context_annotation`)
- Which protein of a binding pair is the signal and which one the receptor (CellPhoneDB), and on request the drugs that act on each protein (Open Targets, `--drug_information`)
- One score per sample for each gene set, tested with the models if you chose the sets before (`--score_sets`)
- Evidence grades with reasons, results as sentences, and a study report in one HTML file
- `--qc_only` to stop after the quality control
- Developer toolbox that runs all tools in Docker (`dev/nfdev`)
- Documentation of the inputs, the outputs and every check

### `Fixed`

- The genetic support had no address of its Singularity image, so it only worked with Docker and Conda
- Files without plate names stopped the exploration and the models with an error
- Gene sets were called significant too often, because the proteins of a set go together in blood more than the default of cameraPR expects. The pipeline now uses values that were tested with public Olink data
- Concentrations (`quant_type` set to `QUANT`) were put on the log2 scale twice: once when they were read, and again in the quality control, the normalisation and the models. NPX values were not affected

### `Dependencies`

| Tool         | Version |
| ------------ | ------- |
| OlinkAnalyze | 5.1.0   |
| pandas       | 3.0.3   |
| pyarrow      | 23.0.1  |
