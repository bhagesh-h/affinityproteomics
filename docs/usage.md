# bhagesh-h/affinityproteomics: Usage

> _Documentation of pipeline parameters is generated automatically from the pipeline schema and can no longer be found in markdown files._

## Introduction

The pipeline reads the NPX files of an Olink project, brings them into one format and checks them. Files of SomaScan and NULISA, and peptide tables of mass spectrometry also work, see [Other platforms](#other-platforms). It needs one table that lists the files (`--input`). A second table that describes the samples (`--samples`) is optional, but without it the pipeline cannot check your sample IDs.

**Run the checks first:** `--check_only` lists every finding and does not stop at errors. With `--models` it also shows if your samples can answer the questions, for example if all cases are on one plate.

## What runs, and what is optional

With `--input` alone the pipeline reads and checks the files, controls the quality, compares the plates and explores the values. This is the main analysis of Olink data. All other parts are optional. The numbers are those of the [map](../README.md#introduction).

| Section of the map               | Runs if you give                                                                 | Switch off with                                                                  |
| -------------------------------- | -------------------------------------------------------------------------------- | -------------------------------------------------------------------------------- |
| 1 Read and check                 | `--input`                                                                        | Always runs                                                                      |
| 2 Quality control                | `--input`                                                                        | Always runs. `--check_only` stops before it                                      |
| 3 Normalise and explore          | `--input`. Bridging also needs `--samples` and shared samples                    | `--skip_bridging`. `--qc_only` stops before this section                         |
| 4 Association                    | `--samples` and `--models`                                                       | `--skip_differential`, or no `--models`                                          |
| 5 Enrichment                     | `--models`                                                                       | `--skip_enrichment`                                                              |
| 6 Genetics                       | `--genotypes` or `--genetic_studies`, never by itself                            | Leave out these options                                                          |
| 7 Other omics data               | `--omics`, never by itself                                                       | Leave out this option. `--skip_activity` and `--skip_rna_models` for parts of it |
| 8 Networks: groups of proteins   | `--input`                                                                        | `--skip_modules`                                                                 |
| 8 Networks: facts about proteins | `--models`                                                                       | `--skip_context`                                                                 |
| 8 Scores                         | `--models` for the gene sets, `--score_sets`, `--score_models`, `--aging_clocks` | `--skip_enrichment`, and leave out the other options                             |
| 8 Prediction and mediation       | `prediction` or `mediation` in a model, never by itself                          | Leave them out of the model                                                      |
| 9 Report                         | Quality report: always. Study report: `--models`                                 | No `--models`, then there is no study report                                     |

The shortest analysis with models is therefore:

```bash
nextflow run bhagesh-h/affinityproteomics -profile docker --input samplesheet.csv --samples samples.csv --models models.yml \
   --skip_modules --skip_enrichment --skip_context --outdir results
```

It needs no download except the containers. If an optional part stops with an error, the other parts go on, see [Troubleshooting](troubleshooting.md#a-part-of-the-results-is-missing).

## Export the files

Ask the laboratory for an export with these properties:

- **Long format**, one row per sample and assay. The Parquet file of NPX Map or the CSV file of the older software are both fine.
- **NPX values.** Ct values cannot be used. For Target 48 and Flex, absolute concentrations are possible with `quant_type` set to `QUANT`.
- **With controls.** Negative controls, plate controls and sample controls are needed for the limit of detection and the precision of the assays.
- **With counts** (column `Count`), if the product is Explore HT, Reveal or Explore 3072. They are needed later to combine products.
- **Unchanged.** Do not open and save the file in a spreadsheet program. This removes leading zeros from sample IDs and can change decimal signs.

Wide exports (one column per assay) of Target 48, Target 96, Flex and Focus also work.

Supported files are `.csv`, `.txt`, `.tsv`, `.parquet`, `.xlsx` and `.adat`, also inside `.zip` or `.gz`. The separator and the decimal sign are recognised automatically.

## Samplesheet input

One row per NPX file:

```bash
--input '[path to samplesheet file]'
```

```csv title="samplesheet.csv"
dataset,npx_file,product,matrix
cohort_a,cohort_a_npx.parquet,explore_ht,plasma_edta
cohort_b,cohort_b_inflammation.csv,explore3072,serum
cohort_b,cohort_b_oncology.csv,explore3072,serum
```

| Column       | Required | Description                                                                                                                                                                                       |
| ------------ | -------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `dataset`    | yes      | Name of the project. Files with the same name are joined. Letters, digits and `_`                                                                                                                 |
| `npx_file`   | yes      | Path to the export, without spaces. A relative path starts at the folder of the samplesheet                                                                                                       |
| `product`    | yes      | `target48`, `target96`, `flex`, `focus`, `explore384`, `explore1536`, `explore3072`, `explore_ht` or `reveal`. Other platforms: `somascan5k`, `somascan7k`, `somascan11k`, `nulisa` or `massspec` |
| `matrix`     | yes      | Sample material: `plasma_edta`, `plasma_citrate`, `plasma_heparin`, `serum`, `csf` or `other`                                                                                                     |
| `quant_type` | no       | `NPX` (default) or `QUANT` for absolute concentrations                                                                                                                                            |
| `lod_file`   | no       | Fixed LOD file of the vendor for this dataset (`.csv`), see [Limit of detection](#limit-of-detection)                                                                                             |

All files of one dataset need the same product, material and kind of values. Serum and plasma values must not be mixed, so give them different dataset names.

An [example samplesheet](../assets/samplesheet.csv) has been provided with the pipeline.

### Other platforms

| Platform          | File                                                                                                                                                      | `product`                                   |
| ----------------- | --------------------------------------------------------------------------------------------------------------------------------------------------------- | ------------------------------------------- |
| SomaScan          | ADAT file (`.adat`)                                                                                                                                       | `somascan5k`, `somascan7k` or `somascan11k` |
| NULISA            | Long export with the column `NPQ` (`.csv`)                                                                                                                | `nulisa`                                    |
| Mass spectrometry | Main report of DIA-NN (`report.parquet` or `report.tsv`) or its matrix of the peptides (`report.pr_matrix.tsv`), or the MSstats table of quantms (`.csv`) | `massspec`                                  |

All steps work as for Olink data, with these differences:

- **SomaScan values are changed to the log2 scale** when they are read. The pipeline does not normalise them again. The steps that the vendor already did are in the column `normalization` of the values.
- **Scaling to a reference population.** If the vendor scaled every sample to an external reference (step `anmlSMP`), you get a warning. This step can remove real differences in the total amount of protein, for example in kidney disease. Ask for the file without this step as well, and compare the results of both.
- **Only reagents for human proteins are tested.** Reagents for proteins of other species and control reagents stay in the table of all values.
- **Limit of detection of SomaScan:** the median of the buffer wells plus 3.3 times their scaled median absolute deviation, as in the vendor package SomaDataIO. The vendor advises to use it with care for plasma and serum.
- **NULISA files have no UniProt IDs.** Give a table with the columns `AlamarTargetID` and `UniProt` with `--panel_annotation`. Without it, the names of the assays are used, and proteins cannot be matched by UniProt ID.
- **Mass spectrometry starts from peptides, not from proteins.** The search of the raw files is done before with [DIA-NN](https://github.com/vdemichev/DiaNN) or [quantms](https://quantms.org). The package [limpa](https://bioconductor.org/packages/limpa) makes one value for each protein from its peptides. The sample IDs are the names of the runs in that file, without folder and ending. At least 4 runs are needed. If you have the choice, use the main report, because the matrix has no q values.
- **Pooled samples** whose name ends with `QC` and a number, for example `plate1_QC3`, are used as controls for the precision of each protein.
- **Batches and run order** are not in these files. If you know them, add them as columns to the sample table, for example `batch` and `run_order`, and use them as covariates of your models.
- **Missing peptides are not random.** Low peptides are missing more often than high ones. limpa estimates from your data how the chance of detection depends on the intensity, and uses it for the protein values. A protein without any detected peptide in a sample counts as below the limit of detection.
- **Protein groups:** if peptides cannot tell several proteins apart, `feature_id` has the whole group, and the first protein gives the name and the UniProt ID.
- Steps that need the package OlinkAnalyze are left out: its checks, intensity normalisation and bridging. Datasets of different platforms are never merged. Use the same model in each dataset and compare the results. `strategy: meta` joins the results of different people only. If the same people were measured on both platforms, it would count them twice.

## Sample table

One row per sample of a dataset, as CSV or TSV:

```bash
--samples '[path to sample table]'
```

Without this option, the pipeline writes `checks/<dataset>_sample_table_template.csv` with the IDs of all samples. Run with `--check_only` first, fill in the empty columns, and use the file as `--samples`. If you open it in a spreadsheet program, import the column `sample_id` as text, so that leading zeros are kept.

```csv title="samples.csv"
dataset,sample_id,subject_id,timepoint,reported_sex,group,age
cohort_a,0012,P01,V1,female,case,45
cohort_a,0045,P01,V2,female,case,45
cohort_a,0078,P02,V1,male,control,64
```

| Column                      | Required | Description                                                                                     |
| --------------------------- | -------- | ----------------------------------------------------------------------------------------------- |
| `dataset`                   | yes      | As in the samplesheet                                                                           |
| `sample_id`                 | yes      | Written exactly as in the NPX file                                                              |
| `subject_id`                | yes      | The person. Several samples of one person share it. Without repeated samples, use the sample ID |
| `timepoint`                 | no       | Visit or time point                                                                             |
| `replicate_group`           | no       | The same value for repeated measurements of one sample                                          |
| `is_bridge`                 | no       | `true` for samples measured in several datasets to connect them                                 |
| `reported_sex`              | no       | `female` or `male`                                                                              |
| `collection_date`           | no       | Date of collection                                                                              |
| `tube_type`                 | no       | Collection tube                                                                                 |
| `time_to_centrifugation`    | no       | Hours                                                                                           |
| `time_to_freezer`           | no       | Hours                                                                                           |
| `storage_time`              | no       | Years                                                                                           |
| `freeze_thaw`               | no       | Number of freeze and thaw cycles                                                                |
| `exclude`, `exclude_reason` | no       | `true` leaves a sample out of the models. A reason is then required                             |
| any other column            | no       | Phenotypes and covariates                                                                       |

The columns from `tube_type` to `freeze_thaw` are compared between the groups of your models. If the samples of the patients were stored longer than those of the controls, the report shows a warning.

IDs are compared as text. If they agree only after leading zeros and spaces at the ends are removed, the run stops and shows the pairs. Correct the table, or accept the pairs with `--id_match relaxed`.

The log and the error messages never show phenotype values.

## Models

`--models` takes a YAML file with the questions you want to ask. Every model is checked first, so that mistakes are found before the calculation starts:

```yaml title="models.yml"
- name: case_control
  question: Do protein levels differ between cases and controls?
  trait: group
  trait_type: binary
  reference: control
  effect_label:
    up: higher in cases
    down: lower in cases
  covariates: [age, reported_sex]
  random: [subject_id]
```

The run stops when a model uses a column that does not exist, when a level is missing, when too few samples are left (`min_n`, 20 by default), or when several samples of one person would be treated as independent.

| Entry                        | What it does                                                                                     |
| ---------------------------- | ------------------------------------------------------------------------------------------------ |
| `trait_type`                 | `binary`, `categorical`, `ordinal`, `continuous` or `survival`                                   |
| `reference`                  | The group that the others are compared with                                                      |
| `contrasts`                  | For `categorical`: the comparisons, for example `[mild-healthy, severe-mild]`                    |
| `levels`                     | For `ordinal`: the levels from low to high                                                       |
| `time`, `event`              | For `survival`: columns with the time and with 1 (event) or 0. At least 10 events per parameter  |
| `unit_size`, `transform`     | For numbers: `10` gives the effect per 10 units. `log2` and others change the numbers first      |
| `nonlinear`                  | For numbers: test a curve instead of a straight line                                             |
| `covariates`                 | Columns to adjust for, or `@plate`, `@batch`, `@preanalytics` (red blood cell score), `@npx_pcs` |
| `random`                     | `[subject_id]` if people have several samples                                                    |
| `stratify_by`, `interaction` | Column with subgroups. Gives the effect in each subgroup and the difference between them         |
| `prediction`, `validate_on`  | See [prediction](#prediction)                                                                    |
| `mediation`                  | See [mediation](#mediation)                                                                      |
| `strategy`                   | `meta` fits every dataset alone and joins the results. For datasets without shared samples       |
| `min_effect`                 | Smallest difference in NPX that matters. The test then asks whether the difference is larger     |
| `subset`                     | Use only some samples, for example `{column: timepoint, equals: V1}`                             |

Decide on the covariates before you look at the results. Columns with numbers only are used as numbers, so write group names as words.

`--fdr` sets the limit for significant proteins (0.05). `--skip_robustness` leaves out the repeated tests, and `--skip_differential` checks the models without fitting them.

### Prediction

With `prediction: true`, a binary, continuous or survival model also answers another question: how well do the proteins predict the trait, and do they add something to the clinical variables?

```yaml title="models.yml"
- name: cases
  question: Can cases be told apart from controls?
  trait: group
  trait_type: binary
  reference: control
  effect_label: { up: higher in cases, down: lower in cases }
  covariates: [age, sex]
  prediction: true
  validate_on: [cohort_b]
```

- The covariates of the model are the clinical variables. Without them, nobody can say whether the proteins add something.
- Everybody is predicted by a model that was made without them. All choices are made again each time, for example which proteins are used.
- Each person counts once. With several visits, choose one with `subset`.
- At least 20 people in the smaller group (or with the event) are needed, and at least 10 for each clinical variable. Otherwise the reason is written instead of a result.
- A random forest with the same people and proteins shows if curves and combinations of proteins would predict better. The final model stays a simple sum that can be written in a table.
- The result also says how few proteins would be enough, for example to plan a smaller and cheaper test. The size of this panel is chosen with the same people, so confirm it in another study.
- `validate_on` keeps datasets back and tests the final model with them. They must be connected with the others by [bridge samples](#several-datasets). For a study that is not connected, give the table `_score_model.tsv` to `--score_models` of a run with that study.

The prediction is for research only and not for decisions about patients.

### Mediation

An exposure can change a protein, and the protein can change an outcome. `mediation` in a model asks how much of the effect could run through each protein. The trait of the model is the exposure.

```yaml title="models.yml"
- name: bmi_diabetes
  question: Which proteins could lie between body mass index and diabetes?
  trait: bmi
  trait_type: continuous
  effect_label: { up: rises with body mass index, down: falls with body mass index }
  covariates: [age, sex, smoking]
  mediation:
    outcome: diabetes
    outcome_type: binary
    order: in_time
```

- `outcome` is a column of the sample table, `outcome_type` is `binary` (0 or 1) or `continuous`.
- `order: in_time` confirms that the exposure came before the protein, and the protein before the outcome. If everything was measured on the same day, use `exploratory`. The data cannot show the order, and the result is marked.
- The covariates must contain every known common cause of the exposure, the protein and the outcome. They are used in both steps.
- `common_causes` (optional) lists columns that belong to one relation only, for example a drug that changes a protein and the outcome, but not the exposure. The lists are `exposure_protein`, `exposure_outcome` and `protein_outcome`:

  ```yaml title="models.yml"
  mediation:
    outcome: diabetes
    outcome_type: binary
    order: in_time
    common_causes:
      protein_outcome: [statins]
  ```

  Never list something that the exposure itself changes. Then the result is wrong, with or without it.

- The [groups of proteins](output.md#protein-groups) that rise and fall together are tested in the same way. This needs fewer tests than single proteins.
- Each person counts once, and at least 50 people are needed.

## Limit of detection

`--lod_method` sets where the limit of detection comes from. `auto` (default) takes the first possible source:

1. `negative_controls`: calculated by OlinkAnalyze, for Explore HT and Reveal. At least 10 negative controls must have passed quality control, and the export needs the columns `Count`, `ExtNPX` and `PCNormalizedNPX`, the plate controls and the internal control assays. Without these controls, assays with few counts get no limit.
2. `fixed`: a fixed LOD file of the vendor. Download the file for your reagent lot from the website of Olink and write its path in the column `lod_file`.
3. `imported`: the LOD column of the export (Target and Explore 384 to 3072).

If no source is possible, the report says so, and it stays unknown which proteins were detected. If you name one source and it cannot be used, the run stops with the reason. `none` skips the calculation.

## Quality control

Every assay gets its detectability, the warnings of the laboratory and its coefficient of variation (CV) from the sample controls. There is no common limit for the CV, because it depends on the product and on how small the effects are that you look for. Set your own limits in percent to get a list of assays above them.

Samples are compared by the spread, the median and the principal components of their values, and by the internal controls that the laboratory adds to every sample.

| Parameter                 | Description                                                                                                                              |
| ------------------------- | ---------------------------------------------------------------------------------------------------------------------------------------- |
| `--max_intra_cv`          | Flag assays with a larger CV within plates. No limit by default                                                                          |
| `--max_inter_cv`          | Flag assays with a larger CV over all plates. No limit by default                                                                        |
| `--outlier_sd`            | Flag samples that are further than this from the mean of all samples, in standard deviations. Default 3, which needs at least 11 samples |
| `--max_control_deviation` | Flag samples whose internal controls differ from the plate median by more than this. Default 0.3 NPX                                     |

### What to leave out

By default, the pipeline leaves out only what the laboratory rejected, what you exclude in the sample table, and repeated measurements of the same sample. Everything else is flagged, and you decide:

| Parameter               | Values                          | Description                                                                                                                                                           |
| ----------------------- | ------------------------------- | --------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `--sample_fail_action`  | `mask_block`, `exclude`, `flag` | A rejected block of a sample: leave out the block (default), leave out the whole sample, or keep it                                                                   |
| `--max_failed_fraction` | 0 to 1                          | With `mask_block`, leave out the whole sample if more than this share is rejected. Default 0.5                                                                        |
| `--outlier_action`      | `flag`, `exclude`               | Samples that are unusual in spread, median or principal components                                                                                                    |
| `--identity_action`     | `flag`, `exclude`               | Samples that do not fit the reported sex or their person                                                                                                              |
| `--replicate_handling`  | `best_qc`, `first`, `keep`      | Samples with the same `replicate_group`: use the one with the fewest findings, then the most values, then the most detected proteins (default), use the first, or all |
| `--assay_warn_action`   | `flag`, `mask`, `exclude`       | Assays with a warning of the laboratory: keep (default), leave out on the plates with the warning, or leave out on all plates                                         |
| `--lod_action`          | `report`, `exclude`             | Assays with too many samples below the limit of detection                                                                                                             |
| `--max_below_lod`       | 0 to 1                          | Largest accepted share of samples below the limit of detection. Default 0.25                                                                                          |
| `--lod_group`           | column of the sample table      | Count the share in each group, for example in patients and in healthy people                                                                                          |
| `--lod_group_rule`      | `all`, `any`                    | List an assay if the share is too large in all groups (default) or in any group                                                                                       |

Think twice before you use `--lod_action exclude`. In a public Explore HT dataset it leaves 1,544 of 5,416 assays, and a protein that appears only in patients is a good marker. With `--lod_group` and the rule `all`, such proteins stay.

The table `<dataset>_attrition.tsv` shows how many samples, assays and values each rule left out. See [What is used](output.md#what-is-used).

### Checks that need the sample table

The sample table makes two more checks possible. With `reported_sex` the pipeline looks for samples that do not fit the sex of the person (give `age` as well if your study has children), and with several samples per `subject_id` it looks for swapped samples. See [Identity of the samples](output.md#identity-of-the-samples).

## Differences between plates

The pipeline always compares the plates of a dataset. With `--models` it also tests whether the traits of your models are spread over the plates, see [Plates](output.md#plates).

| Parameter                        | Description                                                                                                              |
| -------------------------------- | ------------------------------------------------------------------------------------------------------------------------ |
| `--within_normalisation`         | `none` (default) keeps the normalisation of the laboratory. `intensity` gives every assay the same median on every plate |
| `--min_plate_samples`            | Smallest number of samples on a plate for `intensity`. Default 24                                                        |
| `--allow_unrandomised_intensity` | Use `intensity` although a trait differs between the plates, or could not be compared                                    |

**Keep the default unless you know that the samples were randomised over the plates.** Intensity normalisation assumes that every plate has similar people. If one plate has more patients, it removes a part of the difference that you are looking for. For this reason the run stops if a trait of your models differs between the plates, if the traits cannot be compared, or if a plate has too few samples. With 8 samples on a plate, chance alone moves the median by about 0.27 NPX, and with 24 by about 0.13 NPX (measured in public data).

It works within one dataset only. It does not make several datasets comparable, and it is not possible for concentrations (`QUANT`).

## Groups of proteins

Proteins that rise and fall together are found in every analysis with enough people. The models are then also fitted to the groups, see [the output documentation](output.md#protein-groups).

| Parameter              | What it does                                                                |
| ---------------------- | --------------------------------------------------------------------------- |
| `--skip_modules`       | No groups of proteins                                                       |
| `--module_min_samples` | Smallest number of people. With fewer, groups are mostly chance. Default 50 |

## Gene sets

If models are given, gene sets are tested with their results. By default Hallmark (MSigDB) and Reactome are downloaded in a fixed version. Without network access, use `--gene_sets` or `--skip_enrichment`.

| Parameter                       | What it does                                                                                                                                                                        |
| ------------------------------- | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `--gene_set_collections`        | Names from the table below, separated by commas. Default `hallmark,reactome,tissue,blood_cells`                                                                                     |
| `--gene_sets`                   | Your own GMT file with gene names or UniProt IDs, or a pattern in quotes for several files. No gene sets are downloaded then                                                        |
| `--enrichment_min_set`          | Smallest number of measured members. Default 5                                                                                                                                      |
| `--enrichment_max_set`          | Largest number of members. Default 500                                                                                                                                              |
| `--enrichment_min_coverage`     | Smallest share of measured members. Default 0.1                                                                                                                                     |
| `--enrichment_min_proteins`     | Smallest number of tested proteins. Default 200                                                                                                                                     |
| `--set_overlap`                 | Sets that share this part of their measured proteins are shown as one group. Default 0.5                                                                                            |
| `--score_sets`                  | GMT file with sets that you chose before you looked at the data, for example from a publication. Every sample gets a score for each set, and the scores are tested with your models |
| `--score_models`                | Table with [published scores](#published-scores) that are calculated for each sample                                                                                                |
| `--aging_clocks`                | [Published aging clocks](#aging-clocks), separated by commas                                                                                                                        |
| `--accept_noncommercial_clocks` | You have read the licence of the clocks that forbid commercial use                                                                                                                  |
| `--skip_enrichment`             | No gene sets                                                                                                                                                                        |

| Collection                                  | Question it answers                                                                                                 | Licence                                                 |
| ------------------------------------------- | ------------------------------------------------------------------------------------------------------------------- | ------------------------------------------------------- |
| `hallmark`                                  | Which broad processes change? 50 sets that overlap little                                                           | CC BY 4.0                                               |
| `reactome`                                  | Which detailed pathways change?                                                                                     | CC0                                                     |
| `tissue`                                    | Are the changed proteins mainly made in one tissue?                                                                 | CC BY-SA 4.0                                            |
| `blood_cells`                               | Are they mainly made in one kind of blood cell?                                                                     | CC BY-SA 4.0                                            |
| `wikipathways`                              | Pathways of diseases and drugs                                                                                      | CC0                                                     |
| `complexes`                                 | Do the parts of one protein complex change together? Has its own limits: 2 measured members and half of the complex | CC0                                                     |
| `kegg_medicus`                              | Pathways and disease networks of KEGG                                                                               | CC BY-SA 4.0: a changed copy must have the same licence |
| `go_process`, `go_function`, `go_component` | Gene Ontology: thousands of sets that overlap strongly. Use it for a detailed question                              | CC BY 4.0                                               |

### Published scores

`--score_models` applies linear models from publications, for example an age that is estimated from proteins. The table has one row for each score and protein:

```csv title="score_models.csv"
score,platform,product,uniprot,coefficient,mean,sd,intercept,predicts,source,licence
my_age,olink,explore3072,P01375,1.2,3.1,0.7,55,age,doi of the publication,CC BY 4.0
my_age,olink,explore3072,P05231,-0.4,2.0,0.9,55,age,doi of the publication,CC BY 4.0
```

- A score is only calculated if the platform (and the product, if given) fits, and if at least 90% of its proteins were measured. Otherwise the table says why not.
- With `mean` and `sd` of the publication, the scores can be compared with the publication, if the values are on the same scale. Without them, the values of this study are used, and the scores can only be compared within it.
- With `predicts` = `age` and a column `age` in the sample table, the age gap is calculated as well: what is left of the estimated age after a line through the real ages. The plain difference would depend on the age itself.
- The scores are tested with your models. Add `age` as a covariate for age scores.
- A protein can be given by `uniprot`, by its name in `assay`, or by its assay ID in `feature_id`. `@age` and `@female` in `uniprot` stand for the columns `age` and `reported_sex` of the sample table.
- If the numbers differ between products, give one set of rows for each product.
- Most scores were made with people of middle and older age, so check that your study is similar.

### Aging clocks

An aging clock estimates an age from proteins. `--aging_clocks` calculates published ones, for example `--aging_clocks pac`:

| Clock                                                                    | What it estimates                                                                                        | Values it needs         | Licence                              |
| ------------------------------------------------------------------------ | -------------------------------------------------------------------------------------------------------- | ----------------------- | ------------------------------------ |
| [`pac`](https://doi.org/10.1111/acel.14195)                              | The age at which an average person has the same risk of death within 10 years. Uses the real age as well | Olink Explore 3072      | CC BY 4.0 (article)                  |
| [`organage_olink`](https://doi.org/10.1016/j.cmet.2024.10.005)           | Age of 23 organs and groups of proteins                                                                  | Olink Explore 3072      | Only academic and non-commercial use |
| [`organage_olink_mortality`](https://doi.org/10.1016/j.cmet.2024.10.005) | Risk of death by organ, as the logarithm of the hazard. Not in years                                     | Olink Explore 3072      | Only academic and non-commercial use |
| [`organage_somascan`](https://doi.org/10.1038/s41586-023-06802-1)        | Age of 13 organs and groups of proteins                                                                  | SomaScan 5K, 7K and 11K | MIT                                  |

- The sample table needs `age`, and `reported_sex` (female or male) for `organage_somascan`.
- The weights are downloaded in a fixed version and checked. A container that has them needs no network. `aging_clocks_sources.tsv` says which way was used.
- The two clocks for non-commercial use need `--accept_noncommercial_clocks`. Read [their licence](https://github.com/ludgergoeminne/organAging/blob/5147b0301ec7f4abdb10ef650d04f47454ddc8fd/LICENSE) first. It also asks you to cite the publication.
- A clock is not used for another platform or product, because the values are on another scale. Targeted panels have too few of the proteins.
- Look at the age gap, not at the estimated age. NPX values are relative, so another study can lie some years higher or lower as a whole.
- A larger age gap goes with a higher risk of disease and death in large groups of people. It is no diagnosis for a single person.
- To run without network, give the file `aging_clocks.tsv` of another run with `--score_models`.

Choose the collections before you see the results. The correction for the number of tests is made within each collection, so every further collection adds more chance findings.

## Independent study

Do you have results of another study with the same question, for example from a publication? Give them with `--replication`. Proteins that are found again can reach the evidence grade A, see [the output documentation](output.md#interpretation-and-report).

```csv title="other_study.csv"
model,uniprot,effect,se
group,P05231,0.62,0.14
group,P02741,1.10,0.30
```

| Column     | Description                                                                                                                   |
| ---------- | ----------------------------------------------------------------------------------------------------------------------------- |
| `uniprot`  | UniProt ID                                                                                                                    |
| `effect`   | Difference in NPX, or the natural logarithm of the hazard ratio. The unit and the direction must be the same as in your model |
| `se`       | Standard error of the effect. From a 95% interval: (upper limit - lower limit) / 3.92                                         |
| `model`    | Name of the model in `--models`. Needed if there are several models                                                           |
| `contrast` | Name of the comparison, as in the result table, for example `case-control`. Needed if the model has several comparisons       |

The people of the other study must not be part of your study.

## Published diseases

Many proteins change in almost every disease. Two options compare your results with published effects, to see if they are specific for your question. You can use both together.

`--disease_atlas` downloads the results of the [Human Disease Blood Atlas](https://doi.org/10.1126/science.adx2678) in a fixed version. It compares 49 diseases of adults with healthy people, measured with Olink Explore 1536 and corrected for age and sex. Its 10 diseases of children are left out, because the healthy people were adults, so the disease cannot be told apart from the age. The atlas fits best to studies with a product of Olink.

`--disease_profiles` takes a table of your own, for example from the supplement of a publication. The file `interpretation/disease_atlas.tsv` of an earlier run also works, if there is no network access.

```csv title="disease_profiles.csv"
profile,uniprot,effect,fdr
rheumatoid arthritis,P05231,0.80,0.0001
rheumatoid arthritis,P02741,1.30,0.00001
type 2 diabetes,P05231,0.35,0.01
```

| Column    | Description                                                             |
| --------- | ----------------------------------------------------------------------- |
| `profile` | Name of the disease                                                     |
| `uniprot` | UniProt ID                                                              |
| `effect`  | Above 0 if the protein is higher in the disease, below 0 if it is lower |
| `fdr`     | P value after correction for the number of tests                        |

- Give all measured proteins of a disease, not only the significant ones. Otherwise the pipeline cannot tell "not changed" from "not measured".
- Use studies with the same product. Values of different products can disagree.

## Genotypes

Did you also genotype the people of your study? `--genotypes` finds the variants that raise or lower a protein. Such variants are called protein quantitative trait loci (pQTL).

```bash
--genotypes genotypes.vcf.gz --genotype_build GRCh38 --genotype_samples links.csv
```

| Parameter                | What it is                                                                                                                                                                                                                                                                                                           |
| ------------------------ | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `--genotypes`            | One file with all chromosomes: `.pgen` or `.bed` of PLINK with its two other files next to it, `.bgen` with its `.sample` file next to it, or `.vcf`, `.vcf.gz` or `.bcf`. Imputed dosages of a BGEN file, and `DS` of a VCF file, are used. In a BGEN file the first allele must be the reference, as in UK Biobank |
| `--genotype_build`       | `GRCh37` or `GRCh38`. Ask who made the file. A wrong build puts the variants in the wrong place                                                                                                                                                                                                                      |
| `--genotype_samples`     | Table with the columns `genotype_id` and `subject_id`. Only needed if the IDs in the file are not the `subject_id` of your sample table                                                                                                                                                                              |
| `--genotype_covariates`  | Columns of the sample table whose effects are removed first, for example `age,reported_sex,bmi`. Without it, `age` and `reported_sex` are used if the table has them. Dataset, plate and ancestry are always included                                                                                                |
| `--gene_positions`       | Table with the columns `uniprot`, `chromosome`, `start` and `end`. Needed for GRCh37, or without a network (then use `pqtl/gene_positions.tsv` of an earlier run). Otherwise the positions come from the Human Protein Atlas                                                                                         |
| `--variant_consequences` | Table with the columns `chromosome`, `position`, `ref`, `alt`, `gene` and `consequence`, for example made from the output of [Ensembl VEP](https://doi.org/10.1186/s13059-016-0974-4). It shows where a variant changes the protein and not its level                                                                |
| `--published_pqtl`       | Variants of a published protein study, to see which are found again and which of your regions are new, see below                                                                                                                                                                                                     |

- **How many people?** At least 50. With fewer than 500, only strong variants near the gene can be found.
- **Impute before.** The pipeline does not impute. Remove badly imputed variants yourself (often those with an R² below 0.3 to 0.8), because the pipeline does not read the quality of the imputation.
- **Only autosomes and variants with two alleles** are tested. Split the other variants before, for example with `bcftools norm -m -any`.
- **One sample for each person.** With several visits, the visit with the most people is used.
- **Relatives can stay.** regenie accounts for them.

**Comparison with a published study.** `--published_pqtl` takes a table (`.csv`, `.tsv` or `.txt`, also `.gz`) with the columns `uniprot`, `chromosome`, `base_pair_location`, `effect_allele`, `other_allele`, `beta` and `p_value`. These are the names of the [GWAS-SSF standard](https://www.ebi.ac.uk/gwas/docs/summary-statistics-format). `effect_allele_frequency` is optional and helps with A/T and C/G variants.

- The build must be the same as `--genotype_build`.
- The significant variants (P below 5e-8) are enough, so the table of a supplement works. Add all studied proteins if you can, also with weak variants. Otherwise a protein without a significant variant counts as not studied.
- Effects for one standard deviation of the protein are best. The number of variants that should be found again is calculated from them.

**Data protection.** Genotypes identify a person, also without a name. The pipeline sends them nowhere, and it writes no genotype of a single person to the results folder. But copies are in the work folder. Run it only where these data may be stored, and delete the work folder afterwards (`nextflow clean -f`). Look at the consent and the rules of your study before you share the summary statistics.

## Genetic support

Does a protein cause the outcome, or does it only change along with it? Variants that people inherit can help to answer this. `--genetic_studies` compares a genetic study of proteins with a genetic study of an outcome. Only summary statistics are needed. Genotypes of similar people are optional, see the linkage reference below.

```csv title="genetic_studies.csv"
role,name,file,type,n,case_fraction,build,ancestry,people,model,source
protein,plasma,pqtl.tsv.gz,quantitative,34000,,GRCh38,EUR,,,doi of the publication
outcome,heart_failure,gwas.tsv.gz,binary,420000,0.08,GRCh38,EUR,separate,cases,doi of the publication
```

| Column          | What it means                                                                                                                                                                                                                |
| --------------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `role`          | `protein`, `outcome` or `linkage` (see below). Every protein study is compared with every outcome of the same build and ancestry                                                                                             |
| `file`          | Summary statistics with the column names of the [GWAS-SSF standard](https://www.ebi.ac.uk/gwas/docs/summary-statistics-format). A relative path starts at the folder of the table. For a protein study also `own`, see below |
| `type`, `n`     | `binary` or `quantitative`, and the number of people. `n` stays empty with `own`                                                                                                                                             |
| `case_fraction` | Part of the people with the disease, only for binary outcomes                                                                                                                                                                |
| `people`        | Are the people of the outcome study also in the protein study? `separate`, `shared` or `unknown`                                                                                                                             |
| `model`         | Name of one of your models with the same outcome. Its results are then shown next to the genetic ones                                                                                                                        |

A protein study needs a column `uniprot`, and can have `protein`, `rsid`, `cis` (`yes` if the variant is near the gene of the protein) and `epitope` (`yes` if the variant changes the binding of the antibody or aptamer). Give all variants of a region and not only the significant ones, because the comparison of the regions needs them. The effects should be for one standard deviation of the protein.

**Your own genotypes as protein study.** With `--genotypes`, write `own` in the column `file` of one protein study. The pipeline then uses the variants that it finds in this run:

```csv
protein,my_study,own,quantitative,,,GRCh38,EUR,,,this study
```

- `build` must be the same as `--genotype_build`. Choose the `ancestry` that most of your people have.
- The pipeline counts the people itself. If the datasets are analysed separately, each one becomes a protein study.
- Few proteins have a strong enough variant (P below 5e-8) if your study has only some hundred people. The others are `not tested`.
- In a small study, the variants that are found look stronger than they are. The effect of the protein on the outcome then looks too small. Each supported result says so. A published study with many people is the better choice if it measured the same proteins.

**Linkage reference.** Neighbouring variants are inherited together. This is called linkage, and summary statistics do not show it. Without it, the pipeline can only use the best variant of each region. Genotypes of similar people show the linkage. Add them as a row with the role `linkage`:

```csv
linkage,1000_genomes_eur,1000_genomes_eur.pgen,,,,GRCh38,EUR,,,doi of the publication
```

- A region can then have several independent variants, and a shared variant is also found if the outcome has a second one nearby. In [our test](validation.md#other-checks) with such regions, 26 of 28 shared variants were found, and 2 of 28 without a reference.
- The file is `.pgen` or `.bed` of PLINK with its two other files next to it, or `.vcf`, `.vcf.gz` or `.bcf`, with all chromosomes in one file. `type`, `n` and `case_fraction` stay empty.
- It is used for all studies with the same `build` and `ancestry`. One reference for each of these groups is possible.
- At least 100 people are needed, and 500 or more are better. Relatives should be removed before. The [1000 Genomes Project](https://www.internationalgenome.org/) has open data with 350 to 660 people for each large region of the world.
- With `own` in the column `file`, the genotypes of `--genotypes` are the reference. This is a good choice if you have many people of the same ancestry as the studies.
- The pipeline compares the allele frequencies of the reference and of the protein study. If the people have another ancestry, the reference is not used, because it would invent variants. The report and the column `linkage` say so.

**These points must be true, and data alone cannot show them.** Confirm with `--confirm_genetic_assumptions` that they are reasonable for your studies:

1. The variants change the protein in people like those of the outcome study.
2. The variants are not linked to the outcome through ancestry, relatives or the choice of the people.
3. The variants act on the outcome only through this protein.

## Other data of the same people

Did you also measure RNA, methylation or metabolites in the same people? `--omics` connects them with the proteins. The input are finished matrices of other pipelines, for example nf-core/rnaseq.

```csv title="omics.csv"
name,type,matrix,is_log_scale,sample_column
blood_rna,rna,rna_counts_normalised.tsv.gz,false,rna_id
metabolites,metabolite,metabolites.tsv,true,sample_id
```

- `type` is `rna`, `methylation`, `metabolite`, `lipid`, `protein_ms`, `microbiome` or `other`.
- The matrix has one row for each feature and one column for each sample. The first column is the name of the feature. A column `gene` links other names to genes, for example of methylation sites. Without it, the first column is used.
- `sample_column` is the column of your sample table with the names that the matrix uses (`subject_id` by default). Each name must belong to one sample. With several visits, use a column with one value for each sample.
- Normalise the data before. Counts of RNA must at least be corrected for the number of reads.
- Add the shares of the blood cells to the sample table as columns `cell_...`, for example `cell_neutrophils`. RNA and methylation in blood depend strongly on them.
- At least 15 samples must have all kinds of data.
- A binary model with `prediction: true` also asks if all data together separate the groups better than the best single one.
- RNA is also tested with your models and the gene sets, and compared with the proteins, see [the output documentation](output.md#proteins-and-rna-side-by-side).
- From RNA, the activity of cytokines, pathways and transcription factors is estimated, see [the output documentation](output.md#activity-from-rna). The genes must have symbols such as `IL6`. CytoSig, PROGENy and CollecTRI, which this needs, are in the container. With Conda, CytoSig and CollecTRI are downloaded in a fixed version, about 9 MB. No information about your data is sent.

| Parameter               | What it does                                                                                          |
| ----------------------- | ----------------------------------------------------------------------------------------------------- |
| `--activity_signatures` | Uses the file `activity_signatures.tsv.gz` of an earlier run, or your own. Nothing is downloaded then |
| `--skip_activity`       | No activity from RNA                                                                                  |
| `--skip_rna_models`     | Does not test the RNA with your models                                                                |

## Information about the proteins

If models are given, the report also says what the most significant proteins do. For this the Human Protein Atlas, STRING and CellPhoneDB are downloaded in a fixed version, about 18 MB. No information about your data is sent.

| Parameter              | What it does                                                                                                         |
| ---------------------- | -------------------------------------------------------------------------------------------------------------------- |
| `--context_annotation` | Uses the file `interpretation/protein_context.tsv` of an earlier run with the same panel. Nothing is downloaded then |
| `--skip_context`       | No information about the proteins                                                                                    |
| `--drug_information`   | Adds the drugs that act on each protein, from Open Targets, about 16 MB more                                         |
| `--disease_atlas`      | Compares your results with 49 diseases, about 2 MB more, see [published diseases](#published-diseases)               |

## Several datasets

Datasets are only merged if some samples were measured in both, see [the output documentation](output.md#bridging). Give these samples the same `subject_id` and `timepoint` in the sample table. If a person has several samples and only some of them are the same material, mark the right ones with `is_bridge`.

| Parameter            | What it does                                                                                      |
| -------------------- | ------------------------------------------------------------------------------------------------- |
| `--skip_bridging`    | Analyse every dataset on its own                                                                  |
| `--bridge_reference` | Dataset that stays unchanged. Default: the newest product, then the dataset with the most samples |
| `--min_bridges`      | Smallest number of shared samples. With fewer the run stops. Default 8                            |
| `--bridge_method`    | `median` (default) or `bamboo`, only for datasets of one product                                  |
| `--id_map`           | Table with more shared samples                                                                    |

Olink recommends these numbers of bridge samples. With fewer, the result has a note:

| Datasets                           | Bridge samples |
| ---------------------------------- | -------------- |
| Target 96, Explore 384             | 8 to 16        |
| Explore 1536, Explore 3072, Reveal | 16 to 24       |
| Explore HT                         | 16 to 32       |
| Explore 3072 and Explore HT        | 40 to 64       |
| Explore 3072 and Reveal            | 32 to 48       |
| Explore HT and Reveal              | 24 to 40       |

Concentrations, different sample materials and products without a method in OlinkAnalyze are not bridged.

**Which method?** `median` is the method of Olink: each protein moves by the median difference of its shared samples. `bamboo` ([Smits 2025](https://doi.org/10.1038/s41598-024-84320-4)) also corrects an error that all proteins of a dataset have in common, for example if all high values are too high. It leaves out shared samples that differ from the others. It needs at least 10 shared samples and works best with large panels. With fewer than about 100 proteins the common error cannot be measured well. The table `bridged_bridge_summary.tsv` compares both methods with samples that were not used for the calculation. Keep `median` if the difference is not clearly smaller with `bamboo`.

**If `subject_id` and `timepoint` cannot show which samples are the same**, for example a pool that was measured in both projects, give a table with `--id_map`:

```csv title="id_map.csv"
dataset_1,sample_id_1,dataset_2,sample_id_2
cohort_a,POOL_1,cohort_b,REF_07
cohort_a,POOL_2,cohort_b,REF_08
```

These pairs are used in addition to the others. A sample in this table is not paired by its person any more. All samples must be in the sample table. The samples of one row must be the same tube or the same pool, and not only the same person.

## Other options

| Parameter            | Description                                                                                                                       |
| -------------------- | --------------------------------------------------------------------------------------------------------------------------------- |
| `--panel_annotation` | Table with the column `OlinkID` and `UniProt`, `Assay` or both. It replaces the names in the export                               |
| `--id_match`         | `exact` (default) or `relaxed`, see [Sample table](#sample-table)                                                                 |
| `--check_only`       | Lists all findings, also about the design of the models, and does not stop at errors                                              |
| `--sdrf`             | Writes a draft of the sample table that PRIDE asks for, see [the output documentation](output.md#draft-for-a-submission-to-pride) |
| `--qc_only`          | Stops after the quality control, so that you can decide what to exclude. Go on with `-resume`                                     |
| `--stop_on_error`    | Stops the run if an optional analysis fails, see [Troubleshooting](troubleshooting.md#a-part-of-the-results-is-missing)           |

All parameters are listed with `nextflow run bhagesh-h/affinityproteomics --help`.

## Running the pipeline

The typical command for running the pipeline is as follows:

```bash
nextflow run bhagesh-h/affinityproteomics --input ./samplesheet.csv --outdir ./results  -profile docker
```

This will launch the pipeline with the `docker` configuration profile. See below for more information about profiles.

Note that the pipeline will create the following files in your working directory:

```bash
work                # Directory containing the nextflow working files
<OUTDIR>            # Finished results in specified location (defined with --outdir)
.nextflow_log       # Log file from Nextflow
# Other nextflow hidden files, eg. history of pipeline runs and old logs.
```

If you wish to repeatedly use the same parameters for multiple runs, rather than specifying each flag in the command, you can specify these in a params file.

Pipeline settings can be provided in a `yaml` or `json` file via `-params-file <file>`.

> [!WARNING]
> Do not use `-c <file>` to specify parameters as this will result in errors. Custom config files specified with `-c` must only be used for [tuning process resource specifications](https://nf-co.re/docs/running/run-pipelines#configuring-pipelines), other infrastructural tweaks (such as output directories), or module arguments (args).

The above pipeline run specified with a params file in yaml format:

```bash
nextflow run bhagesh-h/affinityproteomics -profile docker -params-file params.yaml
```

with:

```yaml title="params.yaml"
input: './samplesheet.csv'
outdir: './results/'
<...>
```

You can also generate such `YAML`/`JSON` files via [nf-core/launch](https://nf-co.re/launch).

### Updating the pipeline

When you run the above command, Nextflow automatically pulls the pipeline code from GitHub and stores it as a cached version. When running the pipeline after this, it will always use the cached version if available - even if the pipeline has been updated since. To make sure that you're running the latest version of the pipeline, make sure that you regularly update the cached version of the pipeline:

```bash
nextflow pull bhagesh-h/affinityproteomics
```

### Reproducibility

It is a good idea to specify the pipeline version when running the pipeline on your data. This ensures that a specific version of the pipeline code and software are used when you run your pipeline. If you keep using the same tag, you'll be running the same version of the pipeline, even if there have been changes to the code since.

First, go to the [bhagesh-h/affinityproteomics releases page](https://github.com/bhagesh-h/affinityproteomics/releases) and find the latest pipeline version (eg. `v0.1.4`). Then specify this when running the pipeline with `-r` (one hyphen) - eg. `-r v0.1.4`. Of course, you can switch to another version by changing the number after the `-r` flag.

This version number will be logged in reports when you run the pipeline, so that you'll know what you used when you look back in the future. For example, at the bottom of the MultiQC reports.

To further assist in reproducibility, you can use share and reuse [parameter files](#running-the-pipeline) to repeat pipeline runs with the same settings without having to write out a command with every single parameter.

> [!TIP]
> If you wish to share such profile (such as upload as supplementary material for academic publications), make sure to NOT include cluster specific paths to files, nor institutional specific profiles.

## Core Nextflow arguments

> [!NOTE]
> These options are part of Nextflow and use a _single_ hyphen (pipeline parameters use a double-hyphen)

### `-profile`

Use this parameter to choose a configuration profile. Profiles can give configuration presets for different compute environments.

Several generic profiles are bundled with the pipeline which instruct the pipeline to use software packaged using different methods (Docker, Singularity, Podman, Shifter, Charliecloud, Apptainer) - see below.

> [!IMPORTANT]
> The pipeline is tested with Docker. It cannot run with Conda, because conda-forge has no OlinkAnalyze 5.0.0 or later.

The pipeline also dynamically loads configurations from [https://github.com/nf-core/configs](https://github.com/nf-core/configs) when it runs, making multiple config profiles for various institutional clusters available at run time. For more information and to check if your system is supported, please see the [nf-core/configs documentation](https://github.com/nf-core/configs#documentation).

Note that multiple profiles can be loaded, for example: `-profile test,docker` - the order of arguments is important!
They are loaded in sequence, so later profiles can overwrite earlier profiles.

The profile `cohort25` sets stricter filters, as used in published cohort studies: proteins with more than 25% of the values below the limit of detection and unusual samples are left out. It is meant to compare the results with those of the default, which only marks them.

If `-profile` is not specified, the pipeline will run locally and expect all software to be installed and available on the `PATH`. This is _not_ recommended, since it can lead to different results on different machines dependent on the computer environment.

- `test`
  - A complete study that uses all steps for Olink data, with seven models, RNA, genotypes and genetic studies
  - Its files are downloaded automatically (3.5 MB), so it needs no other parameters. They are [described here](https://github.com/bhagesh-h/affinityproteomics/blob/main/tests/data/study/README.md)
  - Without network access, copy the folder `tests/data/` and give it with `--pipelines_testdata_base_path '<folder>/'`
- `test_small`
  - A small file of reference plasma (Olink Reveal) for a short test of the first steps, without models
- `test_full`
  - The complete file of this reference plasma, downloaded from PRIDE
- `test_bridge`
  - Plasma of the same people, measured with Olink Explore HT and Explore 3072, to see how two products are combined
  - Both files are downloaded from PRIDE (50 MB). PRIDE sometimes refuses a connection. If this happens, start the same command again with `-resume`
- `docker`
  - A generic configuration profile to be used with [Docker](https://docker.com/)
- `singularity`
  - A generic configuration profile to be used with [Singularity](https://sylabs.io/docs/)
- `podman`
  - A generic configuration profile to be used with [Podman](https://podman.io/)
- `shifter`
  - A generic configuration profile to be used with [Shifter](https://nersc.gitlab.io/development/shifter/how-to-use/)
- `charliecloud`
  - A generic configuration profile to be used with [Charliecloud](https://charliecloud.io/)
- `apptainer`
  - A generic configuration profile to be used with [Apptainer](https://apptainer.org/)
- `wave`
  - A generic configuration profile to enable [Wave](https://seqera.io/wave/) containers. Use together with one of the above (requires Nextflow `24.03.0-edge` or later).

### `-resume`

Specify this when restarting a pipeline. Nextflow will use cached results from any pipeline steps where the inputs are the same, continuing from where it got to previously. For input to be considered the same, not only the names must be identical but the files' contents as well. For more info about this parameter, see [this blog post](https://www.nextflow.io/blog/2019/demystifying-nextflow-resume.html).

You can also supply a run name to resume a specific run: `-resume [run-name]`. Use the `nextflow log` command to show previous run names.

### Without a network

Some steps download published tables, such as gene sets. If your computers have no network, run the pipeline once where there is one, and give its files to the other runs:

```bash
nextflow run bhagesh-h/affinityproteomics ... \
    --gene_sets 'first/enrichment/collections/*.gmt' \
    --context_annotation first/interpretation/protein_context.tsv
```

Two more files are only needed if you use these parts: `--gene_positions first/pqtl/gene_positions.tsv` for genotypes, and `--disease_profiles first/interpretation/disease_atlas.tsv` instead of `--disease_atlas`.

### `-c`

Specify the path to a specific config file (this is a core Nextflow command). See the [nf-core website documentation](https://nf-co.re/usage/configuration) for more information.

## Custom configuration

### Resource requests

Whilst the default requirements set within the pipeline will hopefully work for most people and with most input data, you may find that you want to customise the compute resources that the pipeline requests. Each step in the pipeline has a default set of requirements for number of CPUs, memory and time. For most of the pipeline steps, if the job exits with any of the error codes specified [here](https://github.com/nf-core/rnaseq/blob/4c27ef5610c87db00c3c5a3eed10b1d161abf575/conf/base.config#L18) it will automatically be resubmitted with higher resources request (2 x original, then 3 x original). If it still fails after the third attempt then the pipeline execution is stopped.

To change the resource requests, please see the [max resources](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#set-max-resources) and [customise process resources](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#customize-process-resources) section of the nf-core website.

### Custom Containers

In some cases, you may wish to change the container or conda environment used by a pipeline steps for a particular tool. By default, nf-core pipelines use containers and software from the [biocontainers](https://biocontainers.pro/) or [bioconda](https://bioconda.github.io/) projects. However, in some cases the pipeline specified version maybe out of date.

To use a different container from the default container or conda environment specified in a pipeline, please see the [updating tool versions](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#update-tool-versions) section of the nf-core website.

### Custom Tool Arguments

A pipeline might not always support every possible argument or option of a particular tool used in pipeline. Fortunately, nf-core pipelines provide some freedom to users to insert additional parameters that the pipeline does not include by default.

To learn how to provide additional arguments to a particular tool of the pipeline, please see the [customising tool arguments](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#modifying-tool-arguments) section of the nf-core website.

### nf-core/configs

In most cases, you will only need to create a custom config as a one-off but if you and others within your organisation are likely to be running nf-core pipelines regularly and need to use the same settings regularly it may be a good idea to request that your custom config file is uploaded to the `nf-core/configs` git repository. Before you do this please can you test that the config file works with your pipeline of choice using the `-c` parameter. You can then create a pull request to the `nf-core/configs` repository with the addition of your config file, associated documentation file (see examples in [`nf-core/configs/docs`](https://github.com/nf-core/configs/tree/master/docs)), and amending [`nfcore_custom.config`](https://github.com/nf-core/configs/blob/master/nfcore_custom.config) to include your custom profile.

See the main [Nextflow documentation](https://www.nextflow.io/docs/latest/config.html) for more information about creating your own configuration files.

If you have any questions or issues please send us a message on [Slack](https://nf-co.re/join/slack) on the [`#configs` channel](https://nfcore.slack.com/channels/configs).

## Running in the background

Nextflow handles job submissions and supervises the running jobs. The Nextflow process must run until the pipeline is finished.

The Nextflow `-bg` flag launches Nextflow in the background, detached from your terminal so that the workflow does not stop if you log out of your session. The logs are saved to a file.

Alternatively, you can use `screen` / `tmux` or similar tool to create a detached session which you can log back into at a later time.
Some HPC setups also allow you to run nextflow within a cluster job submitted your job scheduler (from where it submits more jobs).

## Nextflow memory requirements

In some cases, the Nextflow Java virtual machines can start to request a large amount of memory.
We recommend adding the following line to your environment to limit this (typically in `~/.bashrc` or `~./bash_profile`):

```bash
NXF_OPTS='-Xms1g -Xmx4g'
```
