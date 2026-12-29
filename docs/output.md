# bhagesh-h/affinityproteomics: Output

## Introduction

This page describes every file the pipeline writes. All paths are relative to the folder given with `--outdir`. `<dataset>` is the name in the samplesheet, and `<n>` is the number of the file within its dataset.

Start with `multiqc/multiqc_report.html`. It shows the size of each dataset and all findings of the checks.

- [Checks](#checks): what was found in the files, with advice
- [Harmonised values](#harmonised-values): all values of a dataset in one format
- [Limit of detection](#limit-of-detection): which values are below the limit of detection
- [MultiQC](#multiqc): the report
- [Pipeline information](#pipeline-information): versions, parameters and run times

## Checks

<details markdown="1">
<summary>Output files</summary>

- `checks/`
  - `<dataset>_check.tsv`: one row per finding
  - `<dataset>_completeness.tsv`: measured assays per sample and panel
  - `<dataset>_samples.tsv`: samples of the files next to the sample table
  - `<dataset>_sample_table_template.csv`: start of a sample table with the IDs filled in, only without `--samples`
- `checks/files/`
  - `<dataset>_<n>_inspect.json`: how the file is built
  - `<dataset>_<n>_npx_harmonise_log.tsv`: every change made while reading
  - `<dataset>_<n>_olinkanalyze.tsv`: result of `check_npx()` from OlinkAnalyze
- `checks/models/`, only with `--check_only` and `--models`
  - `all_<model>_design.tsv`: checks of the design of a model with your samples

</details>

These files are written even when the run stops because of an error. The pipeline removes and corrects nothing.

With `--check_only` and `--models`, the pipeline builds every model with your samples without calculating results. The last row of each table in `checks/models/` says if the model can be fitted. `serious` means that the samples cannot answer the question, for example because all cases are on one plate. All datasets are checked together, as if samples measured in both connected them.

### `<dataset>_check.tsv`

| Column       | Description                                     |
| ------------ | ----------------------------------------------- |
| `dataset`    | Name of the dataset                             |
| `rule`       | Name of the rule, see the table below           |
| `severity`   | `error`, `warning` or `note`                    |
| `count`      | How many were found                             |
| `unit`       | What was counted, for example samples or assays |
| `examples`   | The first cases                                 |
| `meaning`    | What the finding means                          |
| `what_to_do` | Advice                                          |

- **error:** the analysis stops, after all datasets are checked. With `--check_only` it does not stop.
- **warning:** the analysis goes on, but you should look at it.
- **note:** information that explains later results.

| Rule                            | Severity | Meaning                                                                                                                                                                            | What to do                                                                                                               |
| ------------------------------- | -------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | ------------------------------------------------------------------------------------------------------------------------ |
| `no_shared_samples`             | error    | No sample of the NPX file is in the sample table.                                                                                                                                  | Check that the column 'dataset' matches the samplesheet and that 'sample_id' is written as in the NPX file.              |
| `ids_match_only_after_trimming` | error    | These samples match the sample table only after leading zeros and surrounding spaces are removed. Spreadsheet programs remove leading zeros from IDs.                              | Correct the IDs in the sample table, or continue with --id_match relaxed if every listed pair is the same sample.        |
| `duplicate_measurement`         | error    | The same assay appears more than once for the same sample on the same plate.                                                                                                       | Check whether an export was listed twice in the samplesheet, or whether two samples share one ID.                        |
| `invalid_feature_id`            | error    | The assay ID does not have the form expected for this platform.                                                                                                                    | Export the file again from the vendor software. Do not rename or shorten the column with the assay IDs.                  |
| `product_differs`               | error    | The panels in the file do not belong to the product given in the samplesheet.                                                                                                      | Correct the column 'product' in the samplesheet.                                                                         |
| `product_not_recognised`        | warning  | The product could not be recognised from the panel names, so the samplesheet is used as given.                                                                                     | Check that the column 'product' in the samplesheet is correct.                                                           |
| `matrix_differs`                | warning  | The sample material written in the file differs from the samplesheet.                                                                                                              | Find out which one is right. Serum and plasma values must not be mixed.                                                  |
| `dataset_not_in_table`          | warning  | The sample table has no rows for this dataset. Its samples stay in quality control and cannot be used in models.                                                                   | Add the samples, or check that the column 'dataset' is written as in the samplesheet.                                    |
| `samples_not_in_table`          | warning  | These samples are in the NPX file but not in the sample table. They stay in quality control and cannot be used in models.                                                          | Add them to the sample table, or accept that they have no phenotype.                                                     |
| `table_rows_without_data`       | warning  | These rows of the sample table have no NPX values.                                                                                                                                 | Check the IDs, and ask the laboratory whether the samples were measured.                                                 |
| `ids_matched_after_trimming`    | warning  | These samples were matched after leading zeros and surrounding spaces were removed (--id_match relaxed).                                                                           | Look at the pairs in the table of matched samples.                                                                       |
| `incomplete_panels`             | warning  | These samples were not measured on every panel or lack values for some assays.                                                                                                     | See the completeness table. Models use the samples that have a value, so the number of samples differs between proteins. |
| `assays_without_values`         | warning  | These assays have no value in any sample.                                                                                                                                          | Nothing if they are few. They cannot be tested.                                                                          |
| `qc_columns_disagree`           | warning  | The file has two columns with the same QC information and they differ. The newer column is used.                                                                                   | Ask the laboratory which status is final.                                                                                |
| `mixed_normalisation`           | warning  | The file mixes values with different normalisation. They are not on the same scale.                                                                                                | Ask for one export with a single normalisation, preferably plate control.                                                |
| `scaled_to_reference`           | warning  | The vendor scaled every sample to an external reference population (step anmlSMP). This can remove real differences in the total amount of protein, for example in kidney disease. | Ask for the file without this step as well, run the main model on both, and compare the results.                         |
| `no_protein_ids`                | warning  | The file has no UniProt IDs. The names of the assays are used in their place, so these proteins cannot be matched with other platforms or databases by UniProt ID.                 | Give a table with the assay IDs and a column UniProt with --panel_annotation.                                            |
| `several_panel_versions`        | warning  | One panel was measured with several versions or reagent lots.                                                                                                                      | Treat the lots as batches and check for a shift between them.                                                            |
| `vendor_check_failed`           | warning  | The check of the vendor package OlinkAnalyze reported a problem or stopped.                                                                                                        | Read the message in the OlinkAnalyze table. Steps that use this package may need a corrected export.                     |
| `qc_not_available`              | note     | The file has no QC status. It is reported as NOT_AVAILABLE, not as passed.                                                                                                         | Ask for an export with QC columns if the laboratory still has the project.                                               |
| `panel_version_not_available`   | note     | The file does not name the version or reagent lot of the panels.                                                                                                                   | A fixed LOD file cannot be matched without it. Ask the laboratory for the lot numbers.                                   |
| `sample_type_from_name`         | note     | The file does not say which samples are controls. Controls were recognised by their names.                                                                                         | Check that the listed controls are right and that no control is missing.                                                 |
| `sample_type_unknown`           | warning  | The file does not say which samples are controls and no name looks like a control. All are treated as samples.                                                                     | Check that the file has no controls, or rename them. Unrecognised controls would be analysed as people.                  |
| `several_proteins_per_assay`    | note     | These assays measure a complex or several proteins with one value.                                                                                                                 | Do not attribute the result to one of the proteins alone.                                                                |
| `proteins_with_several_assays`  | note     | These proteins are measured by more than one assay.                                                                                                                                | Compare the assays. Agreement between them supports a result.                                                            |
| `few_negative_controls`         | note     | Fewer negative controls than needed to calculate the limit of detection from this file.                                                                                            | Ask the vendor for the fixed LOD file that belongs to the reagent lot.                                                   |
| `vendor_qc_warnings`            | note     | The vendor software marked these values with a QC warning or failure. Nothing is removed at this step.                                                                             | See the quality control results.                                                                                         |
| `missing_values`                | note     | These rows have no value.                                                                                                                                                          | Nothing if they are few. See the completeness table.                                                                     |

### `<dataset>_completeness.tsv`

| Column            | Description                         |
| ----------------- | ----------------------------------- |
| `sample_id`       | Sample                              |
| `panel`           | Panel                               |
| `assays_measured` | Assays with a value for this sample |
| `assays_expected` | Assays of the panel in this dataset |
| `status`          | `complete`, `partial` or `missing`  |

### `<dataset>_samples.tsv`

Only with `--samples`. One row per sample of the NPX files. Rows of the sample table without values are listed in the check table.

| Column            | Description                                                                  |
| ----------------- | ---------------------------------------------------------------------------- |
| `dataset`         | Name of the dataset                                                          |
| `sample_id`       | ID in the NPX file                                                           |
| `sample_id_table` | ID in the sample table                                                       |
| `match`           | `exact`, `after trimming` (only with `--id_match relaxed`) or `not in table` |
| all other columns | Copied from the sample table                                                 |

### `<dataset>_<n>_npx_harmonise_log.tsv`

| Column    | Description                                                       |
| --------- | ----------------------------------------------------------------- |
| `dataset` | Name of the dataset                                               |
| `file`    | Name of the export                                                |
| `step`    | Part of the reading, for example columns or protein IDs           |
| `item`    | Column or value that was changed                                  |
| `count`   | How many were changed                                             |
| `detail`  | What was changed                                                  |
| `rule`    | Rule of the check table that reports this change, if there is one |

## Harmonised values

<details markdown="1">
<summary>Output files</summary>

- `harmonised/`
  - `<dataset>.parquet`: all files of the dataset, one row per sample and assay, controls included

</details>

Read it with `pandas.read_parquet()` in Python or `arrow::read_parquet()` in R. An empty cell means that the export does not contain the information.

| Column                       | Description                                                                                                                                                                                                                                                                                                                  |
| ---------------------------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `dataset`                    | Name of the dataset                                                                                                                                                                                                                                                                                                          |
| `sample_id`                  | ID in the export, as text                                                                                                                                                                                                                                                                                                    |
| `sample_uid`                 | Unique name of the measured sample: dataset, ID and plate, for some controls also the well                                                                                                                                                                                                                                   |
| `sample_type`                | `SAMPLE`, `NEGATIVE_CONTROL`, `PLATE_CONTROL` or `SAMPLE_CONTROL`                                                                                                                                                                                                                                                            |
| `plate_id`, `well_id`        | Position in the laboratory                                                                                                                                                                                                                                                                                                   |
| `platform`                   | `olink`, `somascan`, `nulisa` or `massspec`                                                                                                                                                                                                                                                                                  |
| `feature_id`                 | Assay (`OlinkID`, `SeqId` or `AlamarTargetID`). Use this column to tell assays apart, because some proteins have several assays                                                                                                                                                                                              |
| `uniprot`                    | Protein. Several IDs separated by `;` mean one value for several proteins                                                                                                                                                                                                                                                    |
| `assay`                      | Name of the assay                                                                                                                                                                                                                                                                                                            |
| `assay_type`                 | `assay`, or the kind of internal control                                                                                                                                                                                                                                                                                     |
| `panel`, `block`             | Panel and dilution block                                                                                                                                                                                                                                                                                                     |
| `panel_version`              | Version or lot of the panel                                                                                                                                                                                                                                                                                                  |
| `data_analysis_ref_id`       | Reference of the vendor for the data analysis                                                                                                                                                                                                                                                                                |
| `value`                      | The measured value                                                                                                                                                                                                                                                                                                           |
| `unit`                       | Unit of `value`. `NPX` is relative and on a log2 scale: one unit more is about twice the amount. Do not compare NPX between different proteins. Concentrations are changed to the same scale, for example `log2 pg/mL`. SomaScan values have the unit `log2 RFU`, NULISA values `NPQ` and mass spectrometry `log2 intensity` |
| `pc_npx`, `ext_npx`, `count` | NPX normalised with the plate controls, NPX before plate normalisation, and the sequencing count                                                                                                                                                                                                                             |
| `lod_imported`               | Limit of detection written in the export                                                                                                                                                                                                                                                                                     |
| `sample_qc`, `assay_qc`      | Quality status of the vendor. `NOT_AVAILABLE` means that the export has no status, not that it passed                                                                                                                                                                                                                        |
| `normalization`              | How the vendor normalised the values                                                                                                                                                                                                                                                                                         |
| `software_version`           | Version of the vendor software                                                                                                                                                                                                                                                                                               |
| `source_file`, `source_row`  | Where the value comes from                                                                                                                                                                                                                                                                                                   |

## Draft for a submission to PRIDE

<details markdown="1">
<summary>Output files</summary>

- `sdrf/`, only with `--sdrf`
  - `<dataset>.sdrf.tsv`: one row for each measured sample and file, control wells included

</details>

The public archive [PRIDE](https://www.ebi.ac.uk/pride/) asks for a table that describes each sample, in the format [SDRF-Proteomics](https://github.com/bigbio/proteomics-sample-metadata). The draft follows version 2.0.0 with the templates `affinity-proteomics` and `human`. There is no draft for mass spectrometry, which has other rules.

What the pipeline does not know is written as `not available`. Before you submit the table:

- Fill in the disease with a name from an ontology such as MONDO, or give a column `disease` in the sample table. Healthy people are `normal`.
- Check the organism. The draft assumes people.
- Check the column `comment[data file]`. It must name the files that you upload.
- Decide which information about the people you may publish. An exact age together with other information can identify a person.
- Test the table with `parse_sdrf validate-sdrf` of [sdrf-pipelines](https://github.com/bigbio/sdrf-pipelines).

| Column in the draft                                                                                       | Where it comes from                                                            |
| --------------------------------------------------------------------------------------------------------- | ------------------------------------------------------------------------------ |
| `characteristics[age]`, `characteristics[sex]`, `characteristics[individual]`, `characteristics[disease]` | `age` in years, `reported_sex`, `subject_id` and `disease` of the sample table |
| Other `characteristics`, `factor value`                                                                   | Traits of your models                                                          |
| `comment[platform]`, `characteristics[sample matrix]`                                                     | `product` and `matrix` of the samplesheet                                      |
| `comment[panel name]`, `comment[plate]`, `comment[normalization method]`, `comment[quantification unit]`  | The export                                                                     |

## Limit of detection

<details markdown="1">
<summary>Output files</summary>

- `lod/`
  - `<dataset>.parquet`: the harmonised values with three more columns
  - `<dataset>_detectability.tsv`: share of samples below the limit for each assay
  - `<dataset>_lod_sources.tsv`: which source was used, and why the others were not

</details>

The limit of detection (LOD) is the value above which a signal can be told apart from an empty sample. Results for assays that are mostly below it are uncertain. No value is changed or removed here. With `--check_only` this step does not run.

New columns in `<dataset>.parquet`:

| Column       | Description                                                                                                                           |
| ------------ | ------------------------------------------------------------------------------------------------------------------------------------- |
| `lod`        | Limit of detection for this value, in the unit of `value`. For assays with few counts it differs between samples                      |
| `lod_source` | `negative_controls`, `fixed` or `imported`. Empty without an LOD                                                                      |
| `below_lod`  | `true` if the value is below the limit. Empty if the value or the limit is missing, which does not mean that the protein was detected |

`<dataset>_detectability.tsv`, one row per assay. Controls are not counted:

| Column                                             | Description                                                                    |
| -------------------------------------------------- | ------------------------------------------------------------------------------ |
| `dataset`                                          | Name of the dataset                                                            |
| `feature_id`, `uniprot`, `assay`, `panel`, `block` | The assay                                                                      |
| `samples_measured`                                 | Samples with a value                                                           |
| `samples_with_lod`                                 | Samples with a value and a limit                                               |
| `samples_below_lod`                                | Samples below the limit                                                        |
| `percent_below_lod`                                | Percent of the samples with a limit                                            |
| `detectability`                                    | `up to 25%`, `25 to 50%` or `over 50%` of samples below the limit, or `no LOD` |
| `lod_source`                                       | Source used for the dataset                                                    |

`<dataset>_lod_sources.tsv`:

| Column             | Description                                                  |
| ------------------ | ------------------------------------------------------------ |
| `source`           | Source, in the order in which `--lod_method auto` tries them |
| `possible`, `used` | `yes` or `no`                                                |
| `detail`           | Reason                                                       |

## Quality control

<details markdown="1">
<summary>Output files</summary>

- `quality_control/`
  - `<dataset>_assay_metrics.tsv`: detectability, precision and vendor warnings of each assay
  - `<dataset>_sample_metrics.tsv`: vendor status, detected assays and position among the other samples, for each sample and panel
  - `<dataset>_identity.tsv`: fit with the reported sex and with the other samples of the person, and red cell proteins
  - `<dataset>_identity_checks.tsv`: which identity checks were possible, and why the others were not
  - `<dataset>.parquet`: all values, with the columns `use` and `excluded_by`
  - `<dataset>_sample_qc.tsv` and `<dataset>_assay_qc.tsv`: the result for each sample and each assay. **Start here**
  - `<dataset>_findings.tsv`: every finding, with its meaning and what to do
  - `<dataset>_exclusions.tsv`: what is left out, with the rule and the number of values
  - `<dataset>_attrition.tsv`: samples, assays and values that are left after each rule
  - `<dataset>_vendor_default.tsv`: how many would be left with the default settings of `clean_npx()` of OlinkAnalyze

</details>

With `--check_only` this step does not run.

### What is used

No row is deleted and no value is changed. `<dataset>.parquet` has the [columns of the harmonised values](#harmonised-values) and of the limit of detection, and two more:

| Column        | Description                                                                   |
| ------------- | ----------------------------------------------------------------------------- |
| `use`         | `true` if the value goes into the analysis                                    |
| `excluded_by` | The first rule that took the value out, see [Findings](#findings). Else empty |

The rules are applied in this order. A value that is already out keeps its first rule, so the numbers in the table `<dataset>_attrition.tsv` add up:

1. Control samples and internal controls (`control`)
2. Samples with `exclude` in the sample table (`excluded_by_user`)
3. Blocks that the laboratory rejected (`sample_vendor_fail`), then samples with too many of them (`too_many_failed`)
4. Rows without a value (`not_measured`)
5. Unusual samples and samples with a doubtful identity, only if you ask for it
6. Repeated measurements of the same sample (`replicate_not_used`)
7. Assays with a warning of the laboratory (`assay_vendor_warning`), only if you ask for it
8. Assays that are often below the limit of detection (`low_detectability`), only if you ask for it. The share is counted in the samples that are left

The parameters are in [Quality control](usage.md#quality-control) of the usage page. `<dataset>_attrition.tsv` has these columns:

| Column                        | Description                                                |
| ----------------------------- | ---------------------------------------------------------- |
| `step`                        | The rule                                                   |
| `values_removed`              | Values that this rule took out                             |
| `samples`, `assays`, `values` | What is left after the rule                                |
| `without_value`               | Rows among those that are left, but have no measured value |

### Result for each sample and assay

Important columns of `<dataset>_sample_qc.tsv` and `<dataset>_assay_qc.tsv`:

| Column                           | Description                                                                                                                                             |
| -------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `status`                         | `PASS`, `FLAG` (there is a finding, or a part is left out), `FAIL` (nothing is used), or `NOT_AVAILABLE` (no check could judge it, which is not a pass) |
| `used`                           | `yes`, `partly` or `no`. For an assay `partly` means that it is left out on some plates                                                                 |
| `findings`                       | Names of the rules, see [Findings](#findings)                                                                                                           |
| `values_measured`, `values_used` | Number of values in the export, and of those that are used                                                                                              |
| `vendor_status`                  | Worst status that the laboratory software gave                                                                                                          |
| `percent_failed`                 | Percent of the values of a sample that are in rejected blocks                                                                                           |
| `percent_detected`               | Percent of the assays above the limit of detection in a sample                                                                                          |
| `percent_below_lod`              | Percent of the samples below the limit of detection for an assay, before any sample is left out                                                         |

The other columns are explained below.

The comparison in `<dataset>_vendor_default.tsv` shows what the vendor's own function would keep. With these settings it leaves out rejected blocks and assays on plates with a warning, and it counts samples without any value. If the two numbers differ, look at the exclusions and the assay warnings first.

### Quality of the assays and samples

`<dataset>_assay_metrics.tsv` has the columns of the [detectability table](#limit-of-detection) and these:

| Column                    | Description                                                                                                                                                                               |
| ------------------------- | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `vendor_status`           | Worst status that the laboratory software gave the assay on any plate                                                                                                                     |
| `plates`                  | Plates with this assay                                                                                                                                                                    |
| `plates_with_warning`     | Plates on which the assay has the status `WARN` or `FAIL`                                                                                                                                 |
| `control_measurements`    | Values of the sample controls, which are the same material measured several times                                                                                                         |
| `intra_cv`                | Coefficient of variation (CV) of the sample controls within a plate in percent, mean over the plates. Needs two controls on a plate. Without plate names, all controls count as one plate |
| `inter_cv`                | CV of the sample controls over all plates in percent. Needs controls on two plates                                                                                                        |
| `other_assays_of_protein` | Number of other assays for the same protein                                                                                                                                               |
| `correlation_with_them`   | Median Spearman correlation with these assays. A low value means that at least one of them does not measure the protein well                                                              |

NPX is on a log2 scale, so the usual formula SD / mean would be wrong. The CV is 100 × √(exp((ln 2 × SD)²) − 1), where SD is the standard deviation of the NPX values. Values near the limit of detection are less precise, so always compare the CV of an assay with its detectability. Three controls per plate give a rough estimate only.

`<dataset>_sample_metrics.tsv` has one row per sample and panel. Values of blocks that the laboratory rejected are left out of the comparisons. Their internal controls are still checked, because they can explain the rejection:

| Column                                                            | Description                                                                                                                          |
| ----------------------------------------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------ |
| `sample_id`, `sample_uid`, `plate_id`, `panel`                    | The sample and where it was measured                                                                                                 |
| `assays`, `blocks`                                                | Assays and blocks of the panel                                                                                                       |
| `failed_blocks`, `warned_blocks`                                  | Blocks with the vendor status `FAIL` or `WARN`                                                                                       |
| `percent_failed`                                                  | Percent of the assays that are in a failed block                                                                                     |
| `assays_with_lod`, `assays_detected`, `percent_detected`          | Assays with a value and a limit of detection, and those above the limit                                                              |
| `iqr`, `median`                                                   | Interquartile range (spread of the middle half) and median of the values                                                             |
| `pc1`, `pc2`                                                      | First two principal components. Proteins are scaled, and only assays with up to 25% of samples below the limit of detection are used |
| `pca_assays`                                                      | Number of assays in the principal component analysis                                                                                 |
| `pc1_percent`, `pc2_percent`                                      | Percent of the variation that the component explains                                                                                 |
| `iqr_distance`, `median_distance`, `pc1_distance`, `pc2_distance` | Distance from the mean of all samples in standard deviations. Empty with too few samples for the limit `--outlier_sd`                |
| `largest_control_deviation`                                       | Largest distance of an incubation or amplification control from the plate median in NPX. Empty if the export has no such controls    |

An unusual sample is not always a bad sample. Strong biological effects look the same as technical ones, so these rules only flag. The comparison uses all samples of a panel. If groups differ strongly, for example different sample types, put them in separate datasets.

### Identity of the samples

Three checks find mixed up or damaged samples. Each check first tests whether it can work with the dataset, and `<dataset>_identity_checks.tsv` gives the reason if it cannot:

- **Reported sex:** compares six proteins that are made in testis, epididymis and prostate (INSL3, TEX101, EDDM3B, SPINT3, ACRV1, KLK3) with the column `reported_sex`. It needs 5 women and 5 men, and the proteins must separate them clearly. People below 14 years are left out if the sample table has the column `age`, because boys have as little of these proteins as girls before puberty. Without this column, such boys are flagged.
- **Same person:** compares the samples of one `subject_id` with each other and with everyone else, on the assays that differ more between people than within a person. It needs 5 people with two or more samples.
- **Haemolysis:** proteins from inside red blood cells. It needs 3 of them on the panel and 10 samples, and no sample table.

| Column                                           | Description                                                                                                                |
| ------------------------------------------------ | -------------------------------------------------------------------------------------------------------------------------- |
| `subject_id`                                     | The person, from the sample table                                                                                          |
| `sex_score`                                      | 1 is the typical man, -1 the typical woman and 0 the middle                                                                |
| `sex_check`                                      | `agrees`, `disagrees`, `too young` (below 14 years), or `unclear` for values near the middle. Empty without a reported sex |
| `samples_of_person`                              | Number of samples of this person                                                                                           |
| `correlation_with_person`                        | Highest correlation with another sample of the same person                                                                 |
| `closest_other_person`, `correlation_with_other` | The most similar other person, and the correlation with the most similar sample of that person                             |
| `person_check`                                   | `agrees`, `matches another person`, `unclear` if it fits nobody well, or `one sample only`                                 |
| `red_cell_score`                                 | Difference of the red cell proteins from the typical sample in NPX. 1 is about twice the amount                            |
| `red_cell_distance`                              | The same in robust standard deviations. A sample is flagged above `--outlier_sd` if the score is at least 1                |

In tests with 40 artificial swaps in a public study with repeated samples, 39 were found, and none of the 433 samples was flagged without a swap. With exactly two samples per person, a swap puts all four samples of both people on the list, because the values cannot show which tube was swapped. With only one or two samples per person fewer swaps are found, so a study without findings can still contain a swap.

The study report names these samples before the first result, because one swapped pair can change many results.

### Findings

Columns of `<dataset>_findings.tsv`. The table also repeats the meaning, the advice and the action of the rule:

| Column                                                  | Description                                                                                                                                                                                                                                                  |
| ------------------------------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------ |
| `level`                                                 | What the finding is about: `assay`, `assay_plate` (one assay on one plate), `sample`, `sample_panel` (one panel of a sample) or `sample_block` (one block of a panel in one sample). `value` is for rules that are only used in the lists of excluded values |
| `sample_id`, `feature_id`, `panel`, `block`, `plate_id` | Where it was found. Empty if it does not apply                                                                                                                                                                                                               |
| `rule`                                                  | Rule, see the next table                                                                                                                                                                                                                                     |
| `value`                                                 | Measured value or status. For unusual samples the distance in standard deviations                                                                                                                                                                            |
| `limit`                                                 | Limit of the rule                                                                                                                                                                                                                                            |

<!-- qc rules -->

| Rule                     | About          | Meaning                                                                                                                                                                                                                                                     | What to do                                                                                                                                                                                                                                                                                                           |
| ------------------------ | -------------- | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `assay_vendor_warning`   | `assay_plate`  | The laboratory software marked this assay with a warning on this plate.                                                                                                                                                                                     | Read the results of this assay with care, and compare plates with and without the warning.                                                                                                                                                                                                                           |
| `high_intra_cv`          | `assay`        | Repeated sample controls on one plate differ by more than --max_intra_cv.                                                                                                                                                                                   | Small effects of this assay are not reliable. Check whether many samples are below the limit of detection.                                                                                                                                                                                                           |
| `high_inter_cv`          | `assay`        | Repeated sample controls on all plates together differ by more than --max_inter_cv.                                                                                                                                                                         | Check whether the plates differ in this assay, and adjust for the plate in the models.                                                                                                                                                                                                                               |
| `sample_vendor_fail`     | `sample_block` | The laboratory software rejected this block of the sample.                                                                                                                                                                                                  | Do not use the values of this block for this sample. The other blocks of the sample are not affected.                                                                                                                                                                                                                |
| `sample_vendor_warning`  | `sample_block` | The laboratory software marked this block of the sample with a warning.                                                                                                                                                                                     | Keep the values, and check whether your main results stay the same without these samples.                                                                                                                                                                                                                            |
| `unusual_spread`         | `sample_panel` | The values of this sample are spread much more widely or narrowly than those of the other samples (interquartile range).                                                                                                                                    | Ask the laboratory about dilution, volume and handling of this sample. Check whether it is a different material.                                                                                                                                                                                                     |
| `unusual_median`         | `sample_panel` | The values of this sample are much higher or lower overall than those of the other samples (median).                                                                                                                                                        | Ask the laboratory about dilution, volume and handling of this sample. A severe disease can have the same effect.                                                                                                                                                                                                    |
| `pca_outlier`            | `sample_panel` | The protein profile of this sample is far from all other samples on the first two principal components.                                                                                                                                                     | Look for a technical reason first. Without one, keep the sample and check whether your main results depend on it.                                                                                                                                                                                                    |
| `control_deviates`       | `sample_block` | An internal control that was added to every sample in the same amount differs from the plate median by more than --max_control_deviation.                                                                                                                   | The measurement of this block may have gone wrong in this sample. Check whether the sample is unusual in other checks too.                                                                                                                                                                                           |
| `sex_disagrees`          | `sample`       | Proteins that are made in testis, epididymis and prostate do not fit the reported sex of this person.                                                                                                                                                       | Check the sample table and the labels first. Surgery, hormone treatment and variations of sex development can also explain it, and so does the age of boys before puberty if the sample table has no column age. If both samples of a person are flagged, the entry in the table is more likely wrong than the tube. |
| `matches_another_person` | `sample`       | This sample is as similar to a sample of another person as samples of one person usually are, and it does not fit its own person. With two samples per person all samples of both people are listed, because the values cannot show which tube was swapped. | Look for a swap with the person in the column closest_other_person of the identity table. Correct the sample table only with proof from the laboratory, otherwise exclude the samples.                                                                                                                               |
| `red_cell_proteins`      | `sample`       | Proteins from inside red blood cells are much higher than in the other samples, which is typical for broken red cells (haemolysis).                                                                                                                         | Ask whether the sample was red. Do not interpret red cell proteins in this sample, and check whether your main results stay the same without it.                                                                                                                                                                     |
| `excluded_by_user`       | `sample`       | The sample table says that this sample must not be used. The reason is in the column value.                                                                                                                                                                 | Nothing. Remove the entry in the column exclude to use the sample again.                                                                                                                                                                                                                                             |
| `too_many_failed`        | `sample`       | The laboratory software rejected more of this sample than --max_failed_fraction allows, so the whole sample is left out.                                                                                                                                    | Measure the sample again if possible. Raise --max_failed_fraction only if the remaining blocks answer your question.                                                                                                                                                                                                 |
| `replicate_not_used`     | `sample`       | The same sample was measured several times, and another measurement is used. The column value has the replicate group.                                                                                                                                      | Nothing. Use --replicate_handling to choose another rule.                                                                                                                                                                                                                                                            |
| `low_detectability`      | `assay`        | More samples are below the limit of detection than --max_below_lod allows.                                                                                                                                                                                  | Read results of this protein with care, because small values are mostly noise. Use --lod_action exclude to leave such assays out.                                                                                                                                                                                    |
| `control`                | `value`        | The row belongs to a control sample or to an internal control assay.                                                                                                                                                                                        | Nothing. Controls are used for the quality control only.                                                                                                                                                                                                                                                             |
| `not_measured`           | `value`        | The export has no value.                                                                                                                                                                                                                                    | Nothing. The laboratory software leaves values out, for example in rejected blocks.                                                                                                                                                                                                                                  |

<!-- end of qc rules -->

## Plates

<details markdown="1">
<summary>Output files</summary>

- `normalised/`
  - `<dataset>_plate_balance.tsv`: whether the traits of your models are spread over the plates
  - `<dataset>_plate_effects.tsv`: differences between the plates for each assay
  - `<dataset>.parquet`: all values after the normalisation, only with `--within_normalisation intensity`

</details>

Samples are measured on plates, and every plate differs a little. If all patients are on one plate and all healthy people on another, nobody can tell the disease from the plate. This step shows whether your study has this problem.

By default no value is changed, because the laboratory has already made the plates comparable with controls. In that case `quality_control/<dataset>.parquet` has the values to use.

### Are the traits spread over the plates?

`<dataset>_plate_balance.tsv` compares every trait of your models between the plates. It needs `--samples` and `--models`:

| Column               | Description                                                                                                                                                    |
| -------------------- | -------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `panels`             | Panels with the same samples on the same plates                                                                                                                |
| `trait`              | Column of the sample table                                                                                                                                     |
| `compared`, `number` | How many `people` were compared, or `samples` if the trait changes within a person                                                                             |
| `strength`           | Link between trait and plate, from 0 (none) to 1 (complete). Cramér's V for groups, correlation ratio of the ranks for numbers. Few samples give higher values |
| `p_value`            | How often a random order gives a link of this strength (9,999 random orders)                                                                                   |
| `result`             | `differs` if P is below 0.01, `no sign of a difference`, or `not possible`                                                                                     |
| `detail`             | Why the comparison was not possible                                                                                                                            |
| `what_to_do`         | Advice if the trait differs                                                                                                                                    |

`no sign of a difference` is not a proof. In a small study even a strong imbalance can stay unnoticed, so look at the strength too.

### How much do the plates differ?

`<dataset>_plate_effects.tsv` has one row for each assay. The columns that end in `_after` are only filled after intensity normalisation:

| Column                 | Description                                                                                                               |
| ---------------------- | ------------------------------------------------------------------------------------------------------------------------- |
| `plates`               | Plates with used values of this assay                                                                                     |
| `smallest_plate`       | Smallest number of samples on a plate, without samples that have a warning                                                |
| `normalised`, `reason` | Whether the assay was changed, and why not                                                                                |
| `difference`           | Distance between the highest and the lowest plate median in NPX                                                           |
| `plate_percent`        | Percent of the differences between samples that the plate explains (omega squared). It is about 0 if there is only chance |
| `control_difference`   | The same distance for the sample controls. They are the same material on every plate, so this difference is technical     |

The difference between plates has two sources: the measurement, and the people on the plates. The sample controls show only the first. If the samples differ much more than the controls, the people differ.

### Intensity normalisation

With `--within_normalisation intensity`, every assay gets the same median on every plate. The calculation is done by `olink_normalization()` of OlinkAnalyze, as the vendor describes it [(Wik et al. 2021)](https://doi.org/10.1016/j.mcpro.2021.100168). Samples with a warning do not count for the medians.

The limit of detection moves together with the values, so values stay above or below it. The column `plate_shift` in the Parquet file has the change of each value. Subtract it to get the old value back.

**Compare `control_difference` with `control_difference_after`.** If the controls are further apart after the normalisation, it has added a difference instead of removing one. This happens in real data: in the public dataset PAD000002, the difference of the controls grows from 0.47 to 0.84 NPX, because the two plates have different people.

## Bridging

<details markdown="1">
<summary>Output files</summary>

- `bridging/`
  - `bridged_bridge_plan.tsv`: which datasets are connected, and why others are not
  - `bridged_bridges.tsv`: the samples that connect them
  - `bridged_bridge_quality.tsv`: how well it worked for each assay
  - `bridged_bridge_summary.tsv`: how well it worked in total
  - `bridged_bridge_components.tsv`: the two main directions in which the samples differ, before and after the adjustment. Bridge samples have the same name in the column `pair`
  - `bridged.parquet`: all values of the connected datasets on one scale

</details>

NPX values of two projects are not comparable, even for the same assay. They can be compared if some samples were measured in both. These are called bridge samples. The difference of the bridge samples shows how far each assay has moved between the projects, and one project is shifted by this amount.

This step runs if the samplesheet has more than one dataset and a sample table is given. Two samples are a bridge if they have the same `subject_id` and the same `timepoint`. **Datasets without bridge samples are never merged.** They are analysed on their own.

One dataset is the reference and does not change. The LOD of the other datasets moves together with their values. The column `bridge_shift` has the change of each value. A bridge sample is the same material twice, so only its measurement in the reference is used afterwards. The other one is marked with `measured_in_reference`.

### How the shift is calculated

- **Same product:** `olink_normalization()` of OlinkAnalyze with bridge samples.
- **Same product with `--bridge_method bamboo`:** our own version of the method in [Smits 2025](https://doi.org/10.1038/s41598-024-84320-4), written from the article. Bridge samples with an unusual total difference and values below the LOD are left out. A robust line through all bridge values of all proteins gives an intercept and a slope for the whole dataset. Each protein then has its own factor. The note in `bridged_bridge_summary.tsv` has the line, the samples that were left out, and the result that the median would have. The LOD moves in the same way.
- **Different products** (Explore 3072, Explore HT and Reveal): the assays are matched with the tables of OlinkAnalyze, and the shift is the median difference of the bridge samples. The quantile smoothing of OlinkAnalyze is not offered. It needs the sequencing counts of both datasets, and no public data exist to test it here.

### Did it work?

The shift always fits the samples it was calculated from. An honest test needs other samples. For this reason half of the bridge samples is used to calculate the shift, and the difference that is left is measured in the other half. This is repeated 50 times.

`bridged_bridge_quality.tsv` has one row for each pair of assays:

| Column                                          | Description                                                                                                 |
| ----------------------------------------------- | ----------------------------------------------------------------------------------------------------------- |
| `dataset`, `feature_id`, `reference_feature_id` | The shifted dataset, its assay, and the assay of the reference                                              |
| `method`                                        | `bridge normalisation`, `median centring` or `BAMBOO`                                                       |
| `used`                                          | `yes`, or `no` if another assay of the same protein fits better                                             |
| `result`                                        | `poor` if the difference in new samples is above 0.3 NPX or the correlation is below 0.5, otherwise `good`  |
| `shift`                                         | NPX that were added to the values. With `BAMBOO` it depends on the value, and this is the one of the median |
| `difference_before`                             | Median difference between the datasets before the shift                                                     |
| `difference_held_out`                           | Difference that is left in bridge samples that were not used for the calculation                            |
| `correlation`                                   | Spearman correlation of the bridge samples. A low value means that the two assays do not measure the same   |
| `percent_below_lod`                             | Values below the detection limit in the reference. Such assays are often connected poorly                   |

Do not interpret an assay with the result `poor` from the joined data alone. In the public datasets PAD000022 (Explore 3072) and PAD000019 (Explore HT) with 80 shared samples, the median difference falls from 0.32 to 0.08 NPX, but 866 of 2,852 assays are `poor`, mostly because their values are close to the limit of detection.

With `BAMBOO`, an assay is also `poor` if fewer than 6 bridge samples are above the LOD in both datasets.

## Explore

<details markdown="1">
<summary>Output files</summary>

- `explore/`
  - `<analysis>_experiment.rds`: all values, samples and proteins in one R object (`SummarizedExperiment`)
  - `<analysis>_matrix.tsv`: values that are used, one row for each assay and one column for each sample
  - `<analysis>_samples.tsv`: the samples of the matrix with your traits and the results of the quality control
  - `<analysis>_features.tsv`: the assays of the matrix with their names, the share of values below the LOD, and the result of the quality control (`quality`, `quality_findings`, `intra_cv`, `inter_cv`). With several datasets it is the worst result
  - `<analysis>_pca.tsv`: position of each sample on the first ten principal components
  - `<analysis>_pca_traits.tsv`: which traits the components follow
  - `<analysis>_pca_stability.tsv`: the first three components next to those with all assays, also the poorly detected ones
  - `<analysis>_variance.tsv`: how much of the differences of each protein a trait explains, in percent

</details>

This step answers one question: **what do the samples differ by?** A principal component is a direction in which many proteins change together. If the first component follows the plates or the datasets, the measurement has a larger influence than your question. Then look at [Plates](#plates) and [Bridging](#bridging) first.

- **Traits of the components.** `percent_of_variance` is the share of all differences that belongs to the component. `percent_explained` is the share of the component that the trait explains. Traits are the dataset, the plate and the variables of your models.
- **Share of each trait.** variancePartition divides the differences of each protein between the traits and the person ([Hoffman and Schadt 2016](https://doi.org/10.1186/s12859-016-1323-z)). `unexplained` is the rest. Samples without a value for one of the traits are left out. It needs 20 samples.
- **Which assays are used.** Assays with more than 25% of the values below the LOD or more than 10% missing values are left out here, because they show mainly noise. `<analysis>_pca_stability.tsv` shows what changes with the poorly detected assays: `nearest_component` is the most similar component with all assays, and `correlation` says how similar it is (1 is the same).

The R object has three tables of values: `npx` (values that are used), `npx_all` (also the values that the quality control left out) and `below_lod`. Open it like this:

```r
library(SummarizedExperiment)
study <- readRDS("cohort_a_experiment.rds")
assay(study, "npx")[1:5, 1:5]
colData(study)
rowData(study) # with the quality of each assay
```

## Association

<details markdown="1">
<summary>Output files</summary>

- `association/`
  - `<analysis>_<model>_results.tsv`: one row for each protein and comparison
  - `<analysis>_<model>_design.tsv`: checks of the study design
  - `<analysis>_<model>_context.tsv`: numbers of significant proteins and the smallest difference that could be found
  - `<analysis>_<model>_robustness.tsv`: repeated calculations for the significant proteins
  - `<analysis>_<model>_untested.tsv`: proteins without a test, with the reason
  - `<analysis>_<model>_values.tsv`: single values of the six clearest proteins of each comparison, for the plots of the report
  - `<analysis>_<model>_noise.tsv`: mean of each protein, and the spread that the model does not explain (`residual_sd`)
  - `<analysis>_<model>_model.json`: what was calculated, in one sentence and as data

</details>

This step runs with `--models`. The `<analysis>` is the name of a dataset, `bridged` for connected datasets, or `meta` for models with `strategy: meta`. If a model cannot be used for an analysis, its JSON file has the status `skipped` and the reason.

### Which method is used

| Question of the model                    | Method                                                                                          |
| ---------------------------------------- | ----------------------------------------------------------------------------------------------- |
| Groups, a number, or ordered levels      | Linear model with [limma](https://doi.org/10.1093/nar/gkv007)                                   |
| The same with several samples per person | Mixed model with `dream` of [variancePartition](https://doi.org/10.1093/bioinformatics/btaa687) |
| Time to an event                         | Cox model with the R package survival                                                           |
| Several datasets without shared samples  | One model in each dataset, joined with [metafor](https://doi.org/10.18637/jss.v036.i03)         |

`dream` cannot fit proteins with a missing value in the version used here. For these the same mixed model is fitted with `lmerTest`, with the same moderation of the variance.

Connected datasets always have the dataset as a covariate. With `stratify_by` or `interaction`, there is one row for each subgroup and one for the difference between the subgroups. **Only the row `difference` tells whether subgroups differ.** A protein that is significant in women and not in men can still have the same effect in both.

### How to read a result

1. `significant` is `yes` if `fdr` is below `--fdr`.
2. `effect` is the size: the difference in NPX between the groups, or per unit of a number. 1 NPX is a doubling. `fold_change` and `percent_change` say the same in other words. `ci_low` and `ci_high` show how uncertain it is.
3. `effect_in_technical_sd` compares the size with the measurement error. A value below 1 is smaller than the error of one measurement.
4. `lod_check` and the robustness table show whether the result depends on values below the LOD or on the method.

| Column                                    | Description                                                                                                                           |
| ----------------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------- |
| `contrast`, `kind`                        | The comparison. `main`, `subgroup` or `difference`                                                                                    |
| `direction`                               | The direction in words                                                                                                                |
| `p`, `fdr`                                | P value, and after correction for the number of proteins (Benjamini-Hochberg)                                                         |
| `overall_p`, `overall_fdr`                | Test of all groups together, for traits with more than two groups. A comparison is only significant if this test is too               |
| `not_linear_p`                            | For ordered levels: a small value means that the change is not the same from level to level                                           |
| `shrunken_effect`                         | Effect after shrinkage of uncertain values with [ashr](https://doi.org/10.1093/biostatistics/kxw041). Better for ranking              |
| `standardised_effect`                     | Effect divided by the standard deviation that is left after the model                                                                 |
| `percent_below_lod`                       | Share of the used samples below the LOD                                                                                               |
| `censored_effect`, `censored_p`           | Effect of a model that knows that values below the LOD are only an upper limit, for proteins with more than 5% of them                |
| `detection_p`                             | Test whether the protein is detected more often in one group, for 25 to 75% below the LOD                                             |
| `lod_check`                               | `not_needed`, `robust`, `attenuated` (less than half of the effect, or no longer P < 0.05), `sign_change`, `not_possible` or `no_lod` |
| `hazard_ratio`, `hazard_ratio_per_sd`     | For Cox models: risk with 1 NPX or 1 standard deviation more. `effect` is its natural logarithm                                       |
| `proportional_hazards_p`                  | For Cox models: a small value means that the effect changes with time                                                                 |
| `heterogeneity_percent`, `same_direction` | For joined datasets: how much the datasets disagree                                                                                   |

For models with `nonlinear: true`, `effect` is the difference between the highest and the lowest third of the trait. It describes the curve and has no own test.

### Is the result robust?

The most significant proteins (up to 200) are tested again under other conditions. `pass` means that the direction is the same and at least half of the effect is left. The checks marked with a star also need P < 0.05.

| Check                        | What is different                                                |
| ---------------------------- | ---------------------------------------------------------------- |
| `ranks` \*                   | Ranks instead of values, so that extreme values count less       |
| `most_influential_sample` \* | Without the sample that changes the result most                  |
| `each_dataset`, `each_plate` | Without each dataset or plate in turn. The worst result is shown |
| `without_flagged_samples`    | Without samples that have a finding in the quality control       |
| `with_red_cell_score` \*     | With the score for broken red blood cells as covariate           |

### Checks of the design

`<analysis>_<model>_design.tsv` shows if the samples can answer the question.

| Check                                  | What is compared                                                                                                                                                                                      |
| -------------------------------------- | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| Complete information                   | Samples that are not used, because a value is missing                                                                                                                                                 |
| Samples per group                      | Size of the groups. Fewer than 10 samples are a warning                                                                                                                                               |
| Repeated people                        | Several samples of one person need `random` in the model                                                                                                                                              |
| Trait and dataset, trait and plate     | Are the groups spread evenly over the datasets and plates?                                                                                                                                            |
| Trait and tube type, storage time etc. | Were the samples of the groups collected and stored in the same way? Uses the columns `tube_type`, `time_to_centrifugation`, `time_to_freezer`, `storage_time` and `freeze_thaw` of your sample table |
| Trait and covariates                   | How much of the trait the covariates explain                                                                                                                                                          |

A difference in the handling of the samples is a warning if it is significant (P < 0.01) and explains at least 4% of the variation. Add the column to the `covariates` of the model, or explain why it does not matter.

The run stops if the trait cannot be separated from a covariate or the dataset, and if several samples of a person would be treated as independent. If all groups are on different plates, this is reported as `serious`, and no calculation can repair it. If the groups are only spread unevenly, there is a `warning`. Then add the covariate `@plate` to the model: in made-up studies, about 4% of the significant proteins were wrong with it, and 28% without it ([validation](validation.md)).

## Prediction

<details markdown="1">
<summary>Output files</summary>

- `prediction/`, only for models with `prediction: true`
  - `<analysis>_<model>_prediction.json`: the result in words, with its limits
  - `<analysis>_<model>_performance.tsv`: how good each prediction is, with a 95% interval
  - `<analysis>_<model>_calibration.tsv`: predicted and observed values in five groups of people
  - `<analysis>_<model>_decisions.tsv`: net benefit for each threshold, only for two groups
  - `<analysis>_<model>_subgroups.tsv`: how good the prediction is by sex and age
  - `<analysis>_<model>_proteins.tsv`: how often each protein was chosen, and its weight in the final model
  - `<analysis>_<model>_panels.tsv`: how good the prediction is with only 1, 2, 3, 5, 10, 20 or 50 proteins
  - `<analysis>_<model>_small_panel.tsv`: the proteins of the smallest panel that is good enough, with their weights
  - `<analysis>_<model>_people.tsv`: the prediction for each person
  - `<analysis>_<model>_final.tsv`: the final model, fitted to all people
  - `<analysis>_<model>_score_model.tsv`: the proteins alone and the small panel, as a table for `--score_models` in another study
  - `<analysis>_<model>_tripod_ai.md`: a draft for the [TRIPOD+AI checklist](https://doi.org/10.1136/bmj-2023-078378), with what the pipeline knows, a description of the people, and a list of what you have to write

</details>

Three predictions are compared: the clinical variables alone, the proteins alone, and both together. The method is the elastic net of [glmnet](https://doi.org/10.18637/jss.v033.i01), which chooses a small number of proteins. The clinical variables are always kept in the model.

- **`validation`**: `cross-validation` leaves out a fifth of the people, five times, and repeats this five times. `dataset ... predicted by the others` leaves out a whole dataset. `kept back` are the datasets of `validate_on`.
- **`value`**: AUC for two groups and C-index for survival (0.5 is chance, 1 is perfect), R2 for numbers (0 is no better than the mean).
- **`Gain from the proteins`**: the difference between both together and the clinical variables alone. If its interval contains 0, it is not shown that the proteins add something.
- **`Random forest`**: many decision trees ([ranger](https://doi.org/10.18637/jss.v077.i01)) with the same proteins and clinical variables. They also find curves and combinations, for example a protein that only matters in older people. **`Gain from the random forest`** is the difference to the elastic net. If its interval is above 0, a sum of straight lines misses a part of the relation. The random forest is only a comparison: the final model, the calibration and the small panel are always from the elastic net.
- **`slope`** of the calibration: 1 is ideal. Below 1, the predicted values are too extreme, which is common in small studies.
- **`chosen_percent`**: in how many repetitions a protein was chosen. Proteins that rise and fall together can replace each other, so a low number does not mean that a protein is not related to the trait.
- **`loss`** of the panels: how much worse a small panel is than all proteins. The smallest panel that loses at most 0.01 is reported. In each repetition, its proteins are chosen again without the people who are predicted. If the proteins add nothing, no panel is reported.
- The table of the final model has the weight for one standard deviation. `center` and `spread` are the mean and the standard deviation of the study.
- The draft for the checklist is not a finished text. It says which data, methods and numbers belong to which item. The original items explain what readers need to know about each of them.

**The 95% intervals.** In the cross-validation they come from the results of the single folds. The trainings of the folds share most of their people, so the folds agree more than new studies would. The interval is made wider for this, after [Nadeau and Bengio 2003](https://doi.org/10.1023/A:1024068626366). For datasets that were not used for the training, the people are drawn again (bootstrap), because the model is fixed there. No interval contains the choice of the study: a prediction is usually worse in another hospital or population.

## Other data

<details markdown="1">
<summary>Output files</summary>

- `multiomics/`, only with `--omics`
  - `<analysis>_omics_people.tsv`: samples and features of each kind of data
  - `<analysis>_omics_pairs.tsv`: each protein with the values of the same gene in the other data
  - `<analysis>_omics_swaps.tsv`: does the RNA of each sample fit to its proteins?
  - `<analysis>_omics.json`: the result in words, with its limits
  - `<analysis>_patterns.tsv`: one value for each sample and shared pattern
  - `<analysis>_pattern_variance.tsv`: how strong each pattern is in each kind of data
  - `<analysis>_pattern_features.tsv`: the features with the largest weight
  - `<analysis>_pattern_traits.tsv`: technical variables and traits that a pattern follows
  - `<analysis>_<model>_omics_performance.tsv`, `_omics_features.tsv`, `_omics_groups.json`: all data together against each single one

</details>

- **Pairs.** The correlation of ranks after age, sex and the shares of the blood cells were taken out. With several visits, the first sample of each person is used. Proteins in plasma come from many tissues, and RNA from blood cells only. No agreement does not mean that one of the values is wrong.
- **Swapped samples.** The pairs that agree best are used as a fingerprint. Two samples are `probably swapped` if each fits best to the other one, and if this is 100 times more likely than no swap, after counting how many swaps are possible. `evidence` is the logarithm (base 10) of this ratio. `does not fit` means that a sample fits much better to somebody else, but not the other way round. With few or weak pairs a swap can stay unnoticed. Nothing is changed.
- **Shared patterns.** [MOFA2](https://doi.org/10.1186/s13059-020-02015-1) finds them without the groups. The analysis is repeated five times with 80% of the people, and only patterns that come back in at least half of them are kept (`came_back`). A pattern that explains less than 2% of the differences in every kind of data is left out. `shared` is `yes` if the pattern explains at least 2% of the differences in two or more kinds of data. The others belong to one kind of data only. When a pattern is compared with a trait, each person counts once. A pattern that mainly follows the plate or the dataset is technical.
- **Groups.** [DIABLO](https://doi.org/10.1093/bioinformatics/bty1054) chooses a few features of each kind of data. All choices are made without the people who are predicted. The intervals are calculated as in the [prediction](#prediction). If the interval of the gain contains 0, it is not shown that several kinds of data are better than the best single one.

The 2,000 features with the largest differences between people are used for the patterns and groups, so that a kind of data does not win only because it has more features.

### Proteins and RNA side by side

<details markdown="1">
<summary>Output files</summary>

- `multiomics/`, only with data of the type `rna` in `--omics`
  - `<analysis>_<data>_<model>_joint_genes.tsv`: effect of each protein and of the RNA of the same gene
  - `<analysis>_<data>_<model>_joint_sets.tsv`: gene sets with the results of the proteins, of the RNA, and of both together
  - `<analysis>_<data>_<model>_joint.json`: the result in words, with its limits
  - `rna/<analysis>_<data>_<model>_rna_results.tsv`, `_rna_gene_sets.tsv`: your model and the gene sets for the RNA alone

</details>

The RNA is tested with the same models and gene sets as the proteins. A plasma panel measures a small and special part of all genes, so each kind of data is compared with its own background: the genes that it measured. Only then the results of each gene set are joined.

- **Joint P value.** Both results become normal scores with a sign for the direction, and their sum is tested (Stouffer). Two results with the same direction support each other, and opposite ones cancel. The data come from the same people and are not independent, so the dependence is estimated from the gene sets that are clear in neither, plus one standard error (`dependence`). With fewer than 30 such gene sets, a careful value of 0.5 is used.
- **`supported_by`.** `proteins and RNA`: significant in both, with the same direction. `only both together`: too weak in each one alone. `opposite directions`, `proteins only` and `RNA only` are also results, not mistakes.
- **Names.** RNA has gene symbols only. Gene sets with UniProt IDs, for example the collection `complexes`, cannot be tested in the RNA. Panels with fewer proteins than `--enrichment_min_proteins` have no gene set tests, so only the genes are compared.
- The plates in your model are the plates of the proteins, not the batches of the RNA. Correct the RNA for its own batches first.
- The RNA needs the log scale and a correction for the number of reads. For a study of the RNA itself, use a pipeline that was made for it.

### Activity from RNA

<details markdown="1">
<summary>Output files</summary>

- `multiomics/activity/`, only with data of the type `rna` in `--omics`
  - `<analysis>_<data>_activity.tsv.gz`: one value for each sample and signature
  - `<analysis>_activity_signatures.tsv`: how many genes of each signature are in the RNA, and if it was used
  - `<analysis>_activity_cytokines.tsv`: cytokines in plasma against the response of the cells to them
  - `<analysis>_<data>_<kind>_<model>_activity_results.tsv`: your models for the activity
  - `<analysis>_activity.json`: the result in words, with its limits
  - `activity_signatures.tsv.gz`, `activity_sources.tsv`: the published responses, with version, licence and checksum, and if they came from the container or were downloaded

</details>

Cells change their RNA after contact with a cytokine, when a pathway is active, or when a transcription factor works. These published responses are used:

| Kind                    | Source                                                | Method                                                            |
| ----------------------- | ----------------------------------------------------- | ----------------------------------------------------------------- |
| `cytokines`             | [CytoSig](https://doi.org/10.1038/s41592-021-01274-5) | Ridge regression of all cytokines together, as in the publication |
| `pathways`              | [PROGENy](https://doi.org/10.1038/s41467-017-02391-6) | `run_mlm` of [decoupleR](https://doi.org/10.1093/bioadv/vbac016)  |
| `transcription_factors` | [CollecTRI](https://doi.org/10.1093/nar/gkad841)      | `run_ulm` of decoupleR                                            |

- **Only RNA.** Proteins in plasma come from many tissues. The same calculation with them would give numbers without a meaning, so the pipeline does not offer it.
- **Relative values.** Each gene is compared with its mean in this study. A value of 0 is the average sample, not a missing activity.
- **Too few genes.** A signature is used if at least 5 genes and half of its genes are in the RNA.
- **Cytokines in plasma.** The correlation of ranks after age, sex and the shares of the blood cells were taken out, with one sample for each person. `place_of_own_response` is 1 if the measured cytokine fits best to its own response, compared with the responses to all other cytokines. `agree` needs a place up to 3. Many responses look alike, for example those to the interferons.
- **All cytokines together.** With five or more measured cytokines, the mean agreement is compared with 10,000 random pairs of a cytokine and a response (`chance`). Look at this number first. If it is not below 0.05, single agreements can have a common cause, for example the mixture of blood cells.
- **Different kinds.** Cytokines, pathways and transcription factors are corrected for many tests one by one.
- **Shared genes.** Many transcription factors act on the same genes, and each factor is calculated alone. If one of them changes, the others with the same genes change as well. Read a list of factors as a hint to one process, not as separate findings.

The activity says how much a sample looks like cells after contact with a cytokine. It does not prove that this cytokine was there. Cytokines act near the cells that release them, so the plasma and the cells can differ, and both can be right.

## Mediation

<details markdown="1">
<summary>Output files</summary>

- `mediation/`, only for models with `mediation`
  - `<analysis>_<model>_mediation.tsv`: one row for each protein
  - `<analysis>_groups_<model>_mediation.tsv`: the same for the [groups of proteins](#protein-groups) that rise and fall together
  - `<analysis>_<model>_mediation.json`: the result in words, with its limits

</details>

| Column                                      | Meaning                                                                                                                                                                                         |
| ------------------------------------------- | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `exposure_to_protein`, `protein_to_outcome` | Both steps, for one standard deviation of the protein                                                                                                                                           |
| `p`, `fdr`                                  | The larger P value of both steps. Both must be there                                                                                                                                            |
| `on_the_way`                                | `possible` or `not shown`                                                                                                                                                                       |
| `indirect_effect`                           | Change of the outcome through the protein. For a binary outcome, the change of the probability                                                                                                  |
| `direct_effect`, `total_effect`             | Change that does not run through the protein, and the whole change                                                                                                                              |
| `percent_through_protein`                   | Never more than 100. Empty if the whole effect is not clear                                                                                                                                     |
| `e_value`, `e_value_of_interval`            | How strong an unknown common cause of protein and outcome must be to explain the [result](https://doi.org/10.7326/M16-2607), and the end of its interval. Close to 1 means a weak one is enough |

The effects are for one standard deviation of a continuous exposure, or for the group instead of the reference. The model allows that the protein acts differently at different levels of the exposure. The size is calculated for up to 50 proteins.

## Genotypes

<details markdown="1">
<summary>Output files</summary>

- `pqtl/`, only with `--genotypes`
  - `<analysis>_pqtl_regions.tsv`: one row for each protein and each place in the genome that changes its level
  - `<analysis>_pqtl_causal_variants.tsv`: the variants of these places that could be the reason
  - `<analysis>_pqtl_proteins.tsv`: one row for each tested protein
  - `<analysis>_pqtl_swaps.tsv`: do the proteins of a person fit to the genotypes of the same person?
  - `<analysis>_pqtl_published.tsv`: the published variants, tested in your data, only with `--published_pqtl`
  - `<analysis>_pqtl_summary_statistics.tsv.gz`: results of single variants
  - `<analysis>_pqtl.json`: the numbers of the report
  - `gene_positions.tsv`: the place of each gene. Give it to a later run with `--gene_positions`, if there is no network

</details>

PLINK 2 checks the genotypes, [regenie](https://doi.org/10.1038/s41588-021-00870-7) tests the variants, and [susieR](https://doi.org/10.1111/rssb.12388) looks for the variants that could be the reason.

Columns of the regions:

| Column                                | Meaning                                                                                                                                                                                                   |
| ------------------------------------- | --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `variant`                             | The variant with the strongest link: chromosome, position and both alleles                                                                                                                                |
| `beta`, `se`                          | Change of the protein for each copy of the `effect_allele`, in standard deviations, and its standard error                                                                                                |
| `log10p`                              | P value as -log10. 8 means P = 0.00000001                                                                                                                                                                 |
| `percent_explained`                   | Share of the differences between people that the variant explains. In small studies it is too high                                                                                                        |
| `type`                                | `cis`: up to 1 million base pairs from the gene of the protein. `trans`: further away. `gene position not known`: for example complexes of several genes                                                  |
| `evidence`                            | `genome-wide`: P below 5e-8 divided by the number of proteins. `near the gene only`: found among the variants near the gene, after correction for the number of variants and proteins (FDR)               |
| `signals`                             | Number of separate variants in this place, from susieR                                                                                                                                                    |
| `variants_in_set`, `best_probability` | How many variants could be the reason, and the probability of the best one. One variant with a probability near 1 is the clearest result                                                                  |
| `protein_changed`                     | `yes` if a probable variant changes the protein itself. The antibody can then bind better or worse, although the amount is the same. `not checked` without `--variant_consequences`                       |
| `proteins_here`                       | Number of proteins that this place changes. Many proteins mean that it acts on blood cells or the immune system, not on one protein                                                                       |
| `known_region`                        | `HLA` or `ABO`. These regions change many proteins, and their variants are hard to tell apart                                                                                                             |
| `published`                           | Only with `--published_pqtl`: `known`, `known, opposite direction`, `known region, other variant`, `known region` (its variants are not in your genotypes), `new` or `protein not in the published study` |
| `published_variant`, `published_r2`   | The published variant that is most similar to yours, and the squared correlation of both in your people. From 0.5 on they count as the same signal                                                        |
| `inflation`                           | 1 is right. Clearly above 1, for example 1.1, relatives or ancestry may still disturb the test                                                                                                            |

Columns of the published variants. For each protein, the best variant of every region (1 million base pairs) is tested with a linear model and the same covariates:

| Column                          | Meaning                                                                                                                                                                                                  |
| ------------------------------- | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `published_beta`, `published_p` | Effect in the published study, for the last allele in `variant`                                                                                                                                          |
| `beta`, `se`, `p`               | Effect of the same allele in your study                                                                                                                                                                  |
| `chance`                        | How likely a study like yours finds this variant again, if the effect is as large as published                                                                                                           |
| `result`                        | `found again` (same direction and P below 0.05), `same direction, not clear`, `opposite direction`, `opposite direction, not clear`, `variant not in the genotypes`, `alleles not clear` or `not tested` |

The report compares the number of variants that were found again with the sum of `chance`. Clearly fewer can mean swapped samples, another ancestry or another platform. Many opposite directions mean that the alleles were mixed up. If most variants are not in your genotypes, the genome builds may differ. Such problems are written in bold in the report.

The summary statistics have the column names of the GWAS-SSF standard, so the file can be used as a protein study in `--genetic_studies`. In the same run, write `own` there instead of a file name. The column `epitope` is `yes` near a variant that changes the protein itself, and empty if this was not checked. The file has all variants near the gene of each protein. Of the other variants, it has only those with P below 0.0001 around a found place, so it is not complete there.

In the table of the swaps, `probably swapped` means that two people fit to the genotypes of each other, and `fits somebody else` that only one does. `swaps_can_be_found` in the JSON file is `false` if the variants explain too little to see every swap. Nothing is corrected.

## Genetics

<details markdown="1">
<summary>Output files</summary>

- `genetics/`, only with `--genetic_studies`
  - `<protein study>_<outcome>_genetics.tsv`: one row for each protein of the genetic study. If your own genotypes are the protein study, the name is `<protein study>_<analysis>_<outcome>_genetics.tsv`

</details>

| Column                                          | Meaning                                                                                                                         |
| ----------------------------------------------- | ------------------------------------------------------------------------------------------------------------------------------- |
| `support`                                       | `supported`, `weak`, `no effect found` or `not tested`, with the `reason`                                                       |
| `effect`, `ci_low`, `ci_high`                   | Change of the outcome for one standard deviation more of the protein. For a disease, the logarithm of the odds ratio            |
| `method`, `variants`                            | With one variant, the ratio of its two effects. With several, their weighted mean                                               |
| `cis`                                           | `yes` if only variants near the gene of the protein were used. They are preferred                                               |
| `smallest_f`                                    | Strength of the weakest variant. Below 10, the result is not reliable                                                           |
| `right_direction`                               | `yes` if the variants explain more of the protein than of the outcome                                                           |
| `same_variant`                                  | Probability that both studies share the same variant in this region, from [coloc](https://doi.org/10.1371/journal.pgen.1004383) |
| `same_variant_low`, `same_variant_high`         | The same, if shared variants are ten times less or more common than usually assumed                                             |
| `different_variants`                            | Probability that two different variants act, which are only neighbours                                                          |
| `linkage`                                       | Only with a linkage reference: `used`, `partly used` or `not used`, with the reason                                             |
| `signals`, `signals_shared`                     | Only with a linkage reference: independent signals of the protein in this region, and how many of them the outcome shares       |
| `weighted_median`, `without_one`                | From three variants on: a second method, and whether the direction stays if one variant is left out                             |
| `egger_effect`, `egger_intercept_p`             | From ten variants on: a method that allows other ways of action. A small P value of the intercept is a warning                  |
| `observed_effect`, `same_direction_as_observed` | Result of your model for the same protein                                                                                       |

`supported` needs a significant effect, the right direction, and a probability of at least 0.8 that both studies share the variant. In a large comparison, [about one third](https://doi.org/10.1038/s41588-020-0682-6) of the significant results had no shared variant.

Without a [linkage reference](usage.md#genetic-support), only the best variant of each region is used (1 million base pairs), because the relation between neighbouring variants is not in summary statistics. With a reference:

- Further variants of a region are used if they are nearly independent of the others (squared correlation below 0.1) and stay strong (P below 5e-8) when the effects of the others are removed. The weighted mean takes the remaining correlation into account.
- The shared variant is searched with [susieR and coloc](https://doi.org/10.1371/journal.pgen.1009440), which allow several variants that act in one region. `same_variant` then belongs to the strongest signal of the protein. This is only done if `p` is below `--fdr`, because it cannot change the support of the other proteins.
- If the reference has too few variants of a region, or its linkage does not fit to the studies there, this region is analysed as without a reference (`partly used`). This is common for very strong proteins and small references.

A supported result makes a cause more likely and does not prove it.

### All evidence together

With `--genetic_studies`, the folder `interpretation/` also has:

- `causal_evidence.tsv`: one row for each protein and outcome, with the result of your model, the genetics, the mediation and your own genotypes next to each other
- `causal_assumptions.tsv`: what has to be true for each genetic result
- `strobe_mr.md`: a draft for the [STROBE-MR checklist](https://doi.org/10.1136/bmj.n2233), with what the pipeline knows and a list of what you have to write

| `conclusion`                | Meaning                                                                                                                       |
| --------------------------- | ----------------------------------------------------------------------------------------------------------------------------- |
| `results disagree`          | The people of your study and the genetics show opposite directions. The outcome or its treatment may have changed the protein |
| `results agree`             | Your model and the genetics show the same direction, and the genetics are supported                                           |
| `genetics only`             | The genetics are supported. Your study found no clear difference, or did not test it                                          |
| `weak genetics`             | The genetic result has a weakness, for example no shared variant                                                              |
| `not supported by genetics` | Your model found a difference, and the genetics did not                                                                       |
| `genetics not available`    | Your model found a difference, and the genetic study has no usable variant for this protein                                   |
| `mediation only`            | Only the mediation names the protein, for an exposure (`on_the_way_from`) and an outcome that is the trait of the model       |

An assumption is `passed`, `failed` or `cannot be tested`. A passed test only means that no problem was found. Whether ancestry or the choice of the people play a role can never be tested with summary statistics, so no result has only passed assumptions. The column `own_variants` says if your own genotypes have a variant near the gene (`cis`) or far away (`trans`) that changes the protein.

## Protein groups

<details markdown="1">
<summary>Output files</summary>

- `protein_groups/`
  - `<analysis>_modules.tsv`: one row for each group with its size, its stability and its top proteins
  - `<analysis>_group_sets.tsv`: known gene sets that describe a group, at most ten for each. Only with `--models`
  - `<analysis>_members.tsv`: the group of each protein and how closely the protein follows it (`membership`, 0 to 1)
  - `<analysis>_module_scores.tsv`: one number for each sample and group
  - `<analysis>_modules_note.txt`: what was found, or why nothing was calculated
  - `<analysis>_<model>_groups_results.tsv`: your models, fitted to the groups

</details>

Many proteins in blood rise and fall together, because they come from the same cells or react to the same signal. [WGCNA](https://doi.org/10.1186/1471-2105-9-559) finds such groups. Your traits are not used for this, so the test that follows is fair. The benefit is a small number of tests instead of thousands.

1. Differences between datasets and plates are removed first, and each person counts once.
2. The groups are searched again in 20 random halves of the samples. `stability` is the share of the protein pairs that are together again. Groups below 0.5 are listed with `kept` = `no` and are not tested.
3. Each group gets one score per sample, its first principal component, in standard deviations. A higher score means that the proteins of the group are higher.

The names `M1`, `M2` and so on only show the order by size. Two things help to understand a group:

- **Known gene sets.** `<analysis>_group_sets.tsv` lists the gene sets of which the group has more proteins than expected (`times_expected`), compared with all proteins in which the groups were searched. It uses the gene sets of the [enrichment](#enrichment), the hypergeometric test, and the false discovery rate over all groups and sets (below 0.05). It describes the group, and says nothing about your traits.
- **Broken red blood cells.** `red_cell_correlation` compares the group with the red blood cell score of the samples (Spearman correlation, one sample of each person). The report shows a warning from 0.5 on. Such a group most likely comes from the handling of the samples.

## Enrichment

<details markdown="1">
<summary>Output files</summary>

- `enrichment/`
  - `<analysis>_<model>_gene_sets.tsv`: one row for each tested gene set and comparison
  - `<analysis>_<model>_gene_set_notes.tsv`: how many gene sets were tested, and why others were not
  - `collections/`: the gene sets that were used, with their version, licence and checksum

</details>

A gene set is a list of proteins with something in common, for example a pathway. This step asks whether the proteins of a set change together more than the other **measured** proteins. The comparison with the measured proteins matters: a panel is a selection, and compared with all human proteins almost every inflammation panel would show inflammation ([Timmons et al. 2015](https://doi.org/10.1186/s13059-015-0761-7)).

The test is `cameraPR` of limma. It uses the results of all proteins, not only of the significant ones, and allows for the fact that proteins of a set are related ([Wu and Smyth 2012](https://doi.org/10.1093/nar/gks461)). A protein with several assays counts once, with the assay that has the fewest values below the LOD.

Proteins in blood rise and fall together more than the default of `cameraPR` expects (a correlation of 0.01). The pipeline uses 0.05, and 0.1 for `tissue` and `complexes`. This was tested with three public Olink datasets, in which people were put into two random groups, so that every result is false. In 100 repetitions, the default gave a false set in 10 to 74 runs, depending on the dataset and the collection, and the values of the pipeline in 0 to 11.

The collections `tissue` and `blood_cells` come from the Human Protein Atlas: genes with at least four times the activity in one tissue (or a small group) compared with the others. Each tissue has two sets, because they mean different things. Proteins that are **released** reach the blood on purpose. Proteins **from inside or the surface of cells** reach it mostly when cells are damaged or renewed. A result says where the proteins are usually made. It does not say that this organ is ill.

Without enough measured members a set is not tested. Panels with fewer than 200 tested proteins are too narrow for gene sets, and the notes say so.

| Column                     | Description                                                                                                        |
| -------------------------- | ------------------------------------------------------------------------------------------------------------------ |
| `direction`, `mean_effect` | Whether the proteins of the set are higher or lower on average                                                     |
| `measured`, `total`        | Members with a result, and all members of the set                                                                  |
| `fdr`, `significant`       | Result after correction for the number of sets of the collection                                                   |
| `fdr_strict`               | The same if the proteins of a set are twice as strongly related (correlation 0.1 or 0.2)                           |
| `carried_by`               | The five proteins with the strongest signal                                                                        |
| `rests_on_one_protein`     | `yes` if nothing is left without the strongest protein                                                             |
| `over_represented_fdr`     | Second test: are there more significant proteins in the set than expected                                          |
| `group`, `representative`  | Significant sets that share most of their proteins are one group. The representative has the most measured members |

## Scores

<details markdown="1">
<summary>Output files</summary>

- `gene_set_scores/`
  - `<analysis>_scores.tsv`: one number for each sample and gene set
  - `<analysis>_scored_sets.tsv`: the sets with the number of measured proteins, and the reason if there is no score
  - `<analysis>_<model>_scores_results.tsv`: your models, fitted to the scores of the sets that you chose
  - `aging_clocks/aging_clocks.tsv`: the weights of the clocks, only with `--aging_clocks`
  - `aging_clocks/aging_clocks_sources.tsv`: publication and licence of each clock, and if the weights came from the container or were downloaded

</details>

A score is the mean of the measured proteins of a set, after each protein was put on the same scale. It is given in standard deviations: 0 is the average sample of the analysis, and 1 is one standard deviation higher. A set needs three measured proteins. If less than 10% of a set was measured, the table says so, because the score then stands for only a small part of it. A protein with several assays counts once, with the assay that has the fewest values below the LOD. Scores of different analyses cannot be compared.

`origin` says where the set comes from, and this decides whether it is tested:

- `published`: from `--score_models` or `--aging_clocks`, the weighted sum of the proteins as in the publication. These scores are tested with your models. `<analysis>_scored_sets.tsv` says where the scaling comes from, and how much of the weight lies on proteins that are mostly below the LOD.
- `chosen_before`: from `--score_sets`. These scores are tested with your models.
- `found_in_this_data`: the representative sets of the [gene set tests](#enrichment), up to 20. They are only shown. A test of them would use the same data twice and would always look good.

## Interpretation and report

<details markdown="1">
<summary>Output files</summary>

- `report/study_report.html`: the results of all models in one file, with plots and sentences. It opens without internet
- `interpretation/`
  - `<analysis>_<model>_graded.tsv`: the result table with `evidence`, `reasons` and `sentence`
  - `<analysis>_<model>_summary.md` and `_summary.json`: the answer to the question of the model in sentences
  - `model_comparison.tsv`: how similar the results of the models are
  - `trait_links.tsv`: how closely the traits of the models are related
  - `binding_pairs.tsv`: proteins that bind each other, with the effects of both
  - `disease_profiles.tsv`, `disease_specificity.tsv`: comparison with published diseases, only with `--disease_atlas` or `--disease_profiles`
  - `disease_atlas.tsv`: the published effects of the measured proteins in 49 diseases, only with `--disease_atlas`
  - `platform_agreement.tsv`: how well different products agree, only if they measured the same people

</details>

**Start with `study_report.html`.** It has the answer to each question, warnings about the design, plots, the significant proteins and what they have in common.

Every significant protein gets a grade. The rules are fixed and are in [`assets/evidence_rules.yml`](../assets/evidence_rules.yml). The grade never changes a P value.

| Grade | Meaning                | Rule                                                                                                                                                                                                                                                            |
| ----- | ---------------------- | --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| **A** | Strong                 | Passed all checks, and found again in an independent study (`--replication`): same direction and P < 0.05                                                                                                                                                       |
| **B** | Good                   | Passed all checks                                                                                                                                                                                                                                               |
| **C** | Limited                | One weakness: a failed check, more than 25% of values below the LOD, an effect smaller than the error of one measurement, a quality finding, poor bridging, datasets that disagree, no repeated tests, or measured in the independent study but not found again |
| **D** | Do not interpret alone | More than 50% of values below the LOD, a change of direction in a check, two failed checks, or groups that cannot be told apart from the plates or datasets                                                                                                     |

Without `--replication`, B is the best grade.

With `--replication`, the result table has three more columns: `replication_effect`, `replication_p` and `replicated`.

| `replicated`         | Meaning                                                                              |
| -------------------- | ------------------------------------------------------------------------------------ |
| `yes`                | Same direction and P < 0.05 in the independent study                                 |
| `same_direction`     | Same direction, but P is 0.05 or more. The independent study may simply be too small |
| `opposite_direction` | The other direction                                                                  |
| `not_measured`       | The independent study has no result for this protein                                 |

### What is known about the proteins?

Three more files are in `interpretation/`:

- `protein_context.tsv`: one row for each measured protein
- `protein_links.tsv`: pairs of measured proteins that bind to each other or are parts of one complex, with a STRING score of 700 or more (of 1000), or that are a signal and its receptor in CellPhoneDB
- `protein_context_sources.tsv`: version, licence and checksum of the sources

| Column                   | Description                                                                                                                                                                                                 |
| ------------------------ | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `name`, `function`       | Full name, and the start of the description in STRING                                                                                                                                                       |
| `location`               | `released into the blood`, `released from cells`, `in the membrane of cells` or `inside cells`. A protein from inside cells in plasma can be a sign of damaged cells                                        |
| `tissues`, `blood_cells` | Up to three tissues and blood cells with clearly higher gene activity than the others, the highest first ([Human Protein Atlas](https://www.proteinatlas.org)). Empty if the activity is similar everywhere |
| `drug_target`            | `yes` if an approved drug acts on the protein                                                                                                                                                               |
| `linked_to`              | Up to five measured proteins that bind to it or are in the same complex, the most reliable first                                                                                                            |
| `drugs`                  | Up to three drugs that act on the protein, with their stage: `approved`, `before approval`, or `phase 1` to `phase 3` ([Open Targets](https://platform.opentargets.org)). Only with `--drug_information`    |
| `drug_stage`             | Stage of the most advanced drug                                                                                                                                                                             |
| `drug_diseases`          | Up to five diseases that the drugs in `drugs` were tested for. A test does not mean that the drug works                                                                                                     |

This describes proteins in healthy people. It does not say where a difference in your study comes from.

`approved` means that a drug was approved for any disease. An approval can have been withdrawn later. Open Targets reads some of the links between a drug and a protein from texts by software, so check a link before you use it.

`binding_pairs.tsv` puts pairs from `protein_links.tsv` side by side, for example a signal and its receptor, if at least one of the two is significant. `pattern` is `same direction`, `opposite direction` or `only one is significant`. `signal` and `receptor` say which of the two sends and which one receives ([CellPhoneDB](https://doi.org/10.1038/s41596-024-01137-1)). `blocks_receptor` is `yes` if the signal stops the receptor, for example IL1RN. A receptor in plasma is mostly a part that was cut off from the cells. It can catch its signal, so a higher receptor does not mean a stronger effect on the cells. This is a description without a P value. Methods that calculate a communication between cells were made for the RNA of single cells and are not used here.

### Is the result specific for this disease?

With `--disease_atlas` or `--disease_profiles`, two more tables are written:

- `disease_profiles.tsv`: for every comparison and published disease the number of shared proteins (at least 10), the rank correlation of the effects, and how many significant proteins have the same direction
- `disease_specificity.tsv`: for every significant protein the number of diseases that measured it (`profiles_with_protein`) in which it changed with an FDR below 0.05 (`profiles_changed`), and in which it changed in the same direction as here (`profiles_same_direction`). `changed_in` names up to ten of the last ones

| `specificity`      | Meaning                                                                                                     |
| ------------------ | ----------------------------------------------------------------------------------------------------------- |
| `general`          | Changed in the same direction in at least half of the diseases. It is a sign of illness, not of one disease |
| `in some diseases` | Changed in the same direction in less than half                                                             |
| `in no profile`    | Not changed in this direction in any of them                                                                |
| `too few profiles` | Fewer than 5 diseases measured it                                                                           |

A high correlation does not mean that the people of your study have that disease. Published diseases that were compared with the same healthy people look more similar than they are.

All diseases of the Human Disease Blood Atlas were compared with the same healthy people. Patients and healthy people often came from different places, so a part of the differences can come from the handling of the samples. This makes more proteins look `general`.

### Are the results separate findings?

Two tables help to answer this. They are also in the study report.

- `trait_links.tsv` shows how closely the traits and covariates of the models are related, from 0 (not at all) to 1 (one can be calculated from the other). With `related` = `yes` (0.5 or more), a protein that is linked to one trait is probably linked to the other as well. Each person counts once.
- `platform_agreement.tsv` compares datasets of different products or platforms that measured the same people (10 or more, matched by `subject_id` and `timepoint`). Each pair of assays of one protein has the rank correlation of its values. An assay that is in both datasets is compared with itself only. A correlation of 0.6 or more is `high`, 0.3 or more `medium`, and otherwise `low`. The values are never joined. Two versions of SomaScan are compared as well, because they cannot be bridged. A result that is seen on both platforms is well supported, but it is not a replication, because the people are the same.
- `model_comparison.tsv` compares every two comparisons of the run: how many proteins are significant in both, how many of the significant ones have the same direction, and the rank correlation of all effects. A protein with several assays counts once, with the assay that has the fewest values below the LOD.

If two models use the same people, similar effects are expected, also without any biology. This is not a confirmation. Only an independent study is.

## Further columns of the tables

These columns are in many tables:

| Column                                                                                           | Meaning                                                                                                                                                                       |
| ------------------------------------------------------------------------------------------------ | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `analysis`, `model`, `contrast`                                                                  | Dataset or joined datasets, name of your model, and the comparison                                                                                                            |
| `gene`, `protein`, `uniprot`                                                                     | Name of the gene, name of the protein and its UniProt ID                                                                                                                      |
| `chromosome`, `start`, `end`, `position`                                                         | Place in the genome                                                                                                                                                           |
| `data`                                                                                           | Name of the other data, from the table of `--omics`                                                                                                                           |
| `outcome`, `profile`                                                                             | Name of the outcome of a genetic study, and of a published disease                                                                                                            |
| `collection`, `set`, `version`, `licence`                                                        | Collection of gene sets, name of the set, version and licence of the source                                                                                                   |
| `datasets`, `people`, `pairs`, `genes`, `features`, `proteins`, `sets`, `scores`, `members`, `n` | How many of them were used. `n` is the number of people with genotypes. In `_modules.tsv` and `_panels.tsv`, `proteins` is a number, and in `_group_sets.tsv` a list of names |
| `reference`                                                                                      | The dataset or group that the others are compared with                                                                                                                        |

These columns are not explained in the sections above:

| Column                                                                                  | In which tables                                        | Meaning                                                                                                                                       |
| --------------------------------------------------------------------------------------- | ------------------------------------------------------ | --------------------------------------------------------------------------------------------------------------------------------------------- |
| `se`, `statistic`, `df`                                                                 | All results of models                                  | Standard error, test statistic and degrees of freedom. `df` is `Inf` for Cox models                                                           |
| `samples_<group>`, `mean_<group>`, `percent_below_lod_<group>`                          | All results of models                                  | Number of samples, mean, and share of samples below the LOD in this group                                                                     |
| `events`                                                                                | All results of models                                  | For Cox models: people who had the event                                                                                                      |
| `technical_sd`                                                                          | `_results.tsv`, `_graded.tsv`                          | Standard deviation of repeated measurements of the same control                                                                               |
| `heterogeneity_p`                                                                       | Joined datasets                                        | A small value means that the datasets disagree                                                                                                |
| `effect_by_dataset`                                                                     | Joined datasets                                        | The effect in each dataset                                                                                                                    |
| `tested`, `up`, `down`, `smallest_p`                                                    | `_context.tsv`                                         | Number of tested proteins, of significant ones with a higher and a lower value, and the smallest P value                                      |
| `detectable_effect`                                                                     | `_context.tsv`                                         | A typical protein with a difference of this size is found in 80% of such studies. Smaller differences are often missed                        |
| `share_with_effect`                                                                     | `_context.tsv`                                         | Estimated share of proteins with any difference, also with very small ones                                                                    |
| `smallest_rank_p`                                                                       | `_context.tsv`                                         | The smallest P value that a test of ranks can give with so few samples                                                                        |
| `inflation`, `p_values`                                                                 | `_context.tsv`                                         | How much smaller the P values are than expected without any difference (1 is as expected), and what this means                                |
| `bridge_samples`, `recommended`                                                         | `_bridge_plan.tsv`                                     | Number of shared samples, and the number that the vendor recommends                                                                           |
| `sample_id_reference`                                                                   | `_bridges.tsv`                                         | ID of the same sample in the reference dataset                                                                                                |
| `Dataset`, `Bridge samples`, `Recommended`, `Poorly bridged`, `Correlation`, `Note`     | `_bridge_summary.tsv`                                  | One row for each joined dataset. `Correlation` is the typical one between the shared samples                                                  |
| `Difference before`, `Difference in new samples`                                        | `_bridge_summary.tsv`                                  | Typical difference before bridging, and after it in shared samples that were not used for the calculation                                     |
| `Variance by dataset before`, `Variance by dataset after`                               | `_bridge_summary.tsv`                                  | Share of all differences in percent that the dataset explains                                                                                 |
| `difference_after`, `plate_percent_after`                                               | `_plate_effects.tsv`                                   | The same as `difference` and `plate_percent`, after normalisation. Empty without normalisation                                                |
| `PC1`, `percent_PC1`                                                                    | `_pca.tsv`, `_bridge_components.tsv`                   | Position of the sample in the first main direction, and the share of all differences that it explains                                         |
| `all_assays`, `nearest_percent_of_variance`                                             | `_pca_stability.tsv`                                   | Number of all assays, and the share of the differences that the most similar direction explains with them                                     |
| `loss_low`, `loss_high`                                                                 | `_panels.tsv`                                          | 95% interval of `loss`                                                                                                                        |
| `net_benefit`                                                                           | `_decisions.tsv`                                       | Share of people who are treated rightly, minus a penalty for those who are treated without need                                               |
| `fold`                                                                                  | `_people.tsv`                                          | `cross-validation`, or `kept back` for people of a dataset that was only used for the test                                                    |
| `predicted_by_clinical`, `predicted_by_proteins`, `predicted_by_both`                   | `_people.tsv`                                          | With two groups the predicted probability, otherwise the predicted value                                                                      |
| `term`                                                                                  | `_final.tsv`                                           | Protein or variable of the model. `start value` is added for everybody                                                                        |
| `coefficient`, `sd`, `predicts`                                                         | Models for `--score_models`                            | Weight, the standard deviation by which a value is divided, and what the score predicts                                                       |
| `scored`, `percent_weight_below_lod`                                                    | `_scored_sets.tsv`                                     | `yes` or the reason why not. Share of the weight that belongs to proteins with most values below the LOD                                      |
| `title`, `weights_from`                                                                 | `aging_clocks_sources.tsv`                             | Name of the clock, and if its weights came from the container or were downloaded                                                              |
| `percent_measured`                                                                      | `_gene_sets.tsv`                                       | Share of the gene set that the product measures                                                                                               |
| `gene_set`, `proteins_in_set`, `proteins_in_group`, `set_measured`, `proteins_compared` | `_group_sets.tsv`                                      | Name of the set, its proteins in the group, all proteins of the group, all measured proteins of the set, and all proteins that were compared  |
| `module`, `top_proteins`, `red_cell_p`                                                  | `_modules.tsv`, `_members.tsv`                         | Name of the group, its five most typical proteins, and the P value of `red_cell_correlation`. In `_module_scores.tsv`, each group is a column |
| `feature`                                                                               | `_omics_pairs.tsv`                                     | Name of the gene in the other data                                                                                                            |
| `in_all`                                                                                | `_omics_people.tsv`                                    | Samples that have all kinds of data                                                                                                           |
| `best_match`, `agreement_with_best`                                                     | `_omics_swaps.tsv`                                     | The sample whose proteins fit best to this RNA, and how well                                                                                  |
| `pattern_1`                                                                             | `_patterns.tsv`                                        | Value of the sample for this pattern                                                                                                          |
| `variable`                                                                              | `_pattern_traits.tsv`                                  | Technical variable or trait that is compared with the pattern                                                                                 |
| `protein_effect`, `protein_fdr`, `rna_effect`, `rna_fdr`                                | `_joint_genes.tsv`                                     | Result of the protein, and of the RNA of the same gene                                                                                        |
| `protein_p`, `protein_direction`, `protein_measured`, and the same with `rna`           | `_joint_sets.tsv`                                      | Result of the gene set with one kind of data, and its number of measured genes                                                                |
| `p_joint`, `fdr_joint`                                                                  | `_joint_sets.tsv`                                      | Joint P value, and after correction for the number of gene sets                                                                               |
| `carried_by_proteins`, `carried_by_rna`                                                 | `_joint_sets.tsv`                                      | The genes that contribute most                                                                                                                |
| `exposure_to_protein_p`, `protein_to_outcome_p`                                         | `_mediation.tsv`                                       | P values of the two relations                                                                                                                 |
| `indirect_low`, `indirect_high`, `total_low`, `total_high`                              | `_mediation.tsv`                                       | 95% intervals of `indirect_effect` and `total_effect`                                                                                         |
| `variants_tested`, `cis_variants`                                                       | `_pqtl_proteins.tsv`                                   | Number of variants in the whole genome and near the gene                                                                                      |
| `cis_best`, `cis_p`, `cis_fdr`                                                          | `_pqtl_proteins.tsv`                                   | Best variant near the gene, its P value after correction for the variants there, and after correction for the proteins                        |
| `other_allele`, `frequency`                                                             | `_pqtl_regions.tsv`                                    | The allele that `effect_allele` is compared with, and the frequency of `effect_allele`                                                        |
| `lead`, `purity`, `consequence`                                                         | `_causal_variants.tsv`                                 | Best variant of the region, smallest correlation between two variants of the signal, and what the variant does to the gene                    |
| `fits_genotypes_of`                                                                     | `_pqtl_swaps.tsv`                                      | The person whose genotypes fit best to these proteins                                                                                         |
| `protein_study`, `best_variant`, `region_variants`                                      | `_genetics.tsv`                                        | Name of the study of the proteins, its strongest variant, and the number of variants of the region that both files have                       |
| `variants_disagree_p`                                                                   | `_genetics.tsv`                                        | With several variants: a small value means that they give different results                                                                   |
| `observed_effect`, `observed_fdr`, `observed_direction`, `observed_grade`               | `_genetics.tsv`, `causal_evidence.tsv`                 | Result of your model                                                                                                                          |
| `genetic_support`, `genetic_effect`, `genetic_low`, `genetic_high`, `genetic_fdr`       | `causal_evidence.tsv`                                  | `support`, `effect` with its interval, and `fdr` of the genetics                                                                              |
| `cannot_be_tested`, `state`                                                             | `causal_evidence.tsv`, `causal_assumptions.tsv`        | Number of assumptions that cannot be tested, and the result for one assumption                                                                |
| `analysis_1`, `model_1`, `contrast_1`, `significant_1`, and the same with `2`           | `model_comparison.tsv`                                 | The two comparisons, and how many proteins are significant in each                                                                            |
| `tested_in_both`, `significant_in_both`                                                 | `model_comparison.tsv`                                 | Number of proteins in both                                                                                                                    |
| `same_direction_percent`, `correlation_of_effects`, `shared_proteins`                   | `model_comparison.tsv`, `disease_profiles.tsv`         | Share of the significant proteins with the same direction, rank correlation of all effects, and proteins that both measured                   |
| `protein_1`, `effect_1`, `fdr_1`, and the same with `2`                                 | `protein_links.tsv`, `binding_pairs.tsv`               | The two proteins and their results                                                                                                            |
| `trait_1`, `trait_2`                                                                    | `trait_links.tsv`                                      | The two traits or covariates                                                                                                                  |
| `dataset_1`, `feature_id_1`, and the same with `2`                                      | `platform_agreement.tsv`                               | The two datasets and their assays                                                                                                             |
| `tissue_specificity`                                                                    | `protein_context.tsv`                                  | Category of the Human Protein Atlas, for example `Tissue enriched`                                                                            |
| `check`, `action`                                                                       | `_design.tsv`, `_findings.tsv`                         | Name of the check, and what you can do                                                                                                        |
| `flagged`                                                                               | `_identity_checks.tsv`                                 | Number of samples with a finding                                                                                                              |
| `choice`                                                                                | `_vendor_default.tsv`                                  | The settings that were used: this run, or the default of the vendor package                                                                   |
| `Reference`, `Kind`, `Assays`                                                           | `_bridge_summary.tsv`                                  | Reference dataset, same or different products, and number of assays in both                                                                   |
| `connected`                                                                             | `_bridge_plan.tsv`                                     | `yes` if there are enough shared samples to join this dataset                                                                                 |
| `stage`                                                                                 | `_bridge_components.tsv`                               | `before` or `after` the bridging                                                                                                              |
| `component`                                                                             | `_pca_traits.tsv`, `_pca_stability.tsv`                | Main direction, `PC1` is the largest                                                                                                          |
| `mean`                                                                                  | `_noise.tsv`, models for `--score_models`              | Mean of the protein                                                                                                                           |
| `uses`, `measure`                                                                       | `_performance.tsv` and other tables of a prediction    | What the prediction uses, and the name of the number in `value`                                                                               |
| `threshold`                                                                             | `_decisions.tsv`                                       | Probability from which a person would be treated                                                                                              |
| `predicted`, `observed`                                                                 | `_calibration.tsv`                                     | Mean prediction of the people in this group, and what happened to them                                                                        |
| `order`                                                                                 | `_small_panel.tsv`                                     | The first protein is chosen first                                                                                                             |
| `weight`                                                                                | `_final.tsv`, `_proteins.tsv`, `_pattern_features.tsv` | Weight of the protein or feature                                                                                                              |
| `intercept`                                                                             | Models for `--score_models`                            | Value that is added for everybody                                                                                                             |
| `score`                                                                                 | `_scores.tsv`, `binding_pairs.tsv`                     | Value of the score, and in the pairs the score of STRING (at most 1,000)                                                                      |
| `scaling`                                                                               | `_scored_sets.tsv`                                     | How the values were made comparable with those of the publication                                                                             |
| `clock`                                                                                 | `aging_clocks_sources.tsv`                             | Name of the aging clock in the pipeline                                                                                                       |
| `agreement`                                                                             | `_joint_genes.tsv`                                     | `same direction`, `opposite direction`, `protein only`, `RNA only` or `neither`                                                               |
| `signature`, `cytokine`, `responses`                                                    | `multiomics/activity/`                                 | Name of the published response, measured cytokine, and number of responses that it is compared with                                           |
| `from`                                                                                  | `activity_sources.tsv`                                 | `container` or `download`                                                                                                                     |
| `probability`                                                                           | `_causal_variants.tsv`                                 | Probability that this variant is the reason                                                                                                   |
| `assumption`                                                                            | `causal_assumptions.tsv`                               | What has to be true                                                                                                                           |
| `address`, `url`, `sha256`, `signatures`                                                | Tables of sources                                      | Where a file came from, its checksum, and the number of signatures in it                                                                      |

## MultiQC

<details markdown="1">
<summary>Output files</summary>

- `multiqc/`
  - `multiqc_report.html`: the report, opens in a web browser
  - `multiqc_data/`: the tables of the report as text files
  - `multiqc_plots/`: images of the report

</details>

The first table has one row for each sample. These parts help to find technical problems:

- **Status of the laboratory for each block**: many failed samples in one block point to a problem with this block. Failed blocks spread over many samples are normal in small numbers.
- **Plate layout**: each field is a well, and its number says how far the sample lies above or below the others. A row, a column or a corner of one colour is a sign of a problem with the pipetting or the temperature. Single strong fields can be people who really differ. The picture needs the column `WellID` in the export. With more than 24 plates, only those with the largest differences are shown.

## Pipeline information

<details markdown="1">
<summary>Output files</summary>

- `pipeline_info/`
  - Reports generated by Nextflow: `execution_report.html`, `execution_timeline.html`, `execution_trace.txt` and `pipeline_dag.dot`/`pipeline_dag.svg`.
  - Versions of all tools: `affinityproteomics_software_mqc_versions.yml`.
  - `pipeline_report.html` and `pipeline_report.txt`, only when `--email` or `--email_on_fail` is used.
  - Parameters used by the pipeline run: `params.json`.

</details>

[Nextflow](https://docs.seqera.io/platform-cloud/reports/overview) provides excellent functionality for generating various reports relevant to the running and execution of the pipeline. This will allow you to troubleshoot errors with the running of the pipeline, and also provide you with other information such as launch commands, run times and resource usage.
