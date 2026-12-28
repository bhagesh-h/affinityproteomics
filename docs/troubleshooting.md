# bhagesh-h/affinityproteomics: Troubleshooting

Run with `--check_only` first. It lists every finding in `checks/<dataset>_check.tsv`, with the meaning and what to do, and does not stop at errors. With `--models` it also checks if your samples can answer the questions, see `checks/models/`.

## The file cannot be read

| Message or problem                                          | Reason                                                                      | What to do                                                                           |
| ----------------------------------------------------------- | --------------------------------------------------------------------------- | ------------------------------------------------------------------------------------ |
| `contains Ct values`                                        | The export has raw values                                                   | Export the project as NPX from the vendor software                                   |
| `has no column 'NPX', 'Quantified_value' or 'NPQ'`          | The file is not an export, or its columns were renamed                      | Export again in the long format. Do not rename columns                               |
| `the largest NPX is ... look like values on a linear scale` | Somebody changed the values back from the log2 scale                        | Use the original export                                                              |
| `values that are not numbers`                               | Text such as `> LOD` in the value column                                    | Use the original export. Values below the limit of detection should stay in the file |
| `A spreadsheet program has changed them`                    | Numbers such as `1.474.607`. The public record PAD000044 has such files     | Ask for the original export, and never save it with a spreadsheet program            |
| `have probably lost their decimal sign`                     | Single values such as `242578` instead of `2.42578`                         | Ask for the original export                                                          |
| `worksheets with measurements`                              | The Excel file has several tables, for example one for each sample material | Save each worksheet as its own file, with its own row in the samplesheet             |
| `without the line 'NPX data'`                               | Somebody deleted the first lines of a wide export                           | Use the original export                                                              |
| `does not match the checksum`                               | The ZIP file changed after the export                                       | Copy or download the file again                                                      |
| `is an old Excel file (.xls)`                               | This format is not supported                                                | Save it as `.xlsx`, or better export it as CSV or Parquet                            |
| `The ADAT file is not complete`                             | The copy of the SomaScan file was cut off                                   | Copy the file again                                                                  |

Semicolons, tabs, decimal commas, old line ends and two QC columns are recognised and need no action. What was changed is in `checks/files/<dataset>_<n>_npx_harmonise_log.tsv`.

## The samples do not match

| Finding                         | Reason                                                              | What to do                                                                                                 |
| ------------------------------- | ------------------------------------------------------------------- | ---------------------------------------------------------------------------------------------------------- |
| `ids_match_only_after_trimming` | A spreadsheet program removed the leading zeros, `0012` became `12` | Correct the sample table, or use `--id_match relaxed` if every listed pair is right                        |
| `no_shared_samples`             | The names are different, or the column `dataset` does not fit       | Start from the template `checks/<dataset>_sample_table_template.csv`, which is written without `--samples` |
| `duplicate_measurement`         | A file is listed twice, or two samples have the same ID             | Correct the samplesheet, or ask the laboratory                                                             |
| `sample_type_unknown`           | The file does not say which samples are controls                    | Rename the controls, for example to `NEG_CONTROL 1`. Otherwise they are analysed as people                 |

## A model does not run

| Message or problem                                                          | Reason                                                    | What to do                                                                                                |
| --------------------------------------------------------------------------- | --------------------------------------------------------- | --------------------------------------------------------------------------------------------------------- |
| Several samples of one person without `random`                              | Repeated samples would be counted as different people     | Add `random: [subject_id]` to the model                                                                   |
| `skipped` in the design table, `all samples of this analysis have the same` | All cases are in one dataset and all controls in another  | This cannot be repaired by statistics. Measure some samples of both groups together                       |
| Too few samples                                                             | Missing values in the trait or a covariate remove samples | Look at the design table of the model. Remove a covariate, or lower `min_n` if you accept the uncertainty |
| Too few bridge samples                                                      | Two datasets share fewer samples than `--min_bridges`     | Use `--skip_bridging`, and `strategy: meta` in the model                                                  |
| Different sample materials                                                  | Serum and plasma values are not comparable                | Use one dataset for each material                                                                         |

## A part of the results is missing

If an optional analysis stops with an error, the run goes on without it. The reading, the quality control, the normalisation, the bridging and the models always have to work. All other analyses are optional, for example the gene sets, the scores, the prediction, the genotypes and the RNA.

- The study report and the MultiQC report list what is missing, and the run ends with a warning for each.
- The reason is in the messages of the run. Solve it and start the run again with `-resume`. Everything that is finished is kept.
- Mistakes in your files and options always stop the run, because only you can correct them.
- With `--stop_on_error` the run stops at the first error of any analysis.

## The network is not available

These steps download public files with a fixed version: the gene sets, the information about the proteins and the positions of the genes for `--genotypes`. The responses of cells in their RNA and the aging clocks are in containers, and are only downloaded if you use Conda. Without a network, use:

- `--gene_sets` with your own GMT file, or `--skip_enrichment`
- `--context_annotation` with the file `protein_context.tsv` of another run, or `--skip_context`
- `--score_models` with the file `aging_clocks.tsv` of another run, instead of `--aging_clocks`. Only needed with Conda
- `--gene_positions` with your own table, if you use `--genotypes`
- `--activity_signatures` with the file `activity_signatures.tsv.gz` of another run, or `--skip_activity`, if you use `--omics` with RNA. Only needed with Conda

## The genotypes do not work

| Message or problem                                     | Reason                                                                     | What to do                                                                                      |
| ------------------------------------------------------ | -------------------------------------------------------------------------- | ----------------------------------------------------------------------------------------------- |
| `No ID of the genotypes is the subject_id of a sample` | The laboratory of the genotypes used other names                           | Give a table with both IDs with `--genotype_samples`                                            |
| `IDs belong to several people of different families`   | The file of PLINK uses the same name in several families                   | Give everybody an ID of their own                                                               |
| `At least 50 are needed`                               | Too few people have proteins, genotypes and all covariates                 | Look at the steps in the report. A covariate with many gaps removes people                      |
| No variant near any gene is found                      | Wrong `--genotype_build`, or proteins and genotypes belong to other people | Check the build first, then the table with the IDs. In 500 people, many proteins have a variant |
| The inflation is above 1.05                            | Groups of different ancestry, or a technical difference                    | Test the largest group of the same ancestry alone                                               |

## The result looks strange

- **Many proteins with 30% or more of the values below the limit of detection:** this is normal for the large panels in plasma. Look at `lod/`, and compare with a run with `-profile cohort25`.
- **No significant protein:** look at the smallest difference that could be found. A small study can miss real differences.
- **Almost every protein is significant:** look at the first principal components in the report. A technical difference between the groups, for example the time until the samples were frozen, changes many proteins at once.
- **Proteins of red blood cells at the top of the list:** look at `red_cell_proteins` in the quality control. Broken blood cells change the values of many proteins.
- **A published score or aging clock is missing:** the reason is in `gene_set_scores/<analysis>_scored_sets.tsv`. Most often it was made for another product, or the panel has too few of its proteins.
