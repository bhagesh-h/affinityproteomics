# bhagesh-h/affinityproteomics

[![GitHub Actions CI Status](https://github.com/bhagesh-h/affinityproteomics/actions/workflows/nf-test.yml/badge.svg)](https://github.com/bhagesh-h/affinityproteomics/actions/workflows/nf-test.yml)
[![GitHub Actions Linting Status](https://github.com/bhagesh-h/affinityproteomics/actions/workflows/linting.yml/badge.svg)](https://github.com/bhagesh-h/affinityproteomics/actions/workflows/linting.yml)
[![nf-test](https://img.shields.io/badge/unit_tests-nf--test-337ab7.svg)](https://www.nf-test.com)

[![Nextflow](https://img.shields.io/badge/version-%E2%89%A526.04.2-green?style=flat&logo=nextflow&logoColor=white&color=%230DC09D&link=https%3A%2F%2Fnextflow.io)](https://www.nextflow.io/)
[![nf-core template version](https://img.shields.io/badge/nf--core_template-4.2.2-green?style=flat&logo=nfcore&logoColor=white&color=%2324B064&link=https%3A%2F%2Fnf-co.re)](https://github.com/nf-core/tools/releases/tag/4.2.2)
[![run with docker](https://img.shields.io/badge/run%20with-docker-0db7ed?labelColor=000000&logo=docker)](https://www.docker.com/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

Documentation website: [bhagesh-h.github.io/affinityproteomics](https://bhagesh-h.github.io/affinityproteomics/)

## Introduction

**affinityproteomics** is a Nextflow pipeline for protein measurements from affinity assays. It starts from the NPX files of an Olink project (Target 48, Target 96, Flex, Focus, Explore 384 to 3072, Explore HT and Reveal). It also reads files of SomaScan and NULISA, and peptide tables of mass spectrometry.

- **What you need:** the NPX export that the laboratory sends you. For the analysis also a table that describes your samples, and your questions as a list of models.
- **How that file is made:** with the vendor software, usually by the laboratory. After the export no licensed software is needed.
- **What you get:** a list of everything that could disturb the analysis, with advice for each finding, the values in one common format, and a study report that answers your questions in sentences and says how far each result can be trusted.

> **Status:** v0.1.4. Do not use v0.1.0, it could overwrite your own files. In all versions up to v0.1.4 the 95% intervals of the predictions are too narrow. Both are explained in the [changelog](CHANGELOG.md). Options and tables can still change before v1.0.0. All steps below work and are tested with made-up studies and public data. The genetic steps have not been checked on a real study yet, see [Validation](docs/validation.md).

Each station on the map is a tool or a data resource. A line shows the way of one kind of input. Sections 1 to 3 and the quality report are the main analysis of Olink data. All other sections are optional, see [What runs, and what is optional](docs/usage.md#what-runs-and-what-is-optional).

| Line                                     | What it means                                                                                                                                                                                                                                 |
| ---------------------------------------- | --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| Olink, one dataset                       | One or more export files of one product and one sample material                                                                                                                                                                               |
| Olink, datasets without shared samples   | Each dataset is analysed on its own. With `strategy: meta` in a model, metafor combines the results                                                                                                                                           |
| Olink, datasets joined by shared samples | The same people were measured at the same time point in both datasets. OlinkAnalyze uses these bridge samples to put the values on one scale, and the datasets are analysed as one. Also possible between Explore 3072, Explore HT and Reveal |
| SomaScan, NULISA or mass spectrometry    | One dataset. OlinkAnalyze only knows Olink data, so its steps are left out. limpa is only for mass spectrometry. Of the published aging clocks, PAC is only for Olink, and OrganAge has clocks for Olink and for SomaScan                     |

![affinityproteomics workflow](docs/images/metro_map.svg)

The file icons are the files that you give and the files that you get:

| File                          | What it is                                                                       | Option        |
| ----------------------------- | -------------------------------------------------------------------------------- | ------------- |
| Protein data                  | Exports of the measured proteins                                                 | `--input`     |
| Sample table                  | One row for each sample, with the traits of the person                           | `--samples`   |
| Your models                   | The questions that you ask                                                       | `--models`    |
| Genotypes                     | Optional. Genotypes of the people in your study as VCF, BCF, BGEN or PLINK files | `--genotypes` |
| RNA, methylation, metabolites | Optional. Tables with other data of the same people                              | `--omics`     |
| Check results                 | Result: findings in the files, with advice                                       |               |
| Normalised data               | Result: all values as one R object                                               |               |
| Model results                 | Result: one table for each model                                                 |               |
| Study report, Quality report  | Result: the answers to your questions, and the quality of the data               |               |

## What works today

1. **Start-up checks.** The samplesheet, the sample table and the models are checked against their schemas and against each other before any task starts. All problems of a table are reported together.
2. **Inspect.** The build of each file is recognised: CSV, TXT, Parquet, Excel, zip or gz, the separator, the decimal sign, and long or wide layout. Files with Ct values are refused.
3. **Harmonise.** Every export gets the same columns. Peptides of mass spectrometry become one value for each protein with limpa, which takes missing peptides into account. IDs are read as text, so leading zeros stay. Every change is written to a log.
4. **Check.** Fixed rules look for duplicated samples, damaged IDs, missing panels, mixed normalisations and more. The `check_npx()` function of [OlinkAnalyze](https://cran.r-project.org/package=OlinkAnalyze) gives a second opinion.
5. **Limit of detection.** It comes from the negative controls, from a fixed LOD file of the vendor or from the export. Every value is marked as above or below it, and every assay gets the share of samples below it.
6. **Assay quality.** Every assay gets its precision from repeated controls, the warnings of the laboratory, and the agreement with other assays of the same protein.
7. **Sample quality.** Samples are compared by the spread, the median and the principal components of their values, and by internal controls. Unusual samples are listed with the reason.
8. **Sample identity.** Samples that do not fit the reported sex or the other samples of the same person are listed, and samples with proteins of broken red blood cells.
9. **Quality control summary.** Every sample and every assay gets one result with the reasons. You choose what is left out. A table shows how many samples, assays and values are left after each rule, next to the default of the vendor package.
10. **Plates.** The plates of a dataset are compared, and the traits of your models are tested for an uneven spread over them. Intensity normalisation is possible, but only if the samples were randomised.
11. **Bridging.** Datasets that share samples are put on one scale. The result is tested with shared samples that were not used for the calculation. Datasets without shared samples are never merged.
12. **Explore.** The main directions in which samples differ are compared with the plates, the datasets and your traits. All values are saved as one R object and as plain tables.
13. **Association.** Your models are fitted to every protein: groups, numbers, ordered levels, repeated measurements, subgroups and survival. Each result has its direction in words, its size and its uncertainty. It is tested again with values below the limit of detection treated as unknown, with ranks, and without influential samples and single plates.
14. **Prediction.** If you ask for it in a model, the pipeline tests how well the proteins predict the trait, and whether they add something to variables such as age and sex. Everybody is predicted by a model that was made without them. It also shows how few proteins would be enough, and if a random forest would be better. For your publication, it writes a draft of the [TRIPOD+AI](https://www.tripod-statement.org/) checklist.
15. **Mediation.** If you ask for it in a model, the pipeline looks for proteins that could lie between an exposure and an outcome, for example between body mass index and diabetes. It says how strong an unknown common cause must be to explain the result.
16. **Genotypes.** If the people were genotyped, the pipeline finds variants that raise or lower a protein, near its gene and far away. It names the variants that could be the reason, warns if a variant changes the protein itself, and finds samples whose proteins fit the genotypes of somebody else. With the variants of a published study, it shows which are found again and which regions are new.
17. **Genetic support.** Summary statistics of a genetic study of proteins and one of an outcome show if a protein could be a cause and not only a companion. The genotypes of your own study can be the study of the proteins. The pipeline also tests if both studies share the same variant. With genotypes of similar people, for example of the 1000 Genomes Project, it can use several variants of a region. One table puts all evidence for a cause side by side, with results that disagree first, and with the assumptions that cannot be tested.
18. **Other data.** RNA, methylation or metabolites of the same people can be connected with the proteins. The pipeline compares values of the same gene, finds swapped samples and patterns that all data share, tests the RNA with the same models and gene sets as the proteins, and tests whether all data together separate two groups better than the best single one.
19. **Protein groups.** Proteins that rise and fall together are found without looking at your traits. Each group is tested like a protein, which gives a few tests instead of thousands.
20. **Gene sets.** Hallmark and Reactome sets, and the proteins of single tissues and blood cells, are tested with the measured proteins as background. Pathways, Gene Ontology and protein complexes can be added. Similar sets are shown as one group, with the proteins that carry the signal. Every sample gets one score per set. Published scores and aging clocks of your platform can be calculated as well.
21. **Study report.** One HTML file answers the question of each model in sentences. Every significant protein has an evidence grade with the reasons. You can compare with the results of an independent study. For the most significant proteins it says what they do and where in the body they are usually found. Proteins that bind each other are shown side by side. With published effects of diseases, it shows which proteins are only a general sign of illness. Those of 49 diseases can be downloaded automatically (`--disease_atlas`).
22. **Quality report.** [MultiQC](https://multiqc.info/) shows the content of each dataset, all findings with advice, the detectability and the quality of assays and samples.
23. **Submission.** If you want to publish your data in [PRIDE](https://www.ebi.ac.uk/pride/), the pipeline writes a draft of the sample table (`--sdrf`).

No value is deleted, and by default no value is changed. Values that should not be used are marked with the reason. Errors stop the run after the check tables are written.

## Quick start

You need [Nextflow](https://www.nextflow.io/docs/latest/install.html) 26.04.2 or later and [Docker](https://docs.docker.com/engine/install/).

Test the pipeline with a complete study. Its files are downloaded automatically (3.5 MB):

```bash
nextflow run bhagesh-h/affinityproteomics -r v0.1.4 -profile test,docker --outdir results
```

The study has real data of 183 COVID-19 patients (Olink Explore 1536, RNA and SomaScan, [CC BY 4.0](https://doi.org/10.17632/nf853r8xsj.2)), and made-up genotypes and genetic studies, see [its description](tests/data/study/README.md). It uses all steps for Olink data. Afterwards, open `results/report/study_report.html`. For a short test without models, use `-profile test_small,docker`.

## Use it on your data

Write a samplesheet with one row per NPX file. Files of one project share a `dataset` name:

```csv title="samplesheet.csv"
dataset,npx_file,product,matrix
cohort_a,cohort_a_npx.parquet,explore_ht,plasma_edta
cohort_b,cohort_b_inflammation.csv,explore3072,serum
cohort_b,cohort_b_oncology.csv,explore3072,serum
```

Run the checks first. This lists every finding and does not stop at errors:

```bash
nextflow run bhagesh-h/affinityproteomics -r v0.1.4 \
   -profile docker \
   --input samplesheet.csv \
   --samples samples.csv \
   --check_only \
   --outdir results
```

Then open `results/multiqc/multiqc_report.html`. If the findings are solved, write down your questions:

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
```

```bash
nextflow run bhagesh-h/affinityproteomics -r v0.1.4 \
   -profile docker \
   --input samplesheet.csv \
   --samples samples.csv \
   --models models.yml \
   --outdir results
```

The answers are in `results/report/study_report.html`. [How to read the results](docs/interpretation.md) explains them. The traits of a model are columns of the sample table. Without `--samples`, the pipeline writes a template of this table for you.

> [!WARNING]
> Please provide pipeline parameters via the CLI or Nextflow `-params-file` option. Custom config files including those provided by the `-c` Nextflow option can be used to provide any configuration _**except for parameters**_; see [docs](https://nf-co.re/docs/running/run-pipelines#using-parameter-files).

## Documentation

All pages are also on the [documentation website](https://bhagesh-h.github.io/affinityproteomics/).

- [Usage](docs/usage.md): how to export the files, the samplesheet, the sample table, the models and all options
- [Output](docs/output.md): every result file, every column and every check
- [How to read the results](docs/interpretation.md): the study report in reading order, the grades, and common mistakes
- [Troubleshooting](docs/troubleshooting.md): messages, their reasons, and what to do
- [Choices and their reasons](docs/decisions.md): why the defaults are as they are
- [Validation](docs/validation.md): how often the results are right, tested with made-up studies and public data
- [Licences](docs/development/licences.md) of the tools and test data

## Credits

affinityproteomics was written by [Bhagesh Hunakunti](https://orcid.org/0000-0002-5957-8005).

## Contributions and Support

If you would like to contribute to this pipeline, please see the [contributing guidelines](docs/CONTRIBUTING.md).

## Citations

An extensive list of references for the tools used by the pipeline can be found in the [`CITATIONS.md`](CITATIONS.md) file.

This pipeline uses code and infrastructure developed and maintained by the [nf-core](https://nf-co.re) community, reused here under the [MIT license](https://github.com/nf-core/tools/blob/main/LICENSE).

> **The nf-core framework for community-curated bioinformatics pipelines.**
>
> Philip Ewels, Alexander Peltzer, Sven Fillinger, Harshil Patel, Johannes Alneberg, Andreas Wilm, Maxime Ulysse Garcia, Paolo Di Tommaso & Sven Nahnsen.
>
> _Nat Biotechnol._ 2020 Feb 13. doi: [10.1038/s41587-020-0439-x](https://dx.doi.org/10.1038/s41587-020-0439-x).

## Trademarks and use

Olink and NPX are trademarks of their owner. This project is independent of the company. Olink data are for research use only, and so are the results of this pipeline.
