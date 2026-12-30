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

**affinityproteomics** is a Nextflow pipeline for the analysis of protein measurements from affinity assays. It reads the NPX exports of Olink projects (Target 48, Target 96, Flex, Focus, Explore 384 to 3072, Explore HT and Reveal). It also reads files of SomaScan and NULISA, and peptide tables of mass spectrometry.

- **Input:** the export of the laboratory. For the statistical analysis also a table that describes the samples, and the questions of the study as a list of models.
- **Output:** a quality report with all findings and advice, the values in one format, and a study report with the results of each model, their uncertainty and an evidence grade.

> **Status:** release v0.1.5. Options and tables can change before v1.0.0. The genetic analyses have not been tested on a real study, and two statistical checks do not keep their limit, see [Validation](docs/validation.md).

Each station on the map is a tool or a data resource, and each line is one kind of input. Sections 1 to 3 and the quality report are the main analysis of Olink data. All other sections are optional, see [What runs, and what is optional](docs/usage.md#what-runs-and-what-is-optional).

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

## Pipeline summary

The numbers are those of the map.

1. **Read and check.** The format and the product of each file are recognised, and all values are brought into one table ([OlinkAnalyze](https://cran.r-project.org/package=OlinkAnalyze), pandas, PyArrow). Mass spectrometry peptides are summarised to proteins with [limpa](https://bioconductor.org/packages/limpa). Fixed rules look for problems such as duplicated samples, changed IDs and mixed normalisations.
2. **Quality control.** Limit of detection, precision of each assay, unusual samples, and samples that do not fit the reported sex or the other samples of the same person.
3. **Normalise and explore.** Differences between plates, bridging of datasets with shared samples (OlinkAnalyze or BAMBOO), principal components, and the share of the variance that each trait explains ([variancePartition](https://doi.org/10.1186/s12859-016-1323-z)).
4. **Association.** Linear models ([limma](https://doi.org/10.1093/nar/gkv007)), mixed models for repeated samples ([dream](https://doi.org/10.1093/bioinformatics/btaa687), lmerTest), Cox models (survival) and meta-analysis ([metafor](https://doi.org/10.18637/jss.v036.i03)). Significant results are tested again under other conditions, for example with values below the limit of detection treated as censored.
5. **Enrichment.** Gene set tests with the measured proteins as background ([cameraPR](https://doi.org/10.1093/nar/gks461)). Sets come from MSigDB, Reactome, the Human Protein Atlas and others.
6. **Genetics.** Protein quantitative trait loci from genotypes ([PLINK 2](https://www.cog-genomics.org/plink/2.0/), [regenie](https://doi.org/10.1038/s41588-021-00870-7), [susieR](https://doi.org/10.1111/rssb.12388)). Mendelian randomisation and colocalisation from summary statistics ([coloc](https://doi.org/10.1371/journal.pgen.1004383)).
7. **Other omics data.** RNA, methylation or metabolites of the same people: shared patterns ([MOFA2](https://doi.org/10.1186/s13059-020-02015-1)), separation of groups ([DIABLO](https://doi.org/10.1093/bioinformatics/bty1054)), and activity of cytokines, pathways and transcription factors from RNA ([decoupleR](https://doi.org/10.1093/bioadv/vbac016)).
8. **Networks, scores and prediction.** Groups of correlated proteins ([WGCNA](https://doi.org/10.1186/1471-2105-9-559)), published scores and aging clocks, known functions and interactions of the proteins, mediation, and prediction with cross-validation ([glmnet](https://doi.org/10.18637/jss.v033.i01), [ranger](https://doi.org/10.18637/jss.v077.i01)).
9. **Report.** A study report (Quarto) that answers each question in sentences, and a quality report ([MultiQC](https://multiqc.info/)). Drafts for the TRIPOD+AI and STROBE-MR checklists, and for the sample table of [PRIDE](https://www.ebi.ac.uk/pride/), can be written as well.

No measurement is deleted. Values that are left out of the analysis are marked with the reason. NPX values are only shifted by bridging or, on request, by intensity normalisation, and the shift of each value is saved.

## Quick start

You need [Nextflow](https://www.nextflow.io/docs/latest/install.html) 26.04.2 or later and [Docker](https://docs.docker.com/engine/install/).

Test the pipeline with a complete study. Its files are downloaded automatically (3.5 MB):

```bash
nextflow run bhagesh-h/affinityproteomics -r v0.1.5 -profile test,docker --outdir results
```

The study has real data of 183 COVID-19 patients (Olink Explore 1536, RNA and SomaScan, [CC BY 4.0](https://doi.org/10.17632/nf853r8xsj.2)), and simulated genotypes and genetic studies, see [its description](tests/data/study/README.md). It uses all steps for Olink data. Afterwards, open `results/report/study_report.html`. For a short test without models, use `-profile test_small,docker`.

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
nextflow run bhagesh-h/affinityproteomics -r v0.1.5 \
   -profile docker \
   --input samplesheet.csv \
   --samples samples.csv \
   --check_only \
   --outdir results
```

The findings are in `results/multiqc/multiqc_report.html`. Once they are solved, describe the questions as models:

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
nextflow run bhagesh-h/affinityproteomics -r v0.1.5 \
   -profile docker \
   --input samplesheet.csv \
   --samples samples.csv \
   --models models.yml \
   --outdir results
```

The results are in `results/report/study_report.html`. [How to read the results](docs/interpretation.md) explains them. The traits of a model are columns of the sample table. Without `--samples`, the pipeline writes a template of this table for you.

> [!WARNING]
> Please provide pipeline parameters via the CLI or Nextflow `-params-file` option. Custom config files including those provided by the `-c` Nextflow option can be used to provide any configuration _**except for parameters**_; see [docs](https://nf-co.re/docs/running/run-pipelines#using-parameter-files).

## Documentation

All pages are also on the [documentation website](https://bhagesh-h.github.io/affinityproteomics/).

- [Usage](docs/usage.md): how to export the files, the samplesheet, the sample table, the models and all options
- [Output](docs/output.md): every result file, every column and every check
- [How to read the results](docs/interpretation.md): the study report in reading order, the grades, and common mistakes
- [Troubleshooting](docs/troubleshooting.md): messages, their reasons, and what to do
- [Choices and their reasons](docs/decisions.md): why the defaults are as they are
- [Validation](docs/validation.md): how often the results are right in simulated studies and public data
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
