# Licences

The pipeline code is MIT licensed. This page lists the licence of every tool and dataset it uses. Update it together with `CITATIONS.md` when a tool is added.

## Tools that run in the pipeline

| Tool                 | Licence           | Used in                                     | How it is used                                                                                   |
| -------------------- | ----------------- | ------------------------------------------- | ------------------------------------------------------------------------------------------------ |
| Nextflow             | Apache-2.0        | everything                                  | Workflow engine                                                                                  |
| nf-schema            | Apache-2.0        | start of the run                            | Plugin                                                                                           |
| Python               | PSF-2.0           | `NPX_*`                                     | Language                                                                                         |
| pandas               | BSD-3-Clause      | `NPX_*`                                     | Library                                                                                          |
| Apache Arrow         | Apache-2.0        | `NPX_*`, `OLINKANALYZE_*`                   | Library for Parquet files                                                                        |
| openpyxl             | MIT               | `NPX_*`                                     | Library for Excel files                                                                          |
| PyYAML               | MIT               | `NPX_*`                                     | Library                                                                                          |
| R                    | GPL-2.0-or-later  | `OLINKANALYZE_*`                            | Language                                                                                         |
| OlinkAnalyze         | AGPL-3.0-or-later | `OLINKANALYZE_*`                            | Unmodified package from CRAN, in its own process and container. No source code is copied from it |
| limpa                | GPL-3.0-or-later  | `NPX_MASSSPEC`                              | R package                                                                                        |
| limma                | GPL-2.0-or-later  | `NPX_ASSOCIATION`, `NPX_ENRICHMENT`         | R package                                                                                        |
| variancePartition    | GPL-2.0-or-later  | `NPX_ASSOCIATION`, `NPX_VARIANCE`           | R package                                                                                        |
| SummarizedExperiment | Artistic-2.0      | `NPX_EXPLORE`, `NPX_MODULES`                | R package                                                                                        |
| WGCNA                | GPL-2.0-or-later  | `NPX_MODULES`                               | R package                                                                                        |
| lmerTest             | GPL-2.0-or-later  | `NPX_ASSOCIATION`                           | R package                                                                                        |
| survival             | LGPL-2.0-or-later | `NPX_ASSOCIATION`                           | R package                                                                                        |
| metafor              | GPL-2.0-or-later  | `NPX_ASSOCIATION`                           | R package                                                                                        |
| ashr                 | GPL-3.0-or-later  | `NPX_ASSOCIATION`                           | R package                                                                                        |
| coloc                | GPL               | `NPX_GENETICS`                              | R package. The package gives no version of the licence                                           |
| glmnet               | GPL-2.0-only      | `NPX_PREDICTION`                            | R package                                                                                        |
| ranger               | GPL-3.0-only      | `NPX_PREDICTION`                            | R package                                                                                        |
| MOFA2, mofapy2       | LGPL-3.0-only     | `NPX_OMICS`                                 | R and Python package                                                                             |
| mixOmics             | GPL-2.0-or-later  | `NPX_OMICS`                                 | R package                                                                                        |
| PLINK 2              | GPL-3.0-or-later  | `NPX_GENOTYPES`, `NPX_PQTL`, `NPX_GENETICS` | Command-line program                                                                             |
| regenie              | MIT               | `REGENIE_STEP1`, `NPX_PQTLSCAN`             | Command-line program                                                                             |
| susieR               | BSD-3-Clause      | `NPX_PQTL`, `NPX_GENETICS`                  | R package                                                                                        |
| decoupleR            | GPL-3.0-only      | `NPX_ACTIVITY`                              | R package                                                                                        |
| progeny              | Apache-2.0        | `NPX_SIGNATURES`                            | R package with the responses of the pathways                                                     |
| data.table           | MPL-2.0           | `NPX_GENETICS`, `NPX_PQTL`                  | R package                                                                                        |
| Quarto               | MIT               | `QUARTO_REPORT`                             | Command-line program                                                                             |
| ggplot2, DT          | MIT               | `QUARTO_REPORT`                             | R packages                                                                                       |
| ggrepel              | GPL-3.0-only      | `QUARTO_REPORT`                             | R package                                                                                        |
| MultiQC              | GPL-3.0-or-later  | `MULTIQC`                                   | Command-line program                                                                             |

## Data that the pipeline downloads

| Data                                                      | Licence                              | Used in                        | Note                                                                                                                                                                                                                      |
| --------------------------------------------------------- | ------------------------------------ | ------------------------------ | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| Hallmark gene sets of MSigDB 2026.1.Hs                    | CC-BY-4.0                            | `NPX_GENESETS`                 | Fixed version with checksum. Name the source in publications                                                                                                                                                              |
| Reactome pathways, release 99                             | CC0-1.0                              | `NPX_GENESETS`                 | Fixed version with checksum                                                                                                                                                                                               |
| Human Protein Atlas 24.0                                  | CC-BY-4.0                            | `NPX_CONTEXT`, `NPX_POSITIONS` | Fixed version with checksum. Name the source in publications                                                                                                                                                              |
| STRING 12.0, proteins and physical links                  | CC-BY-4.0                            | `NPX_CONTEXT`                  | Fixed version with checksum. Name the source in publications                                                                                                                                                              |
| CellPhoneDB 5.0.0, interactions and complexes             | MIT                                  | `NPX_CONTEXT`                  | Fixed version with checksum. The licence is in the repository of the program, the repository of the data has no file of its own                                                                                           |
| Open Targets 26.12, drugs and diseases                    | CC0-1.0, drugs CC-BY-SA-3.0          | `NPX_CONTEXT`                  | Only with `--drug_information`. Fixed version with checksum. The names of the drugs come from ChEMBL                                                                                                                      |
| Human Protein Atlas 25.0, Human Disease Blood Atlas       | CC-BY-4.0                            | `NPX_CONTEXT`                  | Only with `--disease_atlas`. Fixed version with checksum. Name the source in publications                                                                                                                                 |
| WikiPathways, from MSigDB 2026.1.Hs                       | CC0-1.0                              | `NPX_GENESETS`                 | Only if chosen                                                                                                                                                                                                            |
| KEGG MEDICUS, from MSigDB 2026.1.Hs                       | CC-BY-SA-4.0                         | `NPX_GENESETS`                 | Only if chosen. The copy in the results keeps this licence                                                                                                                                                                |
| Gene Ontology, from MSigDB 2026.1.Hs                      | CC-BY-4.0                            | `NPX_GENESETS`                 | Only if chosen                                                                                                                                                                                                            |
| Complex Portal 2025-08-08                                 | CC0-1.0                              | `NPX_GENESETS`                 | Fixed version with checksum                                                                                                                                                                                               |
| Human Protein Atlas 24.0, as tissue and blood cell sets   | CC-BY-4.0                            | `NPX_GENESETS`                 | Fixed version with checksum                                                                                                                                                                                               |
| Aging clock `pac`                                         | CC-BY-4.0 (article)                  | `NPX_CLOCKS`                   | Only if chosen. The article states that its Table S5 has the coefficients of the model. The code repository has no licence of its own, so only the numbers of the formula are read, and the function is not run or copied |
| Aging clocks `organage_olink`, `organage_olink_mortality` | Academic and non-commercial use only | `NPX_CLOCKS`                   | Only if chosen, and only with `--accept_noncommercial_clocks`. Copies need the same terms and the citation                                                                                                                |
| Aging clock `organage_somascan`                           | MIT                                  | `NPX_CLOCKS`                   | Only if chosen. Weights of the R package OrganAgeR, factors between the versions of SomaScan from the package organage                                                                                                    |
| CytoSig, commit ce53cc7                                   | GPL-3.0                              | `NPX_SIGNATURES`               | Only with RNA in `--omics`. Fixed version with checksum. The copies in the results and in the container keep this licence                                                                                                 |
| CollecTRI, Zenodo 8192729                                 | CC-BY-4.0                            | `NPX_SIGNATURES`               | Only with RNA in `--omics`. Fixed version with checksum, also in the container. Name the source in publications                                                                                                           |

## Test data

| File                         | Source                                   | Licence   | Note                                                                                                                                               |
| ---------------------------- | ---------------------------------------- | --------- | -------------------------------------------------------------------------------------------------------------------------------------------------- |
| `tests/data/reveal_subset.*` | PRIDE Affinity, PAD000009                | CC0-1.0   | Reference plasma (NIST SRM 1950), no data from individual people                                                                                   |
| `tests/data/cases/*`         | `tests/data/make_cases.py`               | MIT       | Made-up values                                                                                                                                     |
| `tests/data/study/*`         | Mendeley Data nf853r8xsj, Zenodo 7076472 | CC-BY-4.0 | Published data of COVID-19 patients without names, dates or raw sequences. Genotypes and genetic studies are made up. See the README of the folder |

## Code and data that must not be copied into this repository

- **OlinkAnalyze source code** (AGPL-3.0-or-later). Call the package, do not copy functions or its example data.
- **BAMBOO** has no licence. The method may be implemented again from the paper, the code may not be used.
- **Fixed LOD files of the vendor** are supplied by the user.
- **MSigDB gene sets** have their own terms and are downloaded by the user's run.
