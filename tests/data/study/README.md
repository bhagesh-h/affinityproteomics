# Study of the test profile

`-profile test` downloads these files and uses them for all steps of the pipeline. Made with [make_study.py](../make_study.py).

## Real data

Plasma proteins (Olink Explore 1536), clinical data, SomaScan proteins and RNA of neutrophils from COVID-19 patients of the Massachusetts General Hospital. The data are published under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/):

- Filbin and others, 2021, <https://doi.org/10.17632/nf853r8xsj.2>
- LaSalle and others, 2022, <https://doi.org/10.5281/zenodo.7076472>

Changes: 183 of 383 people, the visits of day 0, 3 and 7, 3,715 of 60,639 genes (as counts per million), and 600 of the SomaScan proteins.

| File                                                 | Content                                                                                                                 |
| ---------------------------------------------------- | ----------------------------------------------------------------------------------------------------------------------- |
| `first_batch.parquet`                                | 112 people of plates 1 to 3, 102 later visits, controls                                                                 |
| `second_batch.parquet`                               | 71 people of plates 5 and 6, 20 people of the first batch once more, controls                                           |
| `samples.csv`                                        | Clinical data. `age` is the middle of the published age group, `days` is the visit window of the discharge              |
| `rna.tsv.gz`, `somascan.tsv.gz`                      | Other data of the first day                                                                                             |
| `score_sets.gmt`                                     | Gene sets of neutrophil states from the second publication, measured proteins only                                      |
| `replication.csv`, `disease_profiles.csv`            | Results of the 200 people who are not in the test study                                                                 |
| `score_models.csv`                                   | Two scores for tests, made with the same 200 people. They have no other use                                             |

## Simulated data

No public study has these data for the same people, so they were simulated for the test. **Do not use them for research.**

- **The second batch:** every assay was shifted by its own amount (`batch_shift.csv`), and the 20 repeated samples got random noise. The pipeline has to find this shift.
- **The genotypes** (`genotypes.vcf.gz`) are random numbers. Near the genes of eight proteins they were made to follow the measured values. No genotype of a real person is used. Proteins that rise and fall together with one of the eight are therefore also found with its variant.
- **The genetic studies** (`protein_study.tsv.gz`, `disease_study.tsv.gz`, `published_pqtl.csv`, `variant_consequences.csv`). The disease does not exist. IL6R and PCSK9 share a variant with it. CD33 has another variant than the disease, and CD40 has none in common.
