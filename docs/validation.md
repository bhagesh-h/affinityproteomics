# bhagesh-h/affinityproteomics: Validation

This page shows how often the pipeline gives the right answer, and where it does not. The numbers are from version 0.1.0dev, 2026-12-27.

## Studies with a known answer

The studies are made up, so the truth of every protein is known. They are analysed with the same scripts and containers as your data. The proteins share patterns with each other, as in real blood samples, because independent proteins would make the task too easy.

```bash
dev/validation/run.sh <empty output folder>
```

This needs Docker, 4 CPUs and about 10 minutes. The random numbers are fixed, so a second run gives the same tables. It ends with an error if a limit is not kept.

| Question                                                              | Made-up data                                                  | Result                                                                                      | Limit       |
| --------------------------------------------------------------------- | ------------------------------------------------------------- | ------------------------------------------------------------------------------------------- | ----------- |
| Does it find differences that do not exist?                           | 200 studies, 80 people in two random groups, 200 proteins     | 4.8% of the P values are below 0.05. 4.0% of the studies have a significant protein         | 4 to 6%, 8% |
| How many of the listed proteins are wrong?                            | 100 studies, 100 people, 40 of 200 proteins differ by 0.6 NPX | 3.7%, not counting assays that failed on purpose (see the grades)                           | 6%          |
| Is the 95% interval right?                                            | 40 studies for each kind of model                             | It contains the true value in 94.3 to 95.3% of the cases, see below                         | 93 to 97%   |
| What if most cases are on the first plates?                           | 50 studies, 80, 60, 40 and 20% cases on four plates           | 3.7% wrong with the covariate `@plate`, **28% without it**. All 50 studies got a warning    | 6%, 95%     |
| Can results of proteins and RNA from the same people be put together? | 500 studies for each of six cases, 100 gene sets              | 2.4 to 4.6% wrong sets. A set that both support is found in 65%, with one kind alone in 41% | 6%          |

The kinds of models: ordered stages, a number, subgroups and the difference between them, two visits of each person, a group when each person has two visits, and time to an event.

### Values below the detection limit

A protein with many low values is still found, but the difference looks smaller than it is. The true difference is 1:

| Values below the detection limit | Found | Size of the difference | With the model for low values (`censored_effect`) |
| -------------------------------- | ----- | ---------------------- | ------------------------------------------------- |
| 0%                               | 88%   | 0.98                   | not needed                                        |
| 20%                              | 86%   | 0.74                   | 0.78                                              |
| 40%                              | 86%   | 0.69                   | 0.76                                              |
| 60%                              | 86%   | 0.63                   | 0.75                                              |

The model for low values helps only a little, because the background also changes the values just above the limit. The background in these studies is an assumption: 1 NPX below the limit.

### Do the grades mean something?

The plan was that the share of right results falls from grade B to C to D. **It does not:** 96%, 83% and 93%. The reason for the grade explains why:

| Reason                                | Results | Right | Size of the right ones |
| ------------------------------------- | ------- | ----- | ---------------------- |
| None (grade B)                        | 1,810   | 96%   | 0.92                   |
| Only values below the detection limit | 1,769   | 96%   | 0.70                   |
| A failed check                        | 221     | 21%   | 0.55                   |

- A failed check is a strong sign of a wrong result. Only 1.3% of the right results failed one.
- Assays that failed on one plate gave 187 wrong results. 94% of them got the grade C or D.
- Low values make the size wrong, not the direction. In these studies low values are only compressed. In real samples other substances can also change them, and then the direction can be wrong too. For this reason they still limit the grade.

The share of right results depends on how many failed assays a study has, so 21% is not a number for your study.

## Public data

These checks were made once during the development with public files of PRIDE. The scripts are not in the repository, and the files are not downloaded by any test.

| Question                                                | Data                                         | Result                                                                                                         |
| ------------------------------------------------------- | -------------------------------------------- | -------------------------------------------------------------------------------------------------------------- |
| Same detection limits as OlinkAnalyze 5.1.0?            | PAD000002, Explore HT                        | Yes: 3,872 and 3,392 of 5,416 assays with more than 25% and 50% of the values below the limit                  |
| Is bridging useful for people who were not used for it? | PAD000019 and PAD000022, Explore HT and 3072 | The typical difference falls from 0.32 to 0.08 NPX. 866 of 2,852 assays are still `poor`                       |
| Are swapped samples found?                              | PAD000041, 40 swaps made on purpose          | 39 found, no false alarm in 433 samples                                                                        |
| Does the sex from proteins fit between two products?    | PAD000019 and PAD000022                      | Yes, for 80 of 80 people                                                                                       |
| Are gene sets found in random groups?                   | Three Olink datasets, 100 random groups each | 0 to 11 of 100 runs have a false set, depending on dataset and collection. With the default of limma: 10 to 74 |

## Other checks

Also made once, with made-up data and without a script in the repository:

- **Prediction:** with random outcomes the mean AUC is 0.50. If the proteins are chosen outside the cross-validation, which the pipeline never does, it is 0.84.
- **Activity from RNA:** all 160 planted cytokines found in 20 studies, none reported in 48 studies without a relation. If the mixture of blood cells differs between the samples and is not known, single false agreements appear. The report warns about it.
- **Genotypes:** no false region in 23 studies without effects. Swapped pairs found in 5 of 5 studies with strong variants.
- **Published variants found again:** with 4,000 made-up variants and 300 people, 40.1% were found and 40.5% were expected.
- **Genetic support with real linkage:** 224 made-up proteins in regions of chromosome 22, with the linkage of the 503 Europeans of the [1000 Genomes Project](https://doi.org/10.1038/nature15393), see the table below.
- **Linkage reference of another population:** South Asian or African genotypes for European studies are always refused. The distance of the allele frequencies was 0.07 and 0.23, the limit is 0.04, and populations within Europe have at most 0.024. If they were used, African genotypes would invent up to seven independent variants and make the results look too certain.
- **Gene sets of a small panel and RNA together:** no false set in 150 studies with 92 proteins and 5,000 genes.

| Does the outcome have the variant of the protein?    | Proteins | `supported` without a linkage reference | `supported` with 500 people as reference |
| ---------------------------------------------------- | -------- | --------------------------------------- | ---------------------------------------- |
| Yes                                                  | 112      | 108                                     | 105                                      |
| Yes, and another variant nearby that is not shared   | 28       | 2                                       | 26                                       |
| No, it has another variant that is a close neighbour | 56       | 0                                       | 0                                        |
| No, it has no variant here                           | 28       | 0                                       | 0                                        |

## Same results again

Checked with the test data and nearly all options (61 tasks):

- **Without a network** in the containers, all tasks finish, if the files of the knowledge resources are given.
- **With `-resume`**, only MultiQC runs again, because its page contains the name of the run.
- **Two runs from the start** give identical files. Exceptions are MultiQC and `pipeline_info/`, which contain times.

## Not checked

- Models on public data with real traits. No public Olink dataset that we found has a sample table with traits.
- Prediction, mediation, genotypes, other data and the evidence table with real studies.
- Whether people who did not build the pipeline understand the report as intended.
- Other container engines than Docker, and computers with ARM processors.
