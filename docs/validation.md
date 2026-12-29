# bhagesh-h/affinityproteomics: Validation

This page shows how often the pipeline gives the right answer, and where it does not. The numbers are from version 0.1.0, 2026-12-27, and the later ones from version 0.1.4, 2026-12-28, and the development of version 0.1.5, 2026-12-29.

## Studies with a known answer

The studies are made up, so the truth of every protein is known. They are analysed with the same scripts and containers as your data. The proteins share patterns with each other, as in real blood samples, because independent proteins would make the task too easy.

```bash
dev/validation/run.sh <empty output folder>
```

This needs Docker, 4 CPUs and about an hour and a half. Single checks can be named after the folder, for example `protein_groups`. The random numbers are fixed, so a second run gives the same tables. It ends with an error if a limit is not kept. At the moment this happens for `prediction` and `separation`, see [Intervals of the predictions](#intervals-of-the-predictions).

| Question                                                              | Made-up data                                                  | Result                                                                                      | Limit       |
| --------------------------------------------------------------------- | ------------------------------------------------------------- | ------------------------------------------------------------------------------------------- | ----------- |
| Does it find differences that do not exist?                           | 200 studies, 80 people in two random groups, 200 proteins     | 4.8% of the P values are below 0.05. 4.0% of the studies have a significant protein         | 4 to 6%, 8% |
| How many of the listed proteins are wrong?                            | 100 studies, 100 people, 40 of 200 proteins differ by 0.6 NPX | 3.7%, not counting assays that failed on purpose (see the grades)                           | 6%          |
| Is the 95% interval right?                                            | 40 studies for each kind of model                             | It contains the true value in 94.3 to 95.3% of the cases, see below                         | 93 to 97%   |
| What if most cases are on the first plates?                           | 50 studies, 80, 60, 40 and 20% cases on four plates           | 3.7% wrong with the covariate `@plate`, **28% without it**. All 50 studies got a warning    | 6%, 95%     |
| Can results of proteins and RNA from the same people be put together? | 500 studies for each of six cases, 100 gene sets              | 2.4 to 4.6% wrong sets. A set that both support is found in 65%, with one kind alone in 41% | 6%          |

The kinds of models: ordered stages, a number, subgroups and the difference between them, two visits of each person, a group when each person has two visits, and time to an event.

### Groups of proteins that rise and fall together

200 made-up studies:

| Question                                                            | Result | Limit        |
| ------------------------------------------------------------------- | ------ | ------------ |
| Are groups reported if no protein follows another?                  | 0%     | at most 5%   |
| Are the planted groups found?                                       | 100%   | at least 90% |
| Are groups reported that were not planted?                          | 0%     | at most 5%   |
| P values below 0.05 if the people are shuffled                      | 3.6%   | 3 to 7%      |
| Shuffled people: tests with a significant group                     | 4.0%   | at most 8%   |
| Is a group found that differs by 0.8 SD between cases and controls? | 94%    | at least 90% |
| How many of the significant groups are wrong?                       | 4.0%   | at most 6%   |

The same check with real values, 92 plasma samples of 82 people on Olink Explore HT with 5,420 assays ([PAD000019](https://www.ebi.ac.uk/pride/archive/projects/PAD000019)):

- Three groups were found, with 868, 231 and 130 proteins.
- **Shuffled values:** no group in any of five repeats.
- **Half of the people:** the search was repeated in ten halves. The first and the third group came back in all ten, with more than half of their proteins in one group. The second one came back in seven of ten. It also has the lowest value for being found again (0.56), so read such groups with care.
- **People divided at random, 200 times:** 4.0% of the 600 P values are below 0.05, and 2.5% of the divisions have a significant group.

The public file has no detection limits, so proteins that are hardly measured could not be left out. 12 samples that are not in the sample list of the study were not used.

### Patterns that several kinds of data share

40 made-up studies for each number of people, with proteins, RNA and metabolites. The table shows how often each planted pattern is found and gets the right name:

| People | In all three | In proteins and RNA | Only in the RNA | Batch of the proteins |
| ------ | ------------ | ------------------- | --------------- | --------------------- |
| 15     | 70%          | 57%                 | 12%             | 5%                    |
| 20     | 53%          | 75%                 | 20%             | 0%                    |
| 30     | 97%          | 88%                 | 85%             | 0%                    |
| 50     | 95%          | 88%                 | 100%            | 100%                  |
| 100    | 93%          | 95%                 | 100%            | 100%                  |
| 200    | 95%          | 93%                 | 100%            | 100%                  |

- **About 50 people are needed.** With 30 people only three patterns are searched, so the weakest one, here the batch, is missed.
- 1.3% of the reported patterns do not exist (limit 5%). Before patterns below 2% were left out, it was 6.8%.
- Every batch that was found is called technical. 1.5% of the other patterns are called technical by mistake (limit 5%).
- If no pattern is shared, none is called shared.

### Intervals of the predictions

**The 95% intervals of all versions up to v0.1.4 were too narrow.** Results that vary by chance looked more certain than they were. The check was made with 40 studies for each size in the separation of groups with several kinds of data, and 20 in the prediction from proteins. An interval is right if it contains the average result of all studies of the same kind:

| Share of the intervals that are right | Up to v0.1.4 | Now | Ideal |
| ------------------------------------- | ------------ | --- | ----- |
| Separation with several kinds of data | 77%          | 91% | 95%   |
| Prediction from proteins              | 81%          | 93% | 95%   |

The intervals are better, but still a little too narrow. No method gives the right uncertainty of a cross-validation for all kinds of data ([Bengio and Grandvalet 2004](https://www.jmlr.org/papers/v5/grandvalet04a.html)). Two limits are not kept:

| Question                                                           | Result   | Limit        | Kept   |
| ------------------------------------------------------------------ | -------- | ------------ | ------ |
| Prediction, nothing to find: interval above chance                 | 1.3%     | at most 5%   | yes    |
| Prediction, nothing to find: "the proteins add something"          | 1.9%     | at most 5%   | yes    |
| **Prediction, real difference: interval of the proteins is right** | **80%**  | at least 90% | **no** |
| Separation, no difference: average AUC                             | 0.51     | 0.45 to 0.55 | yes    |
| **Separation, no difference: interval above chance**               | **8.1%** | at most 5%   | **no** |
| Separation, no difference: "the combination is better"             | 0%       | at most 5%   | yes    |

- **Prediction with a real difference.** In small studies the chosen model depends much on who took part, and one study cannot show this. Together with a second run with other random numbers, the interval was right in 28 of 40 studies with 60 people, in 33 of 40 with 100, and in 37 of 40 with 200. The results have a note if a study has fewer than 200 people.
- **Separation without a difference.** 10 of the 13 false alarms are from the 40 studies with 50 people. This was probably chance: in 200 other studies of the same size there were 4.5%, and in the second run of the complete check 3.1%.
- **The combination of several kinds of data was never called better than the best single one**, although all three kinds had a small difference. The average AUC of the combination was 0.67 with 100 people and 0.76 with 200. The best single kind reached 0.76 and 0.82. A part of this advantage is not real, because the best of three is chosen with the same people: without any difference it was still 0.07 and 0.04. So `not shown` does not mean that the other kinds of data add nothing.

### Does an effect run through a protein?

300 made-up studies for each case, 200 people and 40 proteins. One of the ten proteins that the exposure changes can also change the outcome, by 0.4 in the first two cases:

| Truth                                      | Protein is reported | Size of the indirect effect | 95% interval has the true value | Typical percentage through the protein |
| ------------------------------------------ | ------------------- | --------------------------- | ------------------------------- | -------------------------------------- |
| All of the effect runs through the protein | 99%                 | 0.40                        | 96%                             | 86%                                    |
| Half of it                                 | 99%                 | 0.40                        | 98%                             | 49%                                    |
| Nothing                                    | 0%                  |                             |                                 |                                        |
| **The outcome changes the protein**        | **53%**             | wrong, there is none        |                                 |                                        |

- Another protein was reported by mistake in 1.7% of the studies.
- The last case shows what the numbers cannot: the data look the same if the outcome came first. The result says so in all of these studies, unless you confirm the order with `order: in_time`.
- A percentage below 100% does not show that there is another way. It is only given if the complete effect is clear, and such studies have a larger complete effect by chance.
- In these studies the proteins do not depend on each other. In real data, proteins that rise and fall together with the right one are reported as well.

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

Yes, since version 0.1.5. The table shows the share of right results for each grade. The first column has the studies of `known_effects`. The second and third have 100 other studies each, made after the rules were chosen. The last one is a real study, human plasma diluted with chicken plasma, where the values of all human proteins should follow the amount of human plasma. The first and the last were used to choose the rules, so the second and third are the real test:

| Grade | 100 studies, 100 people | 100 new studies, 100 people | 100 new studies, 50 people | [Real dilution](https://www.ebi.ac.uk/pride/archive/projects/PAD000002) |
| ----- | ----------------------- | --------------------------- | -------------------------- | ----------------------------------------------------------------------- |
| B     | 96% of 1,810            | 95% of 1,849                | 94% of 875                 | 100% of 193                                                             |
| C     | 96% of 1,769            | 95% of 1,816                | 97% of 873                 | 85% of 2,310                                                            |
| D     | **21%** of 221          | **13%** of 272              | **22%** of 100             | **50%** of 151                                                          |

- **Up to v0.1.4 the grade D meant little.** 93% of these results were right, and only 83% of those with grade C. More than half of the values below the detection limit gave a D, but one failed check only a C. Now every failed check gives a D, and low values alone give a C.
- About 1% of the right results fail a check and get a D.
- 90% of the wrong results from assays that failed on one plate get a D.
- **Grade C is not a sign of a wrong result in the made-up studies.** There, low values make the difference smaller, to 70% of the true one, but keep its direction. In the real dilution 15% have the wrong direction, so the grade C is still needed.

The share of right results depends on how many failed assays a study has, so these are not numbers for your study.

## Public data

These checks were made once during the development with public files of PRIDE. The scripts are not in the repository, and the files are not downloaded by any test.

| Question                                                | Data                                                            | Result                                                                                                                                                                                                                             |
| ------------------------------------------------------- | --------------------------------------------------------------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| Same detection limits as OlinkAnalyze 5.1.0?            | PAD000002, Explore HT                                           | Yes: 3,872 and 3,392 of 5,416 assays with more than 25% and 50% of the values below the limit                                                                                                                                      |
| Is bridging useful for people who were not used for it? | PAD000019 and PAD000022, Explore HT and 3072                    | The typical difference falls from 0.32 to 0.08 NPX. 866 of 2,852 assays are still `poor`                                                                                                                                           |
| Are swapped samples found?                              | PAD000041, 40 swaps made on purpose                             | 39 found, no false alarm in 433 samples                                                                                                                                                                                            |
| Does the sex from proteins fit between two products?    | PAD000019 and PAD000022                                         | Yes, for 80 of 80 people                                                                                                                                                                                                           |
| Does the sex from proteins fit the reported sex?        | PAD000061, 963 samples with known sex, Explore HT               | From 14 years on: 0 of 369 samples of women and 3 of 346 of men are flagged, 64 are unclear. Before puberty it does not work, so children are left out                                                                             |
| Is a known difference found?                            | PAD000061, Explore HT, 80 adults with trisomy 21 and 80 without | Yes: the three proteins with the smallest P value are made on chromosome 21, of which these people have three copies. 30 of 51 proteins of this chromosome differ at an FDR of 5% (25% of all others), and 28 of the 30 are higher |
| Are gene sets found in random groups?                   | Three Olink datasets, 100 random groups each                    | 0 to 11 of 100 runs have a false set, depending on dataset and collection. With the default of limma: 10 to 74                                                                                                                     |

### A real study with traits

COVID-19 patients of the Massachusetts General Hospital: 784 samples of 383 people, Olink Explore 1536, clinical data, and RNA of neutrophils from 379 of them. The data and the results of the authors are published ([proteins](https://doi.org/10.17632/nf853r8xsj.2), [RNA](https://doi.org/10.5281/zenodo.7076472)). A part of this study is used by `-profile test`.

| Question                                                          | Result                                                                                                                                                                                                                                  |
| ----------------------------------------------------------------- | --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| Same proteins as the authors for COVID-19 against other patients? | 574 proteins are significant in both, none with opposite directions. The pipeline has 640 and the authors 602 of the 1,429 compared proteins. The correlation of the effects is 0.99                                                    |
| Same genes in the RNA?                                            | 3,649 genes in both, 5 with opposite directions. The pipeline has 7,247 and the authors 5,404 of 18,575. The correlation of the effects is 0.77                                                                                         |
| Do the proteins say who becomes severely ill?                     | AUC 0.84, and 0.68 with age and diseases only (305 people, cross-validation)                                                                                                                                                            |
| Does the activity from RNA fit the measured cytokine?             | Yes for interferon gamma: of 43 responses, its own agrees best with the protein in plasma (correlation 0.60)                                                                                                                            |
| Which of 49 published diseases look similar (`--disease_atlas`)?  | Severe against mild COVID-19: pneumococcal pneumonia (correlation of the effects 0.75) and blood infection with staphylococci (0.71). COVID-19 against other patients: dengue fever (0.58) and influenza (0.57), both caused by viruses |

The authors also corrected for sex and ethnicity, which are not public. For the RNA they used another method (DESeq2 with counts, here limma with counts per million), so the smaller agreement cannot be explained by one reason alone.

**Groups of proteins.** In the part of this study that belongs to the test profile (285 samples of 183 people), the groups that rise and fall together were found without any knowledge about them. Known gene sets describe three of them: platelets (24 proteins of _Platelet activation, signaling and aggregation_, 3.4 times the expected number), red blood cells (_Heme metabolism_, 7.7 times), and the liver (21 times, but this group was not found again often enough to be tested). The group of the red blood cells is also the only one that follows the score for broken red blood cells (correlation 0.82, the others below 0.2).

### Public studies with a known answer

Reference materials, dilutions and people who were measured twice show if the values and the models are right:

| Study                                                                                                                                 | What is known                                                                                                                   | Result                                                                                                                                                          |
| ------------------------------------------------------------------------------------------------------------------------------------- | ------------------------------------------------------------------------------------------------------------------------------- | --------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| Olink Reveal, [reference plasma with added proteins](https://www.ebi.ac.uk/pride/archive/projects/PAD000009)                          | Only interleukin 10 was added to 15 tubes, and only VEGF-D to 15 other tubes                                                    | Exactly these: 1 of 1,034 proteins differs in each model                                                                                                        |
| Olink Explore HT, [human plasma diluted with chicken plasma](https://www.ebi.ac.uk/pride/archive/projects/PAD000002)                  | Half of the human plasma gives one NPX less                                                                                     | Typical slope 0.92 for the 670 assays that are always above the detection limit. 7% of them fall below -0.2, so they probably also bind proteins of the chicken |
| The same record, plasma with added C-reactive protein                                                                                 | The assay does not measure this protein, so nothing should change                                                               | 0 of 5,416 proteins differ                                                                                                                                      |
| NULISA, [43 people measured in two laboratories](https://www.ebi.ac.uk/pride/archive/projects/PAD000068)                              | The laboratories should agree                                                                                                   | 1 of 249 proteins differs                                                                                                                                       |
| The same people on Explore HT, Explore 3072 and two versions of SomaScan ([Kirsher 2025](https://doi.org/10.1038/s42004-025-01665-1)) | The authors found a typical correlation of 0.74 between the two Olink products and of 0.79 between the two versions of SomaScan | 0.74 and 0.79                                                                                                                                                   |

In the published sample list of the dilution, the steps are in the reverse order: the tubes called `0% human` have the values of undiluted human plasma. They were turned for this check.

### A real study with mass spectrometry

Plasma of 144 people with more (44) or less (100) liver fibrosis, and 16 measurements of a pooled sample, from [PRIDE](https://www.ebi.ac.uk/pride/archive/projects/PXD085290). The input was the matrix of the peptides of DIA-NN: 34,679 peptides of 3,322 protein groups, half of the values missing.

| Question                                                                      | Result                                                                                                                                                                               |
| ----------------------------------------------------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------ |
| Do the protein values of limpa fit those of DIA-NN?                           | Yes. The typical correlation over the samples is 0.96 (2,353 proteins that DIA-NN found in at least half of the runs)                                                                |
| Are the differences between the groups the same as with the values of DIA-NN? | Rank correlation 0.87 (2,274 proteins). All 25 significant proteins that could be compared have the same direction                                                                   |
| How precise are the values?                                                   | The CV of the pooled sample is 17% for proteins that are nearly always detected, and 56% for those that are missing in most samples                                                  |
| Do the results make sense?                                                    | 29 proteins differ. About half are enzymes of the liver that leak into the blood, such as four alcohol dehydrogenases, ASS1 and ASL. THBS2, a known sign of fibrosis, is also higher |
| Can fibrosis be predicted?                                                    | Only a little: AUC 0.67 (0.55 to 0.78)                                                                                                                                               |
| Does the comparison with 49 diseases (`--disease_atlas`) find the liver?      | **No.** Chronic liver disease is only number 14 (correlation 0.29), after infections. Only 400 of the proteins are in the atlas, and few of the enzymes that differ                  |

Age, sex and the two batches of the measurement are not public, so they could not be used as covariates. The [authors](https://doi.org/10.3389/fimmu.2026.1849699) compared other groups (inflammation of the liver), so their list of proteins cannot be compared with this one.

## Two methods of bridging

Made-up plates after the design of [Smits 2025](https://doi.org/10.1038/s41598-024-84320-4): two plates with 88 samples and 92 proteins. All people of one group are on the second plate, which also has errors. After the bridging, a t test should give the same answer for each protein as without errors. The numbers are the percent of proteins with the same answer (300 studies per row, `dev/validation/run.sh <folder> bridging`):

| Error of the whole plate | Outlying bridge samples | Bridge samples | No bridging | Median | BAMBOO |
| ------------------------ | ----------------------- | -------------- | ----------- | ------ | ------ |
| 0%                       | 0                       | 5              | 89.8        | 95.1   | 94.9   |
| 0%                       | 0                       | 10             | 90.0        | 97.8   | 97.7   |
| 0%                       | 0                       | 15             | 89.9        | 98.4   | 98.4   |
| 0%                       | 0                       | 24             | 90.0        | 99.1   | 99.1   |
| 0%                       | 1                       | 5              | 89.8        | 93.1   | 94.8   |
| 0%                       | 1                       | 10             | 89.9        | 97.4   | 97.4   |
| 0%                       | 1                       | 15             | 89.7        | 98.1   | 98.3   |
| 0%                       | 1                       | 24             | 89.8        | 99.0   | 99.0   |
| 0%                       | 2                       | 5              | 89.9        | 88.7   | 87.2   |
| 0%                       | 2                       | 10             | 89.9        | 96.6   | 97.3   |
| 0%                       | 2                       | 15             | 89.9        | 97.9   | 98.1   |
| 0%                       | 2                       | 24             | 89.8        | 98.9   | 99.0   |
| 0%                       | 3                       | 5              | 90.0        | 66.2   | 43.0   |
| 0%                       | 3                       | 10             | 89.8        | 95.5   | 95.8   |
| 0%                       | 3                       | 15             | 89.9        | 97.8   | 98.1   |
| 0%                       | 3                       | 24             | 89.9        | 98.9   | 98.9   |
| 2.5%                     | 0                       | 5              | 68.4        | 94.9   | 94.9   |
| 2.5%                     | 0                       | 10             | 69.1        | 97.6   | 97.7   |
| 2.5%                     | 0                       | 15             | 69.7        | 98.3   | 98.4   |
| 2.5%                     | 0                       | 24             | 71.6        | 99.1   | 99.1   |
| 5%                       | 0                       | 5              | 48.7        | 95.0   | 95.2   |
| 5%                       | 0                       | 10             | 49.4        | 97.6   | 97.6   |
| 5%                       | 0                       | 15             | 50.2        | 98.3   | 98.4   |
| 5%                       | 0                       | 24             | 52.7        | 99.1   | 99.1   |
| 10%                      | 0                       | 5              | 30.2        | 94.2   | 95.0   |
| 10%                      | 0                       | 10             | 30.5        | 97.4   | 97.7   |
| 10%                      | 0                       | 15             | 31.6        | 98.3   | 98.5   |
| 10%                      | 0                       | 24             | 32.9        | 98.9   | 99.1   |

- **BAMBOO is better if the whole plate has an error**, as in the article, but the advantage is small here: at most 0.3 points with 10 or more bridge samples. In the article it is larger. We had to choose some details that the article does not give, such as the plate of each person, so the numbers cannot be compared directly.
- **Outlying bridge samples:** both methods can handle them, if there are at least 10 bridge samples. BAMBOO is then up to 0.7 points better. With 5 of them, 3 of which are wrong, both fail, and BAMBOO more. For this reason the pipeline asks for 10.
- **The number of bridge samples is more important than the method.**
- **Panels with fewer than 100 proteins:** the common line of BAMBOO is uncertain. If the single proteins differ by 0.5 NPX between the datasets, the slope is wrong by 0.02 to 0.04, which is as much as the error that it should correct. With 1,500 proteins it is 0.004.

## Other checks

Also made once, with made-up data and without a script in the repository:

- **Repeated samples:** the study with CAR-T cells (PAD000041, 47 samples of 30 people) was calculated again with one mixed model for each protein, without the code of the pipeline. All 92 differences are the same, and all 62 significant proteins are significant in both.
- **Published scores with missing proteins:** the clock `pac` was calculated for 88 samples of Explore 3072 with randomly chosen proteins left out, 500 times for each step. With 90% of the proteins the typical correlation with the full score is 0.99, with 80% 0.98 and with 50% 0.92. For this reason a score needs 90%. A single protein with a large weight can still matter more.
- **Sentences:** a unit test reads 300 made-up results again and compares direction, size, interval and grade of each sentence with the table.
- **Leaks in the prediction:** with random outcomes the mean AUC is 0.50. If the proteins are chosen outside the cross-validation, which the pipeline never does, it is 0.84.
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
- **One or two CPUs** give identical results of the prediction and the mediation, the two steps that use random numbers on several CPUs.

## Not checked

- Genotypes, genetic support and the evidence table with real studies. We know no public study with genotypes and Olink data of the same people.
- Mediation with a real study whose answer is known.
- SomaScan with a real study with traits as the main data.
- Whether people who did not build the pipeline understand the report as intended.
- Other container engines than Docker, and computers with ARM processors.
