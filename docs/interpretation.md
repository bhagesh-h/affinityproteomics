# bhagesh-h/affinityproteomics: How to read the results

This page explains the study report (`report/study_report.html`) in the order in which it is best read. The columns of every table are described in [output.md](output.md).

## Read in this order

1. **Is the data good enough?** Open the MultiQC report. Look at the input checks, the samples that were marked, and what is left after each rule.
2. **Was the question answerable?** Look at the design checks of the model. If the groups were measured on different plates, no method can tell the plate from the group.
3. **What changed?** Read the sentences first, then the plot. Each sentence names the protein, the direction, the size and the grade.
4. **How certain is it?** Read the grade and its reasons.
5. **What do the changes have in common?** Look at the gene sets and the protein groups.
6. **What can the study not show?** Look at the smallest difference that could be found, and at the proteins without a test.

## Words

| Word               | Meaning                                                                                                                                                            |
| ------------------ | ------------------------------------------------------------------------------------------------------------------------------------------------------------------ |
| NPX                | The unit of Olink. It is relative and on a log2 scale. Within the linear range of the assay, 1 NPX more is about twice the amount                                  |
| Effect             | The difference between the groups on the log2 scale, or the change per unit of a number                                                                            |
| 95% interval       | The range of effects that are compatible with the data. A wide interval means that the size is uncertain                                                           |
| P value            | How unusual the data would be if there were no difference. It is not the probability that the result is wrong                                                      |
| FDR                | The P value after correction for the number of proteins (false discovery rate). With a limit of 0.05, on average at most about 5% of the listed proteins are false |
| Limit of detection | Below this value, the signal cannot be told apart from the background                                                                                              |
| Covariate          | Something else that can change the proteins, for example age. The model accounts for it                                                                            |
| Background         | The proteins that a gene set is compared with. Here these are the measured proteins, not the whole genome                                                          |

## Grades

The grade does not change a P value or the order of the results. It says how much weight one protein can carry.

| Grade | Meaning                                                   | How to use it                                 |
| ----- | --------------------------------------------------------- | --------------------------------------------- |
| A     | Passed all checks and found again in an independent study | Can be reported as a finding                  |
| B     | Passed all checks, not tested in independent data         | Report it, and say that it needs confirmation |
| C     | A weakness, or not found again                            | Report it together with the reason            |
| D     | Failed a check, or groups mixed up with the plates        | Do not interpret it alone                     |

**Read the reason, not only the letter.** In simulated studies with a known answer ([validation](validation.md)), the two most frequent reasons had different meanings:

- **A failed check**, for example "weaker without one of the plates": most of these results were wrong.
- **Only values below the detection limit**: nearly all of these results were right, but the difference was too small, about 70% of the true one. The instrument cannot show how low a low value is. In a real study with a known answer, about one in six had the wrong direction.

## An example

> TNF: higher in cases, 1.6 times (95% interval 1.3 to 1.9). 4% of values were below the detection limit. Evidence: B, good, passed all checks, not tested in independent data.

- The cases had on average 1.6 times the level of the controls.
- The data fit any value between 1.3 and 1.9 times, so the direction is clear and the exact size is not.
- Nearly all samples had a measurable value, so the detection limit does not explain the difference.
- Nobody has confirmed it in other people yet.

The sentence does **not** say that TNF causes the disease, that every case has a high value, or that TNF can be used as a test.

## Common mistakes

- **"Not significant means no difference."** It means that this study could not show one. Compare with the smallest difference that could be found.
- **"Protein A has a higher NPX than protein B, so there is more of it."** NPX cannot be compared between proteins, only between samples.
- **"The most significant protein is the most important one."** The P value depends on the number of samples and the noise. Look at the size of the effect as well.
- **"Three models found the protein, so it was confirmed three times."** Models of the same people are not independent. The report shows which traits belong together.
- **"The gene set is active."** Proteins in blood come from many tissues. The result says that the measured proteins of this set changed together, nothing more.
- **"The protein is made in the liver, so the liver is damaged."** A protein in blood can come from several tissues, from cell damage, or from the handling of the sample.
- **"The score of a gene set separates the groups, and it is significant again."** A set that was found in the same data always separates the groups. Such scores are shown without a test.
- **"The conclusion is 'results agree', so the protein is a cause."** It means that nothing speaks against a cause. Look at the assumptions that failed or cannot be tested.
- **"The small panel has the most important proteins."** It has proteins that together say as much as all others. A protein with the same information can replace each of them.
- **"A variant changes the protein, so the protein causes the disease."** The variant only shows that the protein is under genetic control. The section on genetic support asks the other question.
- **"This person is six years older than their real age."** An age gap from proteins is a sign that goes with risk in large groups. For one person it is too uncertain, and it is not a diagnosis.
