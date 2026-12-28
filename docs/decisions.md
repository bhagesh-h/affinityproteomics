# bhagesh-h/affinityproteomics: Choices and their reasons

Each choice can be changed with a parameter. The defaults follow the vendor or large published studies where this is possible.

## Before the measurement

The most important decisions are made before the first sample is measured. Ask the laboratory for these points:

- **Spread the groups over the plates.** If all cases are on one plate, the plate and the disease cannot be told apart. `olink_plate_randomizer()` of OlinkAnalyze and [PlateDesigner](https://doi.org/10.1093/bioinformatics/bty853) do this.
- **Put all samples of one person on the same plate.** Changes over time are then not mixed with differences between plates.
- **Measure some samples again in every batch** (bridge samples). Without them, two batches cannot be joined. The vendor recommends 8 to 32 within a product, depending on its size, and up to 64 between two products. Keep spare aliquots for later batches.
- **Use one sample material and one kind of tube.** Serum and plasma [differ by protein](https://doi.org/10.1016/j.mcpro.2025.101000).
- **Write down** the time until centrifugation, the time until freezing, the storage time and the number of freeze and thaw cycles.
- **Ask for** the long export with all controls and counts, the numbers of the reagent lots, and the fixed LOD file of the lot.

## Limit of detection

- **Values below the limit stay as they are.** The vendor and [UK Biobank](https://doi.org/10.1038/s41586-023-06592-6) do the same. Replacing them by a fixed number [distorts the results](https://doi.org/10.1289/ehp.7199). Removing them is worse, because low values are not missing by chance.
- **Proteins with many low values are kept and marked.** Removing every protein with more than 25% of the values below the limit is common in cohort studies, but it can remove most proteins of the largest panels. `-profile cohort25` does it, so that both results can be compared.
- **Significant proteins are tested again** with a model that knows that a value below the limit is only an upper bound.

## Quality control

- **A failed block does not remove the whole sample.** The vendor judges each block of a panel on its own, so only its values are left out.
- **Warnings mark a value and do not remove it.** If the values of one plate are removed for some proteins only, the plate and the groups can be mixed up without notice.
- **Unusual samples are marked at three standard deviations, not removed.** An unusual sample can be a very sick person. Look for a technical reason first.
- **Repeated measurements of a sample** are used for the precision. Only the best one is used in the models, because counting a sample twice makes the results look too certain.
- **Missing values are not filled in.** Each protein is tested with the samples that have a value.

## Mass spectrometry

- **limpa makes the protein values.** It uses the fact that low peptides are missing more often. Filling the gaps with a small number, as is often done, makes differences between groups look too large or too certain. [DEqMS](https://doi.org/10.1074/mcp.TIR119.001646) uses the number of peptides for the precision, but it does not model missing values.
- **A protein without any peptide in a sample is below the limit of detection.** The checks for such values then work as for the other platforms.
- **The precision of each protein value is not used in the models.** limpa has its own test, which gives values from few peptides less weight. In simulated studies without any difference, the models of this pipeline gave P below 0.05 for 5 to 6% of the proteins, as they should. The test of limpa gave up to 10% for proteins with missing peptides, and both found about the same number of planted differences. The number of peptides is in the column `count`.
- **Only peptides with a q value of 0.01 or less are used:** `Q.Value` with `Lib.Q.Value` and `Lib.PG.Q.Value`, as limpa does. If DIA-NN searched only once, the library values are 0, and `Global.Q.Value` and `Global.PG.Q.Value` are used.

## Several datasets

- **With bridge samples:** the median of the differences between the pairs, for each assay, as in OlinkAnalyze.
- **BAMBOO is an option and not the default** (`--bridge_method bamboo`). In [our test](validation.md#two-methods-of-bridging) it was at most 0.7 points better with 10 or more bridge samples, and the median needs no line that all proteins share.
- **Without bridge samples:** the values are never joined. The model is fitted in each dataset, and the results are joined (`strategy: meta`).
- **The dataset is always a covariate.** Removing the difference first and then testing as if it never existed [gives too much certainty](https://doi.org/10.1093/biostatistics/kxv027).
- **Different platforms are never joined.** The same protein can differ a lot between them [in the same people](https://doi.org/10.1038/s42004-025-01665-1), because they can bind different forms of it.

## Statistics

- **One main method for each question, chosen before the results are known.** Other methods only support a result or weaken it. Trying several methods and reporting the best one leads to false findings.
- **[limma](https://doi.org/10.1093/nar/gkv007)** is reliable in small studies, because each protein borrows information from the others. **[dream](https://doi.org/10.1093/bioinformatics/btaa687)** does the same for repeated samples of one person.
- **A smallest relevant effect is part of the test** ([TREAT](https://doi.org/10.1093/bioinformatics/btp053)), if you set `min_effect`. A separate filter on the size after the test does not control the error.

## Genotypes

- **Each protein is put on a normal scale by its ranks**, after age, sex, dataset and plate were removed. One extreme value can then not create a result. Large studies such as [UK Biobank](https://doi.org/10.1038/s41586-023-06592-6) do the same.
- **The limit is 5e-8 divided by the number of proteins.** Every protein is a scan of the whole genome of its own. Near the gene, a weaker limit is right, because far fewer variants are tested there.
- **Results of all variants are not saved.** For 3000 proteins and 10 million variants they need terabytes. Saved are the variants near the genes, and the area around each found place.
- **A variant that changes the protein is marked, not removed.** The result can still be true. Another platform or the RNA can show it.

## Gene sets

- **The measured proteins are the background, not the genome.** A panel is chosen for certain biology. Compared with the whole genome, [this choice itself](https://doi.org/10.1186/s13059-015-0761-7) would look like a result.
- **Sets that share the same measured proteins are shown as one group.** On a panel, ten significant sets can come from the same five proteins.
