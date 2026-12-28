# bhagesh-h/affinityproteomics: Citations

## [nf-core](https://pubmed.ncbi.nlm.nih.gov/32055031/)

> Ewels PA, Peltzer A, Fillinger S, Patel H, Alneberg J, Wilm A, Garcia MU, Di Tommaso P, Nahnsen S. The nf-core framework for community-curated bioinformatics pipelines. Nat Biotechnol. 2020 Mar;38(3):276-278. doi: 10.1038/s41587-020-0439-x. PubMed PMID: 32055031.

## [Nextflow](https://pubmed.ncbi.nlm.nih.gov/28398311/)

> Di Tommaso P, Chatzou M, Floden EW, Barja PP, Palumbo E, Notredame C. Nextflow enables reproducible computational workflows. Nat Biotechnol. 2017 Apr 11;35(4):316-319. doi: 10.1038/nbt.3820. PubMed PMID: 28398311.

## Pipeline tools

- [Apache Arrow](https://arrow.apache.org/)

  > Apache Arrow Developers. Apache Arrow: a cross-language development platform for in-memory analytics. https://arrow.apache.org

- [MultiQC](https://pubmed.ncbi.nlm.nih.gov/27312411/)

> Ewels P, Magnusson M, Lundin S, Käller M. MultiQC: summarize analysis results for multiple tools and samples in a single report. Bioinformatics. 2016 Oct 1;32(19):3047-8. doi: 10.1093/bioinformatics/btw354. Epub 2016 Jun 16. PubMed PMID: 27312411; PubMed Central PMCID: PMC5039924.

- [OlinkAnalyze](https://cran.r-project.org/package=OlinkAnalyze)

  > Nevola K, Sun J, Guess M, et al. OlinkAnalyze: Facilitate Analysis of Proteomic Data from Olink. R package. https://cran.r-project.org/package=OlinkAnalyze

- [limpa](https://doi.org/10.1101/2025.04.28.651125), protein values from peptides with missing values
- [limma](https://doi.org/10.1093/nar/gkv007)
- [variancePartition and dream](https://doi.org/10.1093/bioinformatics/btaa687)
- [variancePartition, shares of the differences](https://doi.org/10.1186/s12859-016-1323-z)
- [SummarizedExperiment and Bioconductor](https://doi.org/10.1038/nmeth.3252)
- [WGCNA](https://doi.org/10.1186/1471-2105-9-559)
- [coloc](https://doi.org/10.1371/journal.pgen.1004383), only with `--genetic_studies`. With a linkage reference also [coloc with several variants in a region](https://doi.org/10.1371/journal.pgen.1009440), and the [weighted mean of correlated variants](https://doi.org/10.1002/sim.6835)
- [PLINK 2](https://doi.org/10.1186/s13742-015-0047-8), [regenie](https://doi.org/10.1038/s41588-021-00870-7) and [susieR](https://doi.org/10.1111/rssb.12388), only with `--genotypes` or a linkage reference
- [STROBE-MR statement](https://doi.org/10.1136/bmj.n2233), for the draft of the checklist with `--genetic_studies`
- [SDRF-Proteomics](https://doi.org/10.1038/s41467-021-26111-3), for the draft of the sample table with `--sdrf`
- [TRIPOD+AI statement](https://doi.org/10.1136/bmj-2023-078378), for the draft of the checklist with `prediction: true`
- [MOFA2](https://doi.org/10.1186/s13059-020-02015-1) and [DIABLO of mixOmics](https://doi.org/10.1093/bioinformatics/bty1054), only with `--omics`
- [decoupleR](https://doi.org/10.1093/bioadv/vbac016), [CytoSig](https://doi.org/10.1038/s41592-021-01274-5), [PROGENy](https://doi.org/10.1038/s41467-017-02391-6) and [CollecTRI](https://doi.org/10.1093/nar/gkad841), only with RNA in `--omics`
- Joint test of gene sets over proteins and RNA: own calculation with the method of Stouffer. The idea to give each kind of data its own background is from [ActivePathways](https://doi.org/10.1038/s41467-019-13983-9), which is not used itself
- [glmnet](https://doi.org/10.18637/jss.v033.i01) and [ranger](https://doi.org/10.18637/jss.v077.i01), only with `prediction: true`
- [lmerTest](https://doi.org/10.18637/jss.v082.i13)
- [metafor](https://doi.org/10.18637/jss.v036.i03)
- [CAMERA gene set test](https://doi.org/10.1093/nar/gks461)
- [MSigDB Hallmark](https://doi.org/10.1016/j.cels.2015.12.004)
- [Reactome](https://doi.org/10.1093/nar/gkad1025)
- [WikiPathways](https://doi.org/10.1093/nar/gkad960), [KEGG](https://doi.org/10.1093/nar/gkae909) and [Gene Ontology](https://doi.org/10.1093/genetics/iyad031), only if chosen
- [Proteomic aging clock PAC](https://doi.org/10.1111/acel.14195), only with `--aging_clocks`
- [Organ age from Olink values](https://doi.org/10.1016/j.cmet.2024.10.005), only with `--aging_clocks`
- [Organ age from SomaScan values](https://doi.org/10.1038/s41586-023-06802-1), only with `--aging_clocks`
- [Complex Portal](https://doi.org/10.1093/nar/gkae1085), protein complexes as gene sets
- [Human Protein Atlas](https://doi.org/10.1126/science.1260419) and its [blood atlas](https://doi.org/10.1126/science.aax9198). The [disease blood atlas](https://doi.org/10.1126/science.adx2678) only with `--disease_atlas`
- [STRING](https://doi.org/10.1093/nar/gkac1000)
- [CellPhoneDB](https://doi.org/10.1038/s41596-024-01137-1), signals and their receptors
- [Open Targets](https://doi.org/10.1093/nar/gkae1128), only with `--drug_information`
- [ashr](https://doi.org/10.1093/biostatistics/kxw041)
- [BAMBOO, bridging of datasets](https://doi.org/10.1038/s41598-024-84320-4), only with `--bridge_method bamboo`. The method was written again from the article
- [Olink Explore and intensity normalisation](https://doi.org/10.1016/j.mcpro.2021.100168)

  > Wik L, Nordberg N, Broberg J, et al. Proximity Extension Assay in Combination with Next-Generation Sequencing for High-throughput Proteome-wide Analysis. Mol Cell Proteomics. 2021;20:100168. doi: 10.1016/j.mcpro.2021.100168.

- [pandas](https://doi.org/10.25080/Majora-92bf1922-00a)

  > McKinney W. Data Structures for Statistical Computing in Python. Proceedings of the 9th Python in Science Conference. 2010:56-61. doi: 10.25080/Majora-92bf1922-00a.

## Test data

- [PRIDE Affinity record PAD000009](https://www.ebi.ac.uk/pride/) (CC0-1.0): reference plasma NIST SRM 1950 measured with Olink Reveal

- [COVID-19 patients of the Massachusetts General Hospital, proteins](https://doi.org/10.17632/nf853r8xsj.2) (CC-BY-4.0): Olink Explore 1536, SomaScan and clinical data

  > Filbin MR, Mehta A, Schneider AM, et al. Longitudinal proteomic analysis of severe COVID-19 reveals survival-associated signatures, tissue-specific cell death, and cell-cell interactions. Cell Rep Med. 2021;2(5):100287. doi: 10.1016/j.xcrm.2021.100287.

- [COVID-19 patients of the Massachusetts General Hospital, RNA](https://doi.org/10.5281/zenodo.7076472) (CC-BY-4.0): RNA of neutrophils

  > LaSalle TJ, Gonye ALK, Freeman SS, et al. Longitudinal characterization of circulating neutrophils uncovers phenotypes associated with severity in hospitalized COVID-19 patients. Cell Rep Med. 2022;3(10):100779. doi: 10.1016/j.xcrm.2022.100779.

## Software packaging/containerisation tools

- [Anaconda](https://anaconda.com)

  > Anaconda Software Distribution. Computer software. Vers. 2-2.4.0. Anaconda, Nov. 2016. Web.

- [Bioconda](https://pubmed.ncbi.nlm.nih.gov/29967506/)

  > Grüning B, Dale R, Sjödin A, Chapman BA, Rowe J, Tomkins-Tinch CH, Valieris R, Köster J; Bioconda Team. Bioconda: sustainable and comprehensive software distribution for the life sciences. Nat Methods. 2018 Jul;15(7):475-476. doi: 10.1038/s41592-018-0046-7. PubMed PMID: 29967506.

- [BioContainers](https://pubmed.ncbi.nlm.nih.gov/28379341/)

  > da Veiga Leprevost F, Grüning B, Aflitos SA, Röst HL, Uszkoreit J, Barsnes H, Vaudel M, Moreno P, Gatto L, Weber J, Bai M, Jimenez RC, Sachsenberg T, Pfeuffer J, Alvarez RV, Griss J, Nesvizhskii AI, Perez-Riverol Y. BioContainers: an open-source and community-driven framework for software standardization. Bioinformatics. 2017 Aug 15;33(16):2580-2582. doi: 10.1093/bioinformatics/btx192. PubMed PMID: 28379341; PubMed Central PMCID: PMC5870671.

- [Docker](https://dl.acm.org/doi/10.5555/2600239.2600241)

  > Merkel, D. (2014). Docker: lightweight linux containers for consistent development and deployment. Linux Journal, 2014(239), 2. doi: 10.5555/2600239.2600241.

- [Singularity](https://pubmed.ncbi.nlm.nih.gov/28494014/)

  > Kurtzer GM, Sochat V, Bauer MW. Singularity: Scientific containers for mobility of compute. PLoS One. 2017 May 11;12(5):e0177459. doi: 10.1371/journal.pone.0177459. eCollection 2017. PubMed PMID: 28494014; PubMed Central PMCID: PMC5426675.
