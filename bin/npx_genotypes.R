#!/usr/bin/env Rscript
#
# Prepares the genotypes of the people whose proteins were measured, with PLINK 2.
#   people      missing genotypes, relatives, samples that are listed twice
#   variants    missing genotypes, rare variants, Hardy-Weinberg equilibrium
#   ancestry    principal components, added to the covariates
# No genotype of a person is written to a table or a message.
#

suppressPackageStartupMessages(library(data.table))

given <- commandArgs(TRUE)
starts <- grep("^--", given)
args <- lapply(seq_along(starts), function(i) given[seq_len(length(given)) > starts[i] & seq_len(length(given)) < c(starts, length(given) + 1)[i + 1]])
names(args) <- sub("^--", "", given[starts])
option <- function(name, default = NULL) if (length(args[[name]])) args[[name]] else default
PREFIX <- option("prefix")
MIN_PEOPLE <- 50 # PLINK does not calculate the relation between variants with fewer
MIN_COUNT <- 20 # copies of the rarer allele. Fewer give unreliable results
MISSING_VARIANT <- 0.02
MISSING_PERSON <- 0.05
HARDY <- 1e-10
RELATED <- 0.0884 # kinship of second degree relatives and closer
SAME <- 0.354 # the same person twice, or identical twins
COMPONENTS <- 10
notes <- character()
note <- function(...) notes <<- c(notes, paste0(...))
finish <- function(status, sentence) {
    writeLines(jsonlite::toJSON(list(status = status, sentence = sentence, notes = notes), auto_unbox = TRUE, pretty = TRUE), paste0(PREFIX, "_genotypes.json"))
    quit(status = 0)
}
fail <- function(...) {
    message("ERROR: ", ...)
    quit(status = 2)
}
plink <- function(...) {
    log <- suppressWarnings(system2("plink2", c(..., "--threads", option("cpus", "1"), "--memory", option("memory", "2000")), stdout = TRUE, stderr = TRUE))
    if (!is.null(attr(log, "status"))) {
        message(paste(log, collapse = "\n"))
        fail("PLINK 2 could not read or prepare the genotypes. Its message is above.")
    }
    invisible(log)
}
lines_of <- function(path) if (file.exists(path)) length(grep("^#", readLines(path), invert = TRUE)) else 0L

file <- option("genotypes")
people <- fread(option("people"), colClasses = "character")
source <- if (grepl("[.](vcf|vcf[.]gz|bcf)$", file)) {
    if (grepl("[.]bcf$", file)) c("--bcf", file) else c("--vcf", file)
} else if (grepl("[.]bgen$", file)) {
    # As in UK Biobank and in files of imputation servers, the first allele is the reference
    c("--bgen", file, "ref-first", "--sample", sub("[.]bgen$", ".sample", file))
} else if (grepl("[.]bed$", file)) {
    c("--bfile", sub("[.]bed$", "", file))
} else {
    c("--pfile", if (file.exists(sub("[.]pgen$", ".pvar.zst", file))) c(sub("[.]pgen$", "", file), "vzs") else sub("[.]pgen$", "", file))
}
# The dosages of imputed variants are used if the file has them
if (source[1] == "--vcf") {
    head <- system(paste("(gzip -cdf", shQuote(file), "2>/dev/null || cat", shQuote(file), ") | head -n 5000 | grep '^##FORMAT=<ID=DS,' | head -n 1"), intern = TRUE)
    if (length(head)) source <- c(source, "dosage=DS")
}
plink(source, "--make-just-psam", "--out", "all")
known <- fread("all.psam", colClasses = "character")
names(known)[1] <- sub("^#", "", names(known)[1])
if (!("FID" %in% names(known))) known[, FID := "0"]
known <- known[IID %in% people[["genotype_id"]]]
if (anyDuplicated(known[["IID"]])) fail("In the genotypes, ", sum(duplicated(known[["IID"]])), " IDs belong to several people of different families. Give everybody an ID of their own.")
fwrite(known[, .(`#FID` = FID, IID)], "wanted.txt", sep = "\t", quote = FALSE)
found <- people[["genotype_id"]] %in% known[["IID"]]
if (!any(found)) fail("No ID of the genotypes is the subject_id of a sample. Give a table with the columns genotype_id and subject_id with --genotype_samples.")
note(sum(found), " of ", length(found), " people with proteins have genotypes")
if (sum(found) < MIN_PEOPLE) finish("not_possible", paste0("Only ", sum(found), " people have proteins and genotypes. At least ", MIN_PEOPLE, " are needed."))

# One ID for each variant, from its position and its alleles. Only autosomes and variants with two alleles. The family IDs are not needed
plink(source, "--keep", "wanted.txt", "--allow-extra-chr", "--autosome", "--max-alleles", "2", "--set-all-var-ids", "'@:#:$r:$a'", "--new-id-max-allele-len", "50", "truncate", "--rm-dup", "exclude-all", "--make-pgen", "psam-cols=sex", "--sort-vars", "--out", "one")
before <- lines_of("one.pvar")
twice <- sub("^.* ([0-9]+) variants? removed.*$", "\\1", grep("^--rm-dup: .* removed", readLines("one.log"), value = TRUE))
if (length(twice) && twice != "0") note(twice, " variants are left out, because the file has several rows with the same position and alleles")
plink("--pfile", "one", "--geno", "0.1", "--make-pgen", "--out", "two")
plink("--pfile", "two", "--mind", MISSING_PERSON, "--make-pgen", "--out", "three")
removed <- lines_of("three.mindrem.id")
if (removed) note(removed, " people are left out, because more than ", 100 * MISSING_PERSON, "% of their genotypes are missing")
if (sum(found) - removed < MIN_PEOPLE) finish("not_possible", paste0("Only ", sum(found) - removed, " people have proteins and good genotypes. At least ", MIN_PEOPLE, " are needed."))
plink("--pfile", "three", "--geno", MISSING_VARIANT, "--mac", MIN_COUNT, "--hwe", HARDY, "midp", "--make-pgen", "psam-cols=fid,sex", "--out", PREFIX) # regenie needs the family ID and the sex
left <- lines_of(paste0(PREFIX, ".pvar"))
if (!left) finish("not_possible", "No variant passed the quality control.")
note(left, " of ", before, " variants are used. The others are rare (fewer than ", MIN_COUNT, " copies), have more than ", 100 * MISSING_VARIANT, "% missing genotypes, or do not fit the Hardy-Weinberg equilibrium (P below ", HARDY, ")")

# Independent variants, for the relatives, the ancestry and the first step of regenie
plink("--pfile", PREFIX, "--indep-pairwise", "1000kb", "1", "0.1", "--out", "independent")
plink("--pfile", PREFIX, "--extract", "independent.prune.in", "--make-king-table", "--king-table-filter", RELATED, "--out", "king")
king <- fread("king.kin0")
same <- sum(king[["KINSHIP"]] > SAME)
if (same) note(same, " pairs of people have the same genotypes. They are identical twins, or one person or sample was listed twice")
if (nrow(king) > same) note(nrow(king) - same, " pairs of people are related (second degree or closer). regenie accounts for this")
count <- sum(found) - removed
components <- min(COMPONENTS, floor(count / 20))
independent <- lines_of("independent.prune.in")
covariates <- fread(option("covariates"), colClasses = list(character = 1:2))
if (independent > 4 * components) {
    plink("--pfile", PREFIX, "--extract", "independent.prune.in", "--pca", components, if (count > 5000) "approx", "--out", "pca")
    pca <- fread("pca.eigenvec")
    names(pca)[1] <- sub("^#", "", names(pca)[1])
    covariates <- merge(covariates, pca[, c("IID", paste0("PC", seq_len(components))), with = FALSE][, IID := as.character(IID)], by = "IID", sort = FALSE)
    note(components, " principal components of the genotypes are covariates, because groups of different ancestry differ in variants and in proteins")
} else {
    note("Too few independent variants (", independent, ") for principal components. Differences in ancestry are not removed")
}
setcolorder(covariates, c("FID", "IID"))
fwrite(covariates[IID %in% fread(paste0(PREFIX, ".psam"), colClasses = "character")[["IID"]]], paste0(PREFIX, "_covariates.tsv"), sep = "\t", na = "NA", quote = FALSE)

# regenie builds a model of the whole genome in its first step and needs fewer variants for it
plink("--pfile", PREFIX, "--indep-pairwise", "1000kb", "1", "0.9", "--out", "model")
plink("--pfile", PREFIX, "--extract", "model.prune.in", "--make-pgen", "psam-cols=fid,sex", "--out", paste0(PREFIX, "_model"))
finish("done", paste0(count, " people and ", left, " variants are used."))
