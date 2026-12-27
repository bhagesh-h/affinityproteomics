#!/usr/bin/env Rscript
#
# Groups of proteins that rise and fall together (WGCNA), and a score per sample for each group.
#   modules     found without looking at any trait. Only groups that are found again in random halves of the samples are kept
#   eigenvalue  the first principal component of a group, one number per sample, tested like a protein
#

suppressPackageStartupMessages(library(SummarizedExperiment))

given <- commandArgs(TRUE)
starts <- grep("^--", given)
args <- lapply(seq_along(starts), function(i) given[seq_len(length(given)) > starts[i] & seq_len(length(given)) < c(starts, length(given) + 1)[i + 1]])
names(args) <- sub("^--", "", given[starts])
number <- function(name, default) if (length(args[[name]])) as.numeric(args[[name]]) else default
PREFIX <- args[["prefix"]]
MIN_SAMPLES <- number("min_samples", 50)
MIN_SIZE <- number("min_size", 10)
MIN_MEMBER <- 0.5 # smallest correlation of a protein with its group
MIN_STABLE <- 0.5 # share of the pairs of a group that must be together again in random halves
MAX_BELOW <- 25
SPLITS <- 20
write_tsv <- function(table, name) {
    numbers <- vapply(table, is.double, logical(1))
    table[numbers] <- lapply(table[numbers], function(x) ifelse(is.na(x), NA, formatC(x, digits = 6, format = "g", width = 1)))
    write.table(table, paste0(PREFIX, name), sep = "\t", quote = FALSE, row.names = FALSE, na = "")
}
empty <- function(names) as.data.frame(setNames(rep(list(character()), length(names)), names))
finish <- function(note, members = empty(c("feature_id", "assay", "module", "membership")), modules = empty(c("module", "proteins", "stability", "kept", "red_cell_correlation", "red_cell_p", "top_proteins")), scores = empty(c("sample", "module"))) {
    write_tsv(members, "_members.tsv")
    write_tsv(modules, "_modules.tsv")
    write_tsv(scores, "_module_scores.tsv")
    writeLines(note, paste0(PREFIX, "_modules_note.txt"))
    message(PREFIX, ": ", note)
    quit(status = 0)
}

object <- readRDS(args[["experiment"]])
values <- assay(object, "npx")
info <- as.data.frame(colData(object))
features <- as.data.frame(rowData(object))
keep <- colSums(!is.na(values)) > 0.5 * nrow(values)
values <- values[, keep, drop = FALSE]
info <- info[keep, ]
# A person counts once, otherwise the groups describe people and not proteins
subject <- info[["subject_id"]]
first <- if (is.null(subject)) rep(TRUE, nrow(info)) else !duplicated(subject) | !nzchar(subject) | is.na(subject)
below <- features[["percent_below_lod"]]
values <- values[rowMeans(is.na(values)) < 0.1 & !(below > MAX_BELOW & !is.na(below)), , drop = FALSE]
if (sum(first) < MIN_SAMPLES) finish(paste0("Not calculated: ", sum(first), " people are too few (at least ", MIN_SAMPLES, ")"))
if (nrow(values) < 3 * MIN_SIZE) finish(paste0("Not calculated: ", nrow(values), " well detected assays are too few"))
values <- t(apply(values, 1, function(x) ifelse(is.na(x), median(x, na.rm = TRUE), x)))
# Dataset and plate make proteins rise and fall together as well. Their part is removed first
technical <- lapply(c("dataset", "plate"), function(name) info[[name]])
technical <- technical[vapply(technical, function(x) length(unique(x)) > 1 && min(table(x)) > 1, logical(1))]
if (length(technical)) {
    design <- model.matrix(~., data.frame(lapply(setNames(technical, paste0("t", seq_along(technical))), factor)))
    size <- lm.fit(design, t(values))[["coefficients"]][-1, , drop = FALSE]
    size[is.na(size)] <- 0 # a plate that belongs to one dataset only adds nothing
    values <- values - t(design[, -1, drop = FALSE] %*% size)
}
values <- values[apply(values[, first, drop = FALSE], 1, sd) > 1e-8, , drop = FALSE]
# The groups are found with one sample of each person. All samples get a score later
everybody <- values
values <- values[, first, drop = FALSE]

# Signed network with biweight midcorrelation, so that single extreme samples count less
adjacency_of <- function(x, power) ((1 + WGCNA::bicor(t(x), maxPOutliers = 0.1)) / 2)^power
choose_power <- function(x) {
    candidates <- 6:20
    correlation <- WGCNA::bicor(t(x), maxPOutliers = 0.1)
    table <- suppressWarnings(WGCNA::pickSoftThreshold.fromSimilarity((1 + correlation) / 2, powerVector = candidates, verbose = 0))[["fitIndices"]]
    fit <- -sign(table[["slope"]]) * table[["SFT.R.sq"]]
    # The recommended power of a signed network is used if no power gives the expected form
    if (any(fit >= 0.8, na.rm = TRUE)) candidates[which(fit >= 0.8)[1]] else 12
}
groups_of <- function(x, power) {
    distance <- 1 - WGCNA::TOMsimilarity(adjacency_of(x, power), TOMType = "signed", verbose = 0)
    dimnames(distance) <- list(rownames(x), rownames(x))
    tree <- hclust(as.dist(distance), method = "average")
    label <- dynamicTreeCut::cutreeDynamic(tree, distM = distance, deepSplit = 2, pamStage = FALSE, minClusterSize = MIN_SIZE, verbose = 0)
    if (length(unique(label[label > 0])) > 1) invisible(capture.output(label <- suppressWarnings(suppressMessages(WGCNA::mergeCloseModules(t(x), label, cutHeight = 0.25, verbose = 0)))[["colors"]]))
    # Proteins that do not follow their group leave it, and groups that are too small then are dropped
    for (k in unique(label[label > 0])) {
        own <- which(label == k)
        first <- svd(scale(t(x[own, , drop = FALSE])), nu = 1, nv = 0)[["u"]][, 1]
        label[own[abs(cor(t(x[own, , drop = FALSE]), first)) < MIN_MEMBER]] <- 0
        if (sum(label == k) < MIN_SIZE) label[label == k] <- 0
    }
    label
}
invisible(capture.output(power <- choose_power(values)))
label <- groups_of(values, power)
if (!any(label > 0)) finish("No group of proteins was found")

# Is the group found again in random halves of the samples?
set.seed(1)
found <- sort(unique(label[label > 0]))
together <- matrix(0, SPLITS, length(found))
for (i in seq_len(SPLITS)) {
    half <- values[, sample(ncol(values), ceiling(ncol(values) / 2)), drop = FALSE]
    again <- if (all(apply(half, 1, mad) > 0)) groups_of(half, power) else groups_of(half + 1e-9 * seq_len(nrow(half)), power)
    for (k in seq_along(found)) {
        own <- table(again[label == found[k] & again > 0])
        size <- sum(label == found[k])
        together[i, k] <- sum(choose(own, 2)) / choose(size, 2)
    }
}
stability <- colMeans(together)
order <- order(-tabulate(match(label, found)))
names <- setNames(paste0("M", seq_along(found)), found[order])
eigen <- vapply(found, function(k) {
    x <- scale(t(values[label == k, , drop = FALSE]))
    all <- scale(t(everybody[label == k, , drop = FALSE]), attr(x, "scaled:center"), attr(x, "scaled:scale"))
    weight <- svd(x, nu = 0, nv = 1)[["v"]][, 1]
    score <- as.numeric(all %*% weight) * sign(cor(as.numeric(x %*% weight), rowMeans(x)))
    (score - mean(score[first])) / sd(score[first])
}, numeric(ncol(everybody)))
colnames(eigen) <- names[as.character(found)]
member <- vapply(seq_len(nrow(values)), function(i) if (label[i] == 0) NA_real_ else cor(values[i, ], eigen[first, names[as.character(label[i])]]), numeric(1))
members <- data.frame(features[match(rownames(values), features[["feature_id"]]), c("feature_id", "uniprot", "assay")], module = ifelse(label == 0, "", names[as.character(label)]), membership = member)
members <- members[order(members[["module"]] == "", nchar(members[["module"]]), members[["module"]], -members[["membership"]], members[["feature_id"]], method = "radix"), ]
# Broken red blood cells make a group of their own, which is not biology of the people
red_cells <- suppressWarnings(as.numeric(info[["red_cell_score"]]))[first]
red_cell_link <- function(score) {
    ok <- is.finite(red_cells)
    if (sum(ok) < 10 || sd(red_cells[ok]) == 0) return(c(NA_real_, NA_real_))
    test <- suppressWarnings(cor.test(score[first][ok], red_cells[ok], method = "spearman", exact = FALSE))
    c(test[["estimate"]], test[["p.value"]])
}
modules <- do.call(rbind, lapply(order, function(k) {
    own <- members[members[["module"]] == names[as.character(found[k])], ]
    link <- red_cell_link(eigen[, own[["module"]][1]])
    data.frame(module = own[["module"]][1], proteins = nrow(own), stability = stability[k], kept = if (stability[k] >= MIN_STABLE) "yes" else "no", red_cell_correlation = link[1], red_cell_p = link[2], top_proteins = paste(head(own[["assay"]], 5), collapse = ", "))
}))
good <- modules[["module"]][modules[["kept"]] == "yes"]
if (length(good)) {
    # The same columns as the values of the proteins, so that the same models can be used
    rows <- expand.grid(sample = seq_len(nrow(info)), module = good, stringsAsFactors = FALSE)
    long <- data.frame(
        dataset = info[["dataset"]][rows[["sample"]]], sample_id = info[["sample_id"]][rows[["sample"]]], sample_type = "SAMPLE", assay_type = "assay", feature_id = rows[["module"]], uniprot = rows[["module"]],
        assay = rows[["module"]], panel = "protein groups", plate_id = info[["plate"]][rows[["sample"]]], value = eigen[cbind(rows[["sample"]], match(rows[["module"]], colnames(eigen)))], unit = "SD", below_lod = NA, lod = NA_real_, use = TRUE
    )
    arrow::write_parquet(long, paste0(PREFIX, "_module_scores.parquet"))
}
finish(
    paste0(length(good), " of ", nrow(modules), " groups were found again in random halves of the samples"), members, modules,
    if (length(good)) data.frame(info[c("sample", "dataset", "sample_id")], eigen[, good, drop = FALSE]) else empty(c("sample", "module"))
)
