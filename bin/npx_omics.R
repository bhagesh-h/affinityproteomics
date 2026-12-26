#!/usr/bin/env Rscript
#
# Connects the proteins with other data of the same people, for example RNA, methylation or metabolites.
#   people   who has which data
#   blocks   one table for each kind of data, on a log scale, with the features that vary most
#   pairs    protein and RNA (or methylation) of the same gene, adjusted for the covariates
#   swaps    does the RNA of a person fit to the proteins of the same person?
#

source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "npx_common.R"))
FDR <- as.numeric(option("fdr", "0.05"))
MOST <- as.integer(option("max_features", "2000"))
SMALLEST <- 15 # people with all kinds of data
blocks <- jsonlite::fromJSON(option("blocks"), simplifyVector = FALSE)
finish <- function(status, reason, results = list(), facts = list()) {
    empty <- list(people = "data", pairs = c("data", "gene"), swaps = "sample")
    for (name in names(empty)) write_tsv(if (is.null(results[[name]])) as.data.frame(setNames(rep(list(character()), length(empty[[name]])), empty[[name]])) else results[[name]], paste0("_omics_", name, ".tsv"))
    writeLines(jsonlite::toJSON(c(list(analysis = option("analysis"), status = status, reason = reason, notes = as.list(notes)), facts), auto_unbox = TRUE, null = "null", digits = 6, pretty = TRUE), paste0(PREFIX, "_omics.json"))
    message(PREFIX, ": ", status, if (nzchar(reason)) paste0(", ", reason))
    quit(status = 0)
}

# --- people ---------------------------------------------------------------------------------------------

protein <- as.matrix(read.delim(option("matrix"), row.names = 1, check.names = FALSE, quote = "", colClasses = c(feature_id = "character")))
features <- read.delim(option("features"), quote = "", colClasses = c(feature_id = "character"))
samples <- read.delim(option("samples"), quote = "", check.names = FALSE, colClasses = "character")
samples <- samples[match(colnames(protein), samples[["sample"]]), ]
load_block <- function(block) {
    path <- file.path(option("folder"), block[["file"]])
    table <- read.delim(path, sep = if (grepl("[.]csv([.]gz)?$", path)) "," else "\t", check.names = FALSE, quote = "\"", colClasses = "character")
    column <- if (is.null(block[["sample_column"]])) "subject_id" else block[["sample_column"]]
    if (!(column %in% names(samples))) finish("skipped", paste0("the sample table has no column '", column, "' for the data '", block[["name"]], "'"))
    gene <- if ("gene" %in% names(table)) table[["gene"]] else table[[1]]
    keys <- samples[[column]]
    found <- which(keys %in% setdiff(names(table)[-1], "gene"))
    if (anyDuplicated(keys[found])) finish("skipped", paste0("several samples have the same '", column, "', so it is not clear which one belongs to the data '", block[["name"]], "'. Use a column with one value for each sample in 'sample_column'"))
    if (!length(found)) finish("skipped", paste0("no column of the data '", block[["name"]], "' has the name of a sample in '", column, "'"))
    values <- vapply(keys[found], function(key) numeric_or_na(table[[key]]), numeric(nrow(table)))
    dimnames(values) <- list(make.unique(table[[1]]), samples[["sample"]][found])
    if (!isTRUE(as.logical(block[["is_log_scale"]]))) {
        if (any(values < 0, na.rm = TRUE)) finish("skipped", paste0("the data '", block[["name"]], "' have negative values, so they are already on a log scale. Set 'is_log_scale' to true"))
        smallest <- min(values[values > 0], na.rm = TRUE)
        values <- log2(values + smallest)
        note("'", block[["name"]], "' was changed to the log2 scale")
    }
    keep <- rowMeans(is.na(values)) <= 0.2 & apply(values, 1, sd, na.rm = TRUE) %in% c(0, NA) == FALSE
    if (sum(!keep)) note(sum(!keep), " of ", length(keep), " features of '", block[["name"]], "' have no differences or too few values, and are not used")
    list(name = block[["name"]], type = block[["type"]], values = values[keep, , drop = FALSE], gene = toupper(gene[keep]))
}
others <- lapply(blocks, load_block)
names(others) <- vapply(others, `[[`, "", "name")
in_all <- Reduce(intersect, lapply(others, function(block) colnames(block[["values"]])), colnames(protein))
people <- data.frame(data = c("proteins", names(others)), type = c("protein", vapply(others, `[[`, "", "type")), features = c(nrow(protein), vapply(others, function(b) nrow(b[["values"]]), 0L)), samples = c(ncol(protein), vapply(others, function(b) ncol(b[["values"]]), 0L)), in_all = length(in_all))
if (length(in_all) < SMALLEST) finish("skipped", paste0("only ", length(in_all), " samples have all kinds of data, and at least ", SMALLEST, " are needed"), list(people = people))
if (length(in_all) < 50) note("Only ", length(in_all), " samples have all kinds of data. Shared patterns are only reliable with larger numbers")

# --- one table for each kind of data --------------------------------------------------------------------------

# A kind of data with many features must not win only because of their number
write_block <- function(name, values) {
    spread <- apply(values, 1, sd, na.rm = TRUE)
    values <- values[order(-spread, rownames(values), method = "radix")[seq_len(min(MOST, nrow(values)))], , drop = FALSE]
    out <- gzfile(paste0(PREFIX, "_block_", name, ".tsv.gz"), "w")
    write.table(cbind(feature = rownames(values), as.data.frame(signif(values, 6), check.names = FALSE)), out, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
    close(out)
}
labels <- make.unique(ifelse(nzchar(features[["assay"]]), features[["assay"]], features[["feature_id"]])[match(rownames(protein), features[["feature_id"]])])
usable <- rowMeans(is.na(protein)) <= 0.2 & !(apply(protein, 1, sd, na.rm = TRUE) %in% c(0, NA))
write_block("proteins", `rownames<-`(protein, labels)[usable, , drop = FALSE])
for (block in others) write_block(block[["name"]], block[["values"]])
# All genes of the RNA, for the activity of cytokines and pathways
for (block in others[vapply(others, function(block) block[["type"]] == "rna", TRUE)]) {
    out <- gzfile(paste0("rna_", block[["name"]], ".tsv.gz"), "w")
    write.table(cbind(feature = rownames(block[["values"]]), gene = block[["gene"]], as.data.frame(signif(block[["values"]], 6), check.names = FALSE)), out, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
    close(out)
}

# --- the same gene ----------------------------------------------------------------------------------------------

cells <- grep("^cell_", names(samples), value = TRUE)
wanted <- intersect(c("age", "sex", "reported_sex", cells, as.character(unlist(strsplit(option("covariates", ""), ",")))), names(samples))
filled <- complete_columns(samples, wanted)
if (!length(cells)) note("The sample table has no columns with the shares of the blood cells (cell_...). RNA and methylation in blood depend strongly on them, so a pair can agree only because the mixture of cells differs between people")
genes <- strsplit(toupper(features[["assay"]][match(rownames(protein), features[["feature_id"]])]), "[_;, ]+")
pair_table <- function(block) {
    sample <- colnames(block[["values"]])
    index <- do.call(rbind, lapply(which(usable), function(i) {
        at <- which(block[["gene"]] %in% genes[[i]] & nzchar(block[["gene"]]))
        if (length(at)) data.frame(i = i, at = at)
    }))
    if (is.null(index)) return(NULL)
    # Several visits of one person are no independent proof, the first one counts
    first <- first_of_person(sample, samples)
    if (length(first) < length(sample)) note(length(sample) - length(first), " further samples of the same people are not used to compare proteins with '", block[["name"]], "'")
    Z <- design_of(samples[match(first, samples[["sample"]]), , drop = FALSE], filled)
    a <- ranks_left(protein[index[["i"]], first, drop = FALSE], Z)
    b <- ranks_left(block[["values"]][index[["at"]], first, drop = FALSE], Z)
    out <- do.call(rbind, lapply(seq_len(nrow(index)), function(k) {
        ok <- !is.na(a[k, ]) & !is.na(b[k, ])
        n <- sum(ok)
        r <- if (n >= SMALLEST) suppressWarnings(cor(a[k, ok], b[k, ok])) else NA_real_
        data.frame(samples = n, correlation = r, p = p_of_correlation(r, n, ncol(Z)))
    }))
    out <- cbind(data.frame(data = block[["name"]], type = block[["type"]], gene = block[["gene"]][index[["at"]]], protein = labels[index[["i"]]], feature = rownames(block[["values"]])[index[["at"]]]), out)
    out[["fdr"]] <- p.adjust(out[["p"]], "BH")
    out[["agreement"]] <- ifelse(is.na(out[["fdr"]]), NA, ifelse(out[["fdr"]] >= FDR, "not shown", ifelse(out[["correlation"]] > 0, "rise and fall together", "opposite")))
    # The row names stay, they lead back to the rows of both tables of values
    out <- out[order(out[["p"]], out[["gene"]], method = "radix"), ]
    attr(out, "a") <- protein[index[["i"]], sample, drop = FALSE]
    attr(out, "b") <- block[["values"]][index[["at"]], , drop = FALSE]
    out
}
pairs <- lapply(others, pair_table)

# --- samples that do not fit -----------------------------------------------------------------------------------------

# The pairs that agree best are used. Every sample is compared with the RNA of everybody. The values are used as they are:
# the age and sex of a swapped sample belong to somebody else, and ranks hide the unusual values that make a person recognisable
swap_table <- function(name) {
    table <- pairs[[name]]
    if (is.null(table) || others[[name]][["type"]] != "rna") return(NULL)
    good <- which(table[["fdr"]] < FDR & table[["correlation"]] > 0.3)
    good <- head(good[!duplicated(table[["protein"]][good])], 50)
    if (length(good) < 10) {
        note("Fewer than 10 pairs of protein and RNA agree well in '", name, "', so swapped samples cannot be found")
        return(NULL)
    }
    order <- as.integer(rownames(table))[good]
    z <- function(m) t(scale(t(m)))
    a <- z(attr(table, "a")[order, , drop = FALSE])
    b <- z(attr(table, "b")[order, , drop = FALSE])
    a[is.na(a)] <- 0
    b[is.na(b)] <- 0
    count <- ncol(a)
    # How well does the RNA of each sample (column) fit to the proteins of everybody (row)? A logarithm of the likelihood
    r <- pmin(pmax(rowSums(a * b) / (count - 1), 0), 0.95)
    left <- 1 - r^2
    fit <- vapply(seq_len(count), function(k) colSums(-(b[, k] - r * a)^2 / (2 * left)), numeric(count))
    # Pairs that say the same count once
    size <- eigen(cor(t((b - r * a) / sqrt(left))), symmetric = TRUE, only.values = TRUE)[["values"]]
    fit <- fit * sum(size)^2 / sum(size^2) / length(size)
    own <- diag(fit)
    # Other samples of the same person look alike, so they are no evidence for a swap
    sample <- colnames(others[[name]][["values"]])
    at <- match(sample, samples[["sample"]])
    who <- if (is.null(samples[["subject_id"]])) sample else ifelse(nzchar(samples[["subject_id"]][at]), samples[["subject_id"]][at], sample)
    fit[outer(who, who, "==") & !diag(count)] <- -Inf
    # A swap must be 100 times more likely than no swap, after counting how many swaps are possible
    best <- max.col(t(fit), ties.method = "first")
    me <- seq_len(count)
    gain <- fit[cbind(best, me)] - own
    both <- gain + fit[cbind(me, best)] - own[best]
    swapped <- best != me & best[best] == me & both > log(count * (count - 1) / 2) + log(100)
    alone <- best != me & !swapped & gain > log(count) + log(100)
    alike <- suppressWarnings(cor(a, b))
    data.frame(sample = sample, data = name, pairs = length(good), agreement = diag(alike), best_match = sample[best], agreement_with_best = alike[cbind(best, me)], evidence = ifelse(swapped, both, gain) / log(10), status = ifelse(swapped, "probably swapped", ifelse(alone, "does not fit", "ok")))
}
swaps <- do.call(rbind, lapply(names(others), swap_table))
if (!is.null(swaps) && any(swaps[["status"]] == "probably swapped")) note(sum(swaps[["status"]] == "probably swapped"), " samples were probably swapped between the proteins and the RNA. They are not changed. Look at the table and correct the names")
all_pairs <- do.call(rbind, lapply(pairs, function(table) if (!is.null(table)) as.data.frame(table)))
tested <- if (is.null(all_pairs)) 0 else sum(!is.na(all_pairs[["p"]]))
agree <- if (tested) sum(all_pairs[["agreement"]] %in% "rise and fall together") else 0
note("Proteins in plasma come from many tissues, and RNA from blood cells only. No agreement does not mean that one of the values is wrong")
finish("done", "", list(people = people, pairs = all_pairs, swaps = swaps), list(samples = length(in_all), pairs = tested, agree = agree, adjusted_for = as.list(filled), sentence = if (tested) paste0(agree, " of ", tested, " pairs of a protein and another value of the same gene rise and fall together.") else "No protein has a value of the same gene in the other data."))
