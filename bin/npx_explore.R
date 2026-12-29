#!/usr/bin/env Rscript
#
# Builds the data object of an analysis and shows what the samples differ by.
#   SummarizedExperiment   all values with the sample and protein tables, for further work in R
#   export                 the same as plain tables, for example for nf-core/differentialabundance
#   principal components   the main directions in which samples differ, and which traits they follow
#   variancePartition      share of the differences of each protein that each trait explains
# The last part is slow with many people. It is a run of its own, with --experiment, so that nothing has to wait for it.
#

suppressPackageStartupMessages(library(SummarizedExperiment))

given <- commandArgs(TRUE)
starts <- grep("^--", given)
args <- lapply(seq_along(starts), function(i) given[seq_len(length(given)) > starts[i] & seq_len(length(given)) < c(starts, length(given) + 1)[i + 1]])
names(args) <- sub("^--", "", given[starts])
CPUS <- if (length(args[["cpus"]])) as.integer(args[["cpus"]]) else 1L
PREFIX <- args[["prefix"]]
MAX_BELOW <- 25 # percent below the LOD. Assays with more of them show mainly noise in the principal components
write_tsv <- function(table, name) {
    numbers <- vapply(table, is.double, logical(1))
    table[numbers] <- lapply(table[numbers], function(x) ifelse(is.na(x), NA, formatC(x, digits = 6, format = "g", width = 1)))
    write.table(table, paste0(PREFIX, name), sep = "\t", quote = FALSE, row.names = FALSE, na = "")
}
read_tables <- function(paths) {
    parts <- lapply(paths, function(path) {
        table <- utils::read.delim(path, colClasses = "character", check.names = FALSE, quote = "\"")
        table[!duplicated(names(table))]
    })
    all <- unique(unlist(lapply(parts, names)))
    do.call(rbind, lapply(parts, function(part) {
        part[setdiff(all, names(part))] <- ""
        part[all]
    }))
}

if (length(args[["experiment"]])) {
    object <- readRDS(args[["experiment"]])
    npx <- assay(object, "npx")
    info <- as.data.frame(colData(object), optional = TRUE)
    features <- as.data.frame(rowData(object), optional = TRUE)
    filled <- colSums(!is.na(npx)) > 0
} else {
    columns <- c("dataset", "sample_id", "sample_type", "assay_type", "feature_id", "uniprot", "assay", "panel", "block", "plate_id", "value", "below_lod", "use")
    data <- as.data.frame(arrow::read_parquet(args[["npx"]], col_select = dplyr::all_of(columns)))
    data <- data[data[["sample_type"]] == "SAMPLE" & data[["assay_type"]] == "assay", ]
    data[["value"]][!is.finite(data[["value"]])] <- NA
    data[["key"]] <- paste(data[["dataset"]], data[["sample_id"]], sep = "|")
    features <- data[!duplicated(data[["feature_id"]]), c("feature_id", "uniprot", "assay", "panel", "block")]
    features <- features[order(features[["feature_id"]], method = "radix"), ]
    keys <- sort(unique(data[["key"]]), method = "radix")
    wide <- function(values) {
        out <- matrix(NA_real_, nrow(features), length(keys), dimnames = list(features[["feature_id"]], keys))
        out[cbind(match(data[["feature_id"]], features[["feature_id"]]), match(data[["key"]], keys))] <- values
        out
    }
    used <- data[["use"]] & !is.na(data[["value"]])
    npx <- wide(ifelse(used, data[["value"]], NA))
    below <- wide(as.numeric(data[["below_lod"]]))
    features[["percent_below_lod"]] <- 100 * rowMeans(ifelse(is.na(npx), NA, below), na.rm = TRUE)
    features[["percent_below_lod"]][!is.finite(features[["percent_below_lod"]])] <- NA

    # Result of the quality control. An assay in several datasets gets the worst one
    if (length(args[["assay_qc"]])) {
        quality <- read_tables(args[["assay_qc"]])
        by <- factor(quality[["feature_id"]], features[["feature_id"]])
        order <- c("FAIL", "FLAG", "NOT_AVAILABLE", "PASS")
        features[["quality"]] <- order[tapply(match(quality[["status"]], order), by, min)]
        features[["quality_findings"]] <- unname(tapply(quality[["findings"]], by, function(x) paste(sort(unique(unlist(strsplit(x, "; "))), method = "radix"), collapse = "; ")))
        for (name in c("intra_cv", "inter_cv")) features[[name]] <- unname(tapply(suppressWarnings(as.numeric(quality[[name]])), by, function(x) if (all(is.na(x))) NA_real_ else max(x, na.rm = TRUE)))
    }

    # Sample table: identity, plate, what the user gave, and the results of the quality control
    # Some exports have no plate names
    plates <- if (all(is.na(data[["plate_id"]]))) data.frame(key = character(), plate_id = character(), feature_id = integer()) else aggregate(feature_id ~ key + plate_id, data, length)
    plates <- plates[order(plates[["key"]], -plates[["feature_id"]], plates[["plate_id"]]), ]
    info <- data[match(keys, data[["key"]]), c("key", "dataset", "sample_id")]
    info[["plate"]] <- plates[["plate_id"]][match(keys, plates[["key"]])]
    for (paths in list(args[["samples"]], args[["sample_qc"]])) {
        if (!length(paths)) next
        table <- read_tables(paths)
        at <- match(keys, paste(table[["dataset"]], table[["sample_id"]], sep = "|"))
        for (name in setdiff(names(table), names(info))) info[[name]] <- table[[name]][at]
    }
    rownames(info) <- keys
    names(info)[1] <- "sample"

    object <- SummarizedExperiment(
        assays = list(npx = npx, npx_all = wide(data[["value"]]), below_lod = below), colData = DataFrame(info, check.names = FALSE), rowData = DataFrame(features, row.names = features[["feature_id"]]),
        metadata = list(analysis = PREFIX, assays = c(npx = "values that are used", npx_all = "all values, also those that the quality control left out", below_lod = "1 if the value is below the limit of detection"))
    )
    saveRDS(object, paste0(PREFIX, "_experiment.rds"))
    filled <- colSums(!is.na(npx)) > 0
    write_tsv(data.frame(feature_id = features[["feature_id"]], npx[, filled, drop = FALSE], check.names = FALSE), "_matrix.tsv")
    write_tsv(info[filled, ], "_samples.tsv")
    write_tsv(features, "_features.tsv")
}

# --- well measured assays and useful traits ------------------------------------------------------------------------

SAME_COLUMNS <- c("component", "percent_of_variance", "assays", "all_assays", "nearest_component", "nearest_percent_of_variance", "correlation")
empty <- function(names) as.data.frame(setNames(rep(list(character()), length(names)), names))
stop_here <- function(reason) {
    if (length(args[["experiment"]])) {
        message(PREFIX, ": no share of the traits, ", reason)
        write_tsv(empty(c("feature_id", "assay")), "_variance.tsv")
    } else {
        message(PREFIX, ": no principal components, ", reason)
        write_tsv(empty(c("sample", "PC1", "PC2")), "_pca.tsv")
        write_tsv(empty(c("component", "trait", "percent_explained", "p", "fdr")), "_pca_traits.tsv")
        write_tsv(empty(SAME_COLUMNS), "_pca_stability.tsv")
    }
    quit(status = 0)
}
values <- npx[, filled, drop = FALSE]
info <- info[filled, ]
varies <- function(values) {
    spread <- apply(values, 1, sd, na.rm = TRUE)
    is.finite(spread) & spread > 0
}
standardised <- function(values) {
    scaled <- t(scale(t(values)))
    scaled[is.na(scaled)] <- 0
    scaled
}
all_values <- values[rowMeans(is.na(values)) < 0.1, , drop = FALSE]
all_values <- all_values[varies(all_values), , drop = FALSE]
poor <- features[["feature_id"]][features[["percent_below_lod"]] > MAX_BELOW & !is.na(features[["percent_below_lod"]])]
values <- all_values[!(rownames(all_values) %in% poor), , drop = FALSE]
if (ncol(values) < 10 || nrow(values) < 10) stop_here("fewer than 10 samples or 10 well detected assays")
scaled <- standardised(values)

traits <- unique(c("dataset", "plate", unlist(args[["traits"]])))
traits <- traits[traits %in% names(info)]
as_trait <- function(x) {
    x[!nzchar(x)] <- NA
    if (all(is.na(suppressWarnings(as.numeric(x))) == is.na(x)) && length(unique(na.omit(x))) > 2) as.numeric(x) else factor(x)
}
known <- lapply(setNames(traits, traits), function(name) as_trait(as.character(info[[name]])))
useful <- vapply(known, function(x) mean(!is.na(x)) >= 0.5 && length(unique(na.omit(x))) > 1 && (is.numeric(x) || nlevels(x) <= length(x) / 3), logical(1))
known <- known[useful]

# --- principal components ----------------------------------------------------------------------------------------

if (!length(args[["experiment"]])) {
    pca <- prcomp(t(scaled), rank. = min(10, dim(scaled) - 1))
    share <- 100 * pca[["sdev"]]^2 / sum(pca[["sdev"]]^2)
    scores <- pca[["x"]]
    # The sign of a component has no meaning. It is fixed, so that equal data give equal results
    scores <- sweep(scores, 2, ifelse(apply(scores, 2, function(x) x[which.max(abs(x))]) < 0, -1, 1), "*")
    rows <- do.call(rbind, lapply(names(known), function(name) do.call(rbind, lapply(seq_len(ncol(scores)), function(k) {
        fit <- lm(scores[, k] ~ known[[name]])
        f <- summary(fit)[["fstatistic"]]
        data.frame(component = paste0("PC", k), percent_of_variance = share[k], trait = name, percent_explained = 100 * summary(fit)[["r.squared"]], p = pf(f[1], f[2], f[3], lower.tail = FALSE), row.names = NULL)
    }))))
    if (!is.null(rows)) rows[["fdr"]] <- p.adjust(rows[["p"]], "BH")
    write_tsv(data.frame(info[c("sample", "dataset", "sample_id")], scores, check.names = FALSE), "_pca.tsv")
    write_tsv(if (is.null(rows)) empty(c("component", "trait", "percent_explained", "p", "fdr")) else rows, "_pca_traits.tsv")

    # Do the main directions stay the same with the assays that are often below the LOD?
    same <- empty(SAME_COLUMNS)
    if (nrow(all_values) > nrow(values)) {
        other <- prcomp(t(standardised(all_values)), rank. = min(10, dim(all_values) - 1))
        links <- abs(cor(scores, other[["x"]]))
        other_share <- 100 * other[["sdev"]]^2 / sum(other[["sdev"]]^2)
        same <- do.call(rbind, lapply(seq_len(min(3, ncol(scores))), function(k) {
            near <- which.max(links[k, ])
            data.frame(paste0("PC", k), share[k], nrow(values), nrow(all_values), paste0("PC", near), other_share[near], links[k, near])
        }))
        names(same) <- SAME_COLUMNS
    }
    write_tsv(same, "_pca_stability.tsv")
    quit(status = 0)
}

# --- share of each trait ---------------------------------------------------------------------------------------------

person <- if (!is.null(info[["subject_id"]]) && anyDuplicated(info[["subject_id"]][nzchar(info[["subject_id"]])])) factor(ifelse(nzchar(info[["subject_id"]]), info[["subject_id"]], colnames(values))) else NULL
parts <- known
if (!is.null(person) && nlevels(person) < nrow(info)) parts[["person"]] <- person
full <- Reduce(`&`, lapply(parts, function(x) !is.na(x)), rep(TRUE, nrow(info)))
# A trait that repeats the information of another one cannot get its own share
frame <- data.frame(row.names = colnames(values)[full])
for (name in names(parts)) {
    x <- droplevels(data.frame(x = parts[[name]][full]))[["x"]]
    if (length(unique(x)) < 2) next
    same <- vapply(frame, function(y) is.factor(x) && is.factor(y) && nlevels(interaction(x, y, drop = TRUE)) == max(nlevels(x), nlevels(y)) && !(name == "person"), logical(1))
    if (any(same)) {
        message("The trait ", name, " has no own share, because it overlaps completely with ", names(frame)[same][1])
        next
    }
    frame[[name]] <- if (is.numeric(x)) as.numeric(scale(x)) else x
}
if (ncol(frame) == 0 || sum(full) < 20) {
    write_tsv(empty(c("feature_id", "assay")), "_variance.tsv")
} else {
    plain <- paste0("t", seq_along(frame))
    labels <- names(frame)
    is_number <- vapply(frame, is.numeric, logical(1))
    names(frame) <- plain
    formula <- as.formula(paste("~", paste(ifelse(is_number, plain, paste0("(1|", plain, ")")), collapse = " + ")))
    complete <- scaled[, full, drop = FALSE]
    workers <- if (CPUS > 1) BiocParallel::MulticoreParam(CPUS, progressbar = FALSE) else BiocParallel::SerialParam()
    fit <- suppressMessages(suppressWarnings(variancePartition::fitExtractVarPartModel(complete, formula, frame, BPPARAM = workers, quiet = TRUE)))
    out <- 100 * as.matrix(as.data.frame(fit))
    colnames(out) <- c(labels, "unexplained")[match(colnames(out), c(plain, "Residuals"))]
    write_tsv(data.frame(features[match(rownames(out), features[["feature_id"]]), c("feature_id", "uniprot", "assay")], out, check.names = FALSE), "_variance.tsv")
    message(paste(colnames(out), round(apply(out, 2, median), 1), sep = " ", collapse = "%, "), "% (median share)")
}
