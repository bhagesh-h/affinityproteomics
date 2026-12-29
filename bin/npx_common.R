# Shared by the scripts that need one row for each person: arguments, tables, and the matched values and samples of a model

given <- commandArgs(TRUE)
starts <- grep("^--", given)
args <- lapply(seq_along(starts), function(i) given[seq_len(length(given)) > starts[i] & seq_len(length(given)) < c(starts, length(given) + 1)[i + 1]])
names(args) <- sub("^--", "", given[starts])
option <- function(name, default = NULL) if (length(args[[name]])) args[[name]] else default
CPUS <- as.integer(option("cpus", "1"))
PREFIX <- option("prefix")
write_tsv <- function(table, name) {
    numbers <- vapply(table, is.double, logical(1))
    table[numbers] <- lapply(table[numbers], function(x) ifelse(is.na(x), NA, formatC(x, digits = 6, format = "g", width = 1)))
    write.table(table, paste0(PREFIX, name), sep = "\t", quote = FALSE, row.names = FALSE, na = "")
}
# 95% interval of a result of repeated cross-validation, from the results of the single folds. The training people of the folds are
# mostly the same, so the folds agree more than new studies would. The second part of the sum corrects this (Nadeau and Bengio 2003,
# https://doi.org/10.1023/A:1024068626366). Drawing the predicted people again would leave this out, and the interval would be too narrow
interval_of_folds <- function(value, folds, number, range = c(-Inf, Inf)) {
    folds <- folds[is.finite(folds)]
    if (length(folds) < 2) return(c(NA_real_, NA_real_))
    half <- qt(0.975, length(folds) - 1) * sqrt((1 / length(folds) + 1 / (number - 1)) * var(folds))
    pmin(pmax(value + c(-half, half), range[1]), range[2])
}
# Work with random numbers on several CPUs. Each piece has its own start value, so the number of CPUs does not change the results
in_parallel <- function(pieces, work, cpus) {
    starts <- sample.int(.Machine[["integer.max"]], length(pieces))
    before <- get(".Random.seed", globalenv())
    on.exit(assign(".Random.seed", before, globalenv()))
    parallel::mclapply(seq_along(pieces), function(k) {
        set.seed(starts[k])
        work(pieces[[k]])
    }, mc.cores = cpus)
}
numeric_or_na <- function(x) suppressWarnings(as.numeric(x))
notes <- character()
note <- function(...) notes <<- c(notes, paste0(...))

# Values that passed the quality control
load_values <- function(paths) {
    columns <- c("dataset", "sample_id", "sample_type", "assay_type", "platform", "feature_id", "uniprot", "assay", "value", "below_lod", "use")
    data <- do.call(rbind, lapply(paths, function(path) as.data.frame(arrow::read_parquet(path, col_select = tidyselect::any_of(columns)))))
    data <- data[data[["use"]] & data[["sample_type"]] == "SAMPLE" & data[["assay_type"]] == "assay" & !is.na(data[["value"]]), ]
    data[["key"]] <- paste(data[["dataset"]], data[["sample_id"]], sep = "|")
    data
}
# Samples of the model with every column that is needed. Everybody counts once
load_people <- function(paths, keys, model, needed) {
    parts <- lapply(paths, function(path) {
        table <- utils::read.delim(path, colClasses = "character", check.names = FALSE, quote = "\"")
        table[!duplicated(names(table))]
    })
    all_names <- unique(unlist(lapply(parts, names)))
    people <- do.call(rbind, lapply(parts, function(part) {
        part[setdiff(all_names, names(part))] <- ""
        part[all_names]
    }))
    people[["key"]] <- paste(people[["dataset"]], people[["sample_id"]], sep = "|")
    people <- people[people[["key"]] %in% keys & !duplicated(people[["key"]]), ]
    if (!is.null(model[["subset"]])) {
        wanted <- as.character(unlist(c(model[["subset"]][["equals"]], model[["subset"]][["in"]])))
        column <- people[[model[["subset"]][["column"]]]]
        people <- people[column %in% wanted | tolower(column) %in% tolower(wanted), ]
    }
    complete <- Reduce(`&`, lapply(needed, function(name) nzchar(people[[name]]) & !is.na(people[[name]])), rep(TRUE, nrow(people)))
    if (any(!complete)) note(sum(!complete), " of ", nrow(people), " samples are not used, because a value that the model needs is missing")
    people <- people[complete, ]
    person <- if (is.null(people[["subject_id"]])) people[["key"]] else ifelse(nzchar(people[["subject_id"]]), people[["subject_id"]], people[["key"]])
    if (anyDuplicated(person)) note(sum(duplicated(person)), " further samples of the same people are not used, for example bridge samples")
    people <- people[!duplicated(person), ]
    rownames(people) <- NULL
    people
}
# Numbers stay numbers, texts become one column for each further level. Columns without any difference are left out
design_of <- function(people, names, rows = rep(TRUE, nrow(people))) {
    Z <- matrix(0, nrow(people), 0)
    for (name in names) {
        x <- numeric_or_na(people[[name]])
        if (!anyNA(x)) {
            Z <- cbind(Z, matrix(x, dimnames = list(NULL, name)))
        } else {
            f <- factor(people[[name]])
            if (nlevels(f) > 1) Z <- cbind(Z, `colnames<-`(model.matrix(~f)[, -1, drop = FALSE], paste0(name, ": ", levels(f)[-1])))
        }
    }
    Z[, apply(Z[rows, , drop = FALSE], 2, sd) > 0, drop = FALSE]
}
# One assay for each protein, the one with the fewest values below the limit of detection
one_assay <- function(data) {
    known <- data[!duplicated(data[["feature_id"]]), c("feature_id", "uniprot", "assay")]
    low <- tapply(data[["below_lod"]] %in% TRUE, data[["feature_id"]], mean)
    known <- known[order(low[known[["feature_id"]]], known[["feature_id"]], method = "radix"), ]
    known[is.na(known[["uniprot"]]) | !duplicated(known[["uniprot"]]), ]
}
matrix_of <- function(data, people, known) {
    X <- matrix(NA_real_, nrow(people), nrow(known), dimnames = list(people[["key"]], known[["feature_id"]]))
    data <- data[data[["key"]] %in% people[["key"]] & data[["feature_id"]] %in% known[["feature_id"]], ]
    X[cbind(match(data[["key"]], people[["key"]]), match(data[["feature_id"]], known[["feature_id"]]))] <- data[["value"]]
    X
}
# Columns of the sample table without any gap, for example covariates
complete_columns <- function(samples, names) {
    names <- intersect(names, names(samples))
    names[vapply(names, function(name) all(nzchar(samples[[name]]) & !is.na(samples[[name]])), TRUE)]
}
# The first sample of each person. Several visits of one person are no independent proof
first_of_person <- function(sample, samples) {
    at <- match(sample, samples[["sample"]])
    person <- if (is.null(samples[["subject_id"]])) sample else ifelse(nzchar(samples[["subject_id"]][at]), samples[["subject_id"]][at], sample)
    sample[!duplicated(person)]
}
# What is left of the ranks of each row after the covariates
ranks_left <- function(values, Z) {
    Z <- cbind(1, Z)
    out <- values
    out[] <- NA_real_
    for (i in seq_len(nrow(values))) {
        ok <- !is.na(values[i, ])
        if (any(ok)) out[i, ok] <- lm.fit(Z[ok, , drop = FALSE], rank(values[i, ok]))[["residuals"]]
    }
    out
}
p_of_correlation <- function(r, n, covariates) {
    df <- n - 2 - covariates
    ifelse(is.na(r) | df < 1, NA_real_, 2 * pt(-abs(r * sqrt(pmax(df, 1) / (1 - pmin(r^2, 1 - 1e-12)))), pmax(df, 1)))
}
