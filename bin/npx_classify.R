#!/usr/bin/env Rscript
#
# Do several kinds of data together separate two groups better than the best single one (DIABLO of mixOmics)?
# Everybody is predicted by a model that was made without them. The features are chosen again each time.
#

suppressPackageStartupMessages(library(mixOmics))
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "npx_common.R"))
FOLDS <- as.integer(option("folds", "5"))
REPEATS <- as.integer(option("repeats", "5"))
SIZES <- c(5, 15, 30) # features of each kind of data
SMALLEST <- 15 # people in the smaller group
set.seed(as.integer(option("seed", "1")))
model <- jsonlite::fromJSON(option("model"), simplifyVector = TRUE)
finish <- function(status, reason, performance = NULL, features = NULL, facts = list()) {
    write_tsv(if (is.null(performance)) data.frame(uses = character()) else performance, "_omics_performance.tsv")
    write_tsv(if (is.null(features)) data.frame(data = character()) else features, "_omics_features.tsv")
    writeLines(jsonlite::toJSON(c(list(analysis = option("analysis"), name = model[["name"]], question = model[["question"]], status = status, reason = reason, notes = as.list(notes)), facts), auto_unbox = TRUE, null = "null", digits = 6, pretty = TRUE), paste0(PREFIX, "_omics_groups.json"))
    message(PREFIX, ": ", status, if (nzchar(reason)) paste0(", ", reason))
    quit(status = 0)
}
paths <- sort(args[["blocks"]], method = "radix")
names(paths) <- sub("^.*_block_(.*)[.]tsv[.]gz$", "\\1", basename(paths))
blocks <- lapply(paths, function(path) t(as.matrix(read.delim(path, row.names = 1, check.names = FALSE, quote = ""))))
samples <- read.delim(option("samples"), quote = "", check.names = FALSE, colClasses = "character")
shared <- Reduce(intersect, lapply(blocks, rownames))
samples <- samples[match(shared, samples[["sample"]]), ]
if (!is.null(model[["subset"]])) samples <- samples[samples[[model[["subset"]][["column"]]]] %in% as.character(unlist(c(model[["subset"]][["equals"]], model[["subset"]][["in"]]))), ]
samples <- samples[!is.na(samples[[model[["trait"]]]]) & nzchar(samples[[model[["trait"]]]]), ]
if (!is.null(samples[["subject_id"]])) samples <- samples[!duplicated(samples[["subject_id"]]) | !nzchar(samples[["subject_id"]]), ]
group <- factor(samples[[model[["trait"]]]])
if (nlevels(group) != 2) finish("skipped", "the people with all kinds of data are not in two groups")
group <- relevel(group, as.character(model[["reference"]]))
if (min(table(group)) < SMALLEST) finish("skipped", paste0("only ", min(table(group)), " people in the smaller group have all kinds of data, and at least ", SMALLEST, " are needed"))
blocks <- lapply(blocks, function(block) block[samples[["sample"]], , drop = FALSE])
filled <- function(train, x) {
    middle <- colMeans(train, na.rm = TRUE)
    gaps <- which(is.na(x), arr.ind = TRUE)
    x[gaps] <- middle[gaps[, 2]]
    x
}
make_folds <- function(y, k) {
    fold <- integer(length(y))
    for (one in levels(y)) fold[y == one] <- sample(rep_len(seq_len(k), sum(y == one)))
    fold
}
fit <- function(i, size, use) {
    X <- lapply(use, function(name) filled(blocks[[name]][i, , drop = FALSE], blocks[[name]][i, , drop = FALSE]))
    names(X) <- use
    # Features without any difference among these people would stop the method
    X <- lapply(X, function(x) x[, apply(x, 2, sd) > 0, drop = FALSE])
    if (length(use) == 1) return(suppressWarnings(splsda(X[[1]], group[i], ncomp = 1, keepX = min(size, ncol(X[[1]])))))
    design <- matrix(0.1, length(use), length(use), dimnames = list(use, use))
    diag(design) <- 0
    suppressMessages(suppressWarnings(block.splsda(X, group[i], ncomp = 1, keepX = lapply(X, function(x) min(size, ncol(x))), design = design)))
}
guess <- function(made, i, out, use) {
    X <- lapply(use, function(name) filled(blocks[[name]][i, , drop = FALSE], blocks[[name]][out, , drop = FALSE]))
    names(X) <- use
    if (length(use) == 1) return(predict(made, X[[1]][, colnames(made[["X"]]), drop = FALSE])[["predict"]][, levels(group)[2], 1])
    X <- lapply(use, function(name) X[[name]][, colnames(made[["X"]][[name]]), drop = FALSE])
    names(X) <- use
    suppressWarnings(suppressMessages(predict(made, X)))[["WeightedPredict"]][, levels(group)[2], 1]
}
auc <- function(y, x) {
    r <- rank(x)
    up <- y == levels(group)[2]
    (sum(r[up]) - sum(up) * (sum(up) + 1) / 2) / (sum(up) * sum(!up))
}
sets <- c(setNames(as.list(names(blocks)), names(blocks)), list(`all together` = names(blocks)))
one_fold <- function(i, out, use) {
    # The number of features is chosen inside the training people
    inner <- make_folds(group[i], 3)
    score <- vapply(SIZES, function(size) mean(vapply(1:3, function(k) auc(group[i][inner == k], guess(fit(i[inner != k], size, use), i[inner != k], i[inner == k], use)), 0)), 0)
    made <- fit(i, SIZES[which.max(score)], use)
    list(guess = guess(made, i, out, use), chosen = if (length(use) > 1) lapply(selectVar(made, comp = 1)[use], function(one) one[["name"]]))
}
folds <- lapply(seq_len(REPEATS), function(turn) make_folds(group, FOLDS))
values <- sapply(names(sets), function(name) matrix(NA_real_, length(group), REPEATS), simplify = FALSE)
chosen <- list()
for (turn in seq_len(REPEATS)) for (k in seq_len(FOLDS)) for (name in names(sets)) {
    out <- which(folds[[turn]] == k)
    one <- one_fold(which(folds[[turn]] != k), out, sets[[name]])
    values[[name]][out, turn] <- one[["guess"]]
    if (length(sets[[name]]) > 1) chosen[[length(chosen) + 1]] <- one[["chosen"]]
}
within <- function(x, i, turn) {
    # People are compared within a fold, because each fold has its own model
    parts <- split(i, folds[[turn]][i])
    parts <- parts[vapply(parts, function(at) length(unique(group[at])) == 2, TRUE)]
    size <- vapply(parts, function(at) prod(table(group[at])), 0)
    sum(vapply(parts, function(at) auc(group[at], x[at]), 0) * size) / sum(size)
}
over <- function(name, i) mean(vapply(seq_len(REPEATS), function(turn) within(values[[name]][, turn], i, turn), 0))
found <- vapply(names(sets), function(name) over(name, seq_along(group)), 0)
# One row for each fold of each repeat
each <- sapply(names(sets), function(name) unlist(lapply(seq_len(REPEATS), function(turn) vapply(split(seq_along(group), folds[[turn]]), function(at) auc(group[at], values[[name]][at, turn]), 0))))
single <- names(blocks)[which.max(found[names(blocks)])]
performance <- do.call(rbind, lapply(names(sets), function(name) {
    limits <- interval_of_folds(found[[name]], each[, name], FOLDS, c(0, 1))
    data.frame(uses = name, measure = "AUC", value = found[[name]], ci_low = limits[1], ci_high = limits[2], people = length(group))
}))
difference <- found[["all together"]] - found[[single]]
gain <- interval_of_folds(difference, each[, "all together"] - each[, single], FOLDS)
performance <- rbind(performance, data.frame(uses = paste("gain over", single), measure = "AUC", value = difference, ci_low = gain[1], ci_high = gain[2], people = length(group)))
features <- do.call(rbind, lapply(names(blocks), function(name) {
    often <- sort(table(unlist(lapply(chosen, `[[`, name))), decreasing = TRUE)
    data.frame(data = name, feature = names(often), chosen_percent = 100 * as.numeric(often) / length(chosen))
}))
features <- features[order(-features[["chosen_percent"]], features[["data"]], features[["feature"]], method = "radix"), ]
number <- function(x) formatC(x, digits = 2, format = "f")
sentence <- paste0("All kinds of data together reached an AUC of ", number(found[["all together"]]), ". The best single one, ", single, ", reached ", number(found[[single]]), ". ", if (gain[1] > 0) "The combination is better." else "It is not shown that the combination is better.")
note("Only validated inside this study. In other people a prediction is usually worse")
note("For research only, not for decisions about patients")
finish("done", "", performance, features, list(sentence = sentence, people = length(group), best_single = single))
