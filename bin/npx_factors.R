#!/usr/bin/env Rscript
#
# Patterns that several kinds of data share (MOFA2). The groups of the study are not used to find them.
# The analysis is repeated with random parts of the people, and only patterns that come back are kept. Repeating it with
# everybody would find the same noise again. Every pattern is compared with the technical variables first, because the
# strongest one is often technical.
#

# reticulate asks the program conda about a Python in a conda folder, and the container has no such program. A link from another
# folder avoids this. Without the second setting it would download a Python
link <- file.path(getwd(), "python", "bin", "python3")
dir.create(dirname(link), recursive = TRUE, showWarnings = FALSE)
if (!file.exists(link)) invisible(file.symlink(Sys.which("python3"), link))
Sys.setenv(RETICULATE_PYTHON = link, RETICULATE_USE_MANAGED_VENV = "no")
suppressPackageStartupMessages(library(MOFA2))
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "npx_common.R"))
FDR <- as.numeric(option("fdr", "0.05"))
RUNS <- as.integer(option("runs", "5"))
SAME <- 0.8 # correlation from which two patterns count as the same
PART <- 0.8 # part of the people in each repetition
SHARED <- 2 # percent of the differences that a pattern must explain in a kind of data to count there
set.seed(as.integer(option("seed", "1")))
reticulate::use_python(link, required = TRUE)

paths <- sort(args[["blocks"]], method = "radix")
names(paths) <- sub("^.*_block_(.*)[.]tsv[.]gz$", "\\1", basename(paths))
blocks <- lapply(paths, function(path) as.matrix(read.delim(path, row.names = 1, check.names = FALSE, quote = "")))
samples <- read.delim(option("samples"), quote = "", check.names = FALSE, colClasses = "character")
everybody <- sort(unique(unlist(lapply(blocks, colnames))), method = "radix")
data <- lapply(blocks, function(block) {
    full <- matrix(NA_real_, nrow(block), length(everybody), dimnames = list(rownames(block), everybody))
    full[, colnames(block)] <- block
    full
})
# The names of features must be different between the kinds of data
for (name in names(data)) rownames(data[[name]]) <- paste(name, rownames(data[[name]]), sep = "|")
many <- max(2, min(10, floor(length(everybody) / 10)))
# Several samples of a person stay together
at <- match(everybody, samples[["sample"]])
person <- if (is.null(samples[["subject_id"]])) everybody else ifelse(is.na(samples[["subject_id"]][at]) | !nzchar(samples[["subject_id"]][at]), everybody, samples[["subject_id"]][at])
one_run <- function(seed, who = everybody) {
    part <- lapply(data, function(block) {
        block <- block[, who, drop = FALSE]
        block[apply(block, 1, function(x) sum(!is.na(x)) > 2 && sd(x, na.rm = TRUE) > 0), , drop = FALSE]
    })
    model <- create_mofa(part)
    training <- get_default_training_options(model)
    training[["seed"]] <- seed
    training[["verbose"]] <- FALSE
    choice <- get_default_model_options(model)
    choice[["num_factors"]] <- many
    scale <- get_default_data_options(model)
    scale[["scale_views"]] <- TRUE
    model <- prepare_mofa(model, data_options = scale, model_options = choice, training_options = training)
    suppressWarnings(run_mofa(model, outfile = tempfile(fileext = ".hdf5"), use_basilisk = FALSE))
}
best <- one_run(1)
of <- function(model) get_factors(model)[[1]]
factors <- of(best)[everybody, , drop = FALSE]
again <- rowMeans(vapply(seq_len(RUNS), function(turn) {
    chosen <- unique(person)
    found <- of(one_run(turn + 1, everybody[person %in% sample(chosen, ceiling(PART * length(chosen)))]))
    apply(abs(cor(factors[rownames(found), , drop = FALSE], found)), 1, max) >= SAME
}, logical(ncol(factors))))
variance <- get_variance_explained(best)[["r2_per_factor"]][[1]]
stable <- again >= 0.5
if (any(!stable)) note(sum(!stable), " of ", length(stable), " patterns did not come back in parts of the people and are left out")
# A pattern that explains less than this in every kind of data counts nowhere. Such weak patterns can come back by chance
weak <- apply(variance, 1, max) < SHARED
if (any(stable & weak)) note(sum(stable & weak), " of ", sum(stable), " stable patterns are left out, because they explain less than ", SHARED, "% of the differences in every kind of data")
keep <- which(stable & !weak)
if (!length(keep)) note("No pattern was stable and strong enough")
short <- paste0("pattern_", seq_along(keep))
weights <- get_weights(best)
top <- do.call(rbind, lapply(seq_along(keep), function(k) do.call(rbind, lapply(names(data), function(name) {
    w <- weights[[name]][, keep[k]]
    w <- w / max(abs(w))
    at <- head(order(-abs(w), names(w), method = "radix"), 20)
    data.frame(pattern = short[k], data = name, feature = sub("^[^|]*[|]", "", names(w)[at]), weight = unname(w[at]))
}))))
explained <- do.call(rbind, lapply(seq_along(keep), function(k) data.frame(pattern = short[k], data = colnames(variance), percent_explained = pmax(0, unname(variance[keep[k], ])), came_back = again[keep[k]], shared = if (sum(variance[keep[k], ] >= SHARED) >= 2) "yes" else "no")))

# --- what does each pattern follow? ------------------------------------------------------------------------------

technical <- c("dataset", "plate", "red_cell_score", "values_used", "percent_detected", "timepoint")
traits <- unique(unlist(strsplit(option("traits", ""), ",")))
# Everybody counts once
once <- !duplicated(person)
if (any(!once)) note("Patterns are compared with the traits in one sample of each person")
related <- do.call(rbind, lapply(intersect(c(technical, traits), names(samples)), function(name) {
    text <- samples[[name]][at]
    ok <- once & !is.na(text) & nzchar(text)
    x <- numeric_or_na(text)
    if (anyNA(x[ok]) || (name %in% c("dataset", "plate"))) x <- factor(text)
    if (sum(ok) < 15 || length(unique(x[ok])) < 2 || (is.factor(x) && nlevels(droplevels(x[ok])) > sum(ok) / 3)) return(NULL)
    do.call(rbind, lapply(seq_along(keep), function(k) {
        fit <- summary(lm(factors[ok, keep[k]] ~ x[ok]))
        f <- fit[["fstatistic"]]
        data.frame(pattern = short[k], variable = name, kind = if (name %in% technical) "technical" else "trait", percent_explained = 100 * fit[["r.squared"]], p = unname(pf(f[1], f[2], f[3], lower.tail = FALSE)))
    }))
}))
if (!is.null(related)) {
    related[["fdr"]] <- p.adjust(related[["p"]], "BH")
    bad <- unique(related[["pattern"]][related[["kind"]] == "technical" & related[["fdr"]] < FDR & related[["percent_explained"]] > 20])
    if (length(bad)) note(paste(bad, collapse = ", "), " mainly follows a technical variable. Do not explain it with biology")
}
empty <- function(...) as.data.frame(setNames(rep(list(character()), ...length()), c(...)))
write_tsv(if (length(keep)) setNames(data.frame(everybody, factors[, keep, drop = FALSE], row.names = NULL), c("sample", short)) else empty("sample"), "_patterns.tsv")
write_tsv(if (is.null(explained)) empty("pattern") else explained, "_pattern_variance.tsv")
write_tsv(if (is.null(top)) empty("pattern") else top, "_pattern_features.tsv")
write_tsv(if (is.null(related)) empty("pattern") else related, "_pattern_traits.tsv")
writeLines(jsonlite::toJSON(list(analysis = option("analysis"), patterns = length(keep), shared = length(unique(explained[["pattern"]][explained[["shared"]] == "yes"])), runs = RUNS, samples = length(everybody), notes = as.list(notes)), auto_unbox = TRUE, pretty = TRUE), paste0(PREFIX, "_patterns.json"))
message(PREFIX, ": ", length(keep), " patterns")
