#!/usr/bin/env Rscript
#
# Fits one model of the user to every protein.
#   design check   complete cases, number per level, confounding with dataset and plate, repeated people
#   limma          linear models. dream (variancePartition) if the model has a random effect
#   survival       Cox models for the time to an event, and left-censored regression for values below the LOD
#   metafor        joins the results of datasets that were not connected (strategy: meta)
#   robustness     repeats the model for the significant proteins under other conditions
# The design matrix is built once and used by all methods, so they answer the same question.
#

suppressPackageStartupMessages(library(limma))

# --- arguments ---------------------------------------------------------------------------------

given <- commandArgs(TRUE)
starts <- grep("^--", given)
args <- lapply(seq_along(starts), function(i) given[seq_len(length(given)) > starts[i] & seq_len(length(given)) < c(starts, length(given) + 1)[i + 1]])
names(args) <- sub("^--", "", given[starts])
option <- function(name, default = NULL) if (length(args[[name]])) args[[name]] else default
FDR <- as.numeric(option("fdr", "0.05"))
CPUS <- as.integer(option("cpus", "1"))
PREFIX <- option("prefix")
MAX_CHECKED <- 200 # significant proteins that get the robustness checks
MAX_SHOWN <- 6 # proteins of each comparison whose single values are shown in the report
KEEP <- 0.5 # an effect counts as similar if at least half of it is left
# With --check_only the pipeline looks only at the design and fits nothing
DESIGN_ONLY <- option("design_only", "no") == "yes"
fail <- function(...) {
    if (DESIGN_ONLY) finish("not possible", paste0(...))
    message("ERROR: ", ...)
    quit(status = 2)
}
write_tsv <- function(table, name) {
    numbers <- vapply(table, is.double, logical(1))
    table[numbers] <- lapply(table[numbers], function(x) ifelse(is.na(x), NA, formatC(x, digits = 6, format = "g", width = 1)))
    write.table(table, paste0(PREFIX, name), sep = "\t", quote = FALSE, row.names = FALSE, na = "")
}
several <- function(values, limit = 5) paste0(paste(head(values, limit), collapse = ", "), if (length(values) > limit) paste(" and", length(values) - limit, "more"))

model <- jsonlite::fromJSON(option("model"), simplifyVector = TRUE)
model[["unit_size"]] <- if (is.null(model[["unit_size"]])) 1 else model[["unit_size"]]
min_n <- if (is.null(model[["min_n"]])) 20 else model[["min_n"]]
min_effect <- if (is.null(model[["min_effect"]])) 0 else model[["min_effect"]]
kind <- model[["trait_type"]]
modifier <- if (is.null(model[["stratify_by"]])) model[["interaction"]] else model[["stratify_by"]]
is_meta <- identical(model[["strategy"]], "meta")
checks <- list()
check <- function(name, status, detail) checks[[length(checks) + 1]] <<- data.frame(check = name, status = status, detail = detail)

# --- data ----------------------------------------------------------------------------------------

# RNA of a large study has more than ten million values. Each name is read once and not for every value, and only the needed rows are kept
columns <- c("dataset", "sample_id", "sample_type", "assay_type", "feature_id", "uniprot", "assay", "panel", "plate_id", "value", "unit", "below_lod", "lod", "use")
data <- do.call(rbind, lapply(args[["npx"]], function(path) {
    names <- names(arrow::ParquetFileReader$create(path)$GetSchema())
    once <- arrow::ParquetArrowReaderProperties$create()
    for (i in which(!names %in% c("value", "below_lod", "lod", "use"))) once$set_read_dictionary(i - 1L, TRUE)
    table <- as.data.frame(arrow::read_parquet(path, col_select = dplyr::any_of(columns), props = once))
    # These columns come with the limit of detection and the quality control, which are later steps
    if (DESIGN_ONLY) for (name in setdiff(columns, names(table))) table[[name]] <- if (name == "use") TRUE else NA
    keep <- which(table[["use"]] & table[["sample_type"]] %in% "SAMPLE" & table[["assay_type"]] %in% "assay" & !is.na(table[["value"]]))
    as.data.frame(lapply(table[setdiff(columns, c("use", "sample_type", "assay_type"))], function(x) if (is.factor(x)) levels(x)[x[keep]] else x[keep]))
}))
# All values are on a log2 scale. The name of the unit is only used in texts
value_unit <- unique(stats::na.omit(data[["unit"]]))
value_unit <- if (length(value_unit) == 1) value_unit else if (any(value_unit %in% c("SD", "score"))) "score" else "on the log2 scale"
data[["key"]] <- paste(data[["dataset"]], data[["sample_id"]], sep = "|")
# Scores are not on a log2 scale: no fold changes, and the smallest relevant effect of the model has another unit
is_score <- nrow(data) > 0 && all(data[["unit"]] %in% c("SD", "score"))
if (is_score) min_effect <- 0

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
samples <- read_tables(args[["samples"]])
samples[["key"]] <- paste(samples[["dataset"]], samples[["sample_id"]], sep = "|")
samples <- samples[samples[["key"]] %in% data[["key"]] & !duplicated(samples[["key"]]), ]
quality <- if (length(args[["sample_qc"]])) read_tables(args[["sample_qc"]]) else NULL
if (!is.null(quality)) {
    at <- match(samples[["key"]], paste(quality[["dataset"]], quality[["sample_id"]], sep = "|"))
    samples[["qc_status"]] <- quality[["status"]][at]
    samples[["red_cell_score"]] <- quality[["red_cell_score"]][at]
}
# A sample can be on several plates, one for each panel. The most frequent one is used
# Counted with numbers, because names for millions of rows need much memory
placed <- which(!is.na(data[["plate_id"]]) & data[["key"]] %in% samples[["key"]])
plate_names <- sort(unique(data[["plate_id"]][placed]))
cell <- (match(data[["key"]][placed], samples[["key"]]) - 1) * length(plate_names) + match(data[["plate_id"]][placed], plate_names)
assays <- unique(data[["feature_id"]])
once <- !duplicated((cell - 1) * length(assays) + match(data[["feature_id"]][placed], assays))
counts <- matrix(tabulate(cell[once], nrow(samples) * length(plate_names)), nrow = length(plate_names))
# Some exports have no plate names
most <- if (length(plate_names)) apply(counts, 2, function(n) if (any(n > 0)) which.max(n) else NA_integer_) else rep(NA_integer_, nrow(samples))
samples[["plate_of_sample"]] <- paste(samples[["dataset"]], plate_names[most])
rm(placed, cell, once)

# The skipped model still gets a row in every table, so that the report can name the reason
finish <- function(status, reason, results = NULL, robust = NULL, untested = NULL, context = NULL, facts = list(), shown = NULL, noise = NULL) {
    empty <- function(names) as.data.frame(setNames(rep(list(character()), length(names)), names))
    if (is.null(results)) results <- empty(c("analysis", "model", "contrast", "feature_id"))
    if (is.null(robust)) robust <- empty(c("model", "contrast", "feature_id", "check", "result"))
    if (is.null(untested)) untested <- empty(c("model", "feature_id", "reason"))
    if (is.null(context)) context <- empty(c("model", "contrast", "tested"))
    if (is.null(shown)) shown <- empty(c("contrast", "feature_id", "assay"))
    if (is.null(noise)) noise <- empty(c("feature_id", "assay"))
    write_tsv(shown, "_values.tsv")
    write_tsv(noise, "_noise.tsv")
    write_tsv(results, "_results.tsv")
    write_tsv(robust, "_robustness.tsv")
    write_tsv(untested, "_untested.tsv")
    write_tsv(context, "_context.tsv")
    if (DESIGN_ONLY) check("Model", if (status == "checked") "ok" else "serious", if (status == "checked") paste("Can be fitted with", nrow(samples), "samples") else reason)
    write_tsv(if (length(checks)) do.call(rbind, checks) else empty(c("check", "status", "detail")), "_design.tsv")
    facts <- c(list(analysis = option("analysis"), name = model[["name"]], question = model[["question"]], status = status, reason = reason), facts)
    writeLines(jsonlite::toJSON(facts, auto_unbox = TRUE, null = "null", na = "null", digits = 6, pretty = TRUE), paste0(PREFIX, "_model.json"))
    message(model[["name"]], ": ", status, if (nzchar(reason)) paste0(", ", reason))
    quit(status = 0)
}

# --- samples of the model ----------------------------------------------------------------------------

covariates <- as.character(unlist(model[["covariates"]]))
if (DESIGN_ONLY && "@preanalytics" %in% covariates) {
    covariates <- setdiff(covariates, "@preanalytics")
    check("Covariate @preanalytics", "note", "Not checked, because it comes from the quality control")
}
random <- as.character(unlist(model[["random"]]))
main <- if (kind == "survival") c(model[["time"]], model[["event"]]) else model[["trait"]]
if (!is.null(model[["subset"]])) {
    wanted <- as.character(unlist(c(model[["subset"]][["equals"]], model[["subset"]][["in"]])))
    column <- samples[[model[["subset"]][["column"]]]]
    samples <- samples[column %in% wanted | tolower(column) %in% tolower(wanted), ]
}
needed <- unique(c(main, modifier, random, covariates[!startsWith(covariates, "@")]))
gaps <- vapply(needed, function(name) sum(!nzchar(samples[[name]]) | is.na(samples[[name]])), numeric(1))
before <- nrow(samples)
samples <- samples[Reduce(`&`, lapply(needed, function(name) nzchar(samples[[name]]) & !is.na(samples[[name]])), rep(TRUE, nrow(samples))), ]
if (before > nrow(samples)) {
    check("Complete information", "note", paste0(before - nrow(samples), " of ", before, " samples are not used, because a value is missing: ", paste0(names(gaps)[gaps > 0], " (", gaps[gaps > 0], ")", collapse = ", ")))
} else {
    check("Complete information", "ok", paste("All", before, "samples have every value that the model needs"))
}
sets <- split(samples, samples[["dataset"]])
if (is_meta) {
    small <- vapply(sets, nrow, numeric(1)) < min_n
    if (any(small)) check("Size of the datasets", "warning", paste("Not used, because they have fewer than", min_n, "samples:", paste(names(sets)[small], collapse = ", ")))
    sets <- sets[!small]
    if (length(sets) < 2) finish("skipped", paste("strategy meta needs two datasets with at least", min_n, "samples each"))
    samples <- samples[samples[["dataset"]] %in% names(sets), ]
}
# Data of another kind, for example RNA, can have fewer visits or groups than the proteins
one_group <- function(table) length(unique(table[[modifier]])) < 2
if (is_meta && !is.null(modifier)) {
    alone <- vapply(sets, one_group, logical(1))
    if (any(alone)) check("Groups", "warning", paste0("Not used, because all samples have the same value of ", modifier, ": ", paste(names(sets)[alone], collapse = ", ")))
    sets <- sets[!alone]
    if (length(sets) < 2) finish("skipped", paste("fewer than two datasets have several groups of", modifier))
    samples <- samples[samples[["dataset"]] %in% names(sets), ]
}
if (nrow(samples) < min_n) finish("skipped", paste0("only ", nrow(samples), " samples have the information that the model needs (min_n is ", min_n, ")"))
if (!is.null(modifier) && one_group(samples)) finish("skipped", paste0("all samples have the same value of ", modifier, ", so its groups cannot be compared"))

transformed <- function(x) {
    x <- suppressWarnings(as.numeric(x))
    if (anyNA(x)) fail("Model '", model[["name"]], "': the trait '", model[["trait"]], "' has values that are not numbers.")
    how <- if (is.null(model[["transform"]])) "none" else model[["transform"]]
    if (how %in% c("log2", "log10") && any(x <= 0) || how == "log1p" && any(x <= -1)) fail("Model '", model[["name"]], "': the trait has values that are too low for the transform ", how, ".")
    x <- switch(how, none = x, log2 = log2(x), log10 = log10(x), log1p = log1p(x), rint = qnorm((rank(x) - 0.5) / length(x)), zscore = as.numeric(scale(x)))
    x / model[["unit_size"]]
}
numeric_column <- function(x) !anyNA(suppressWarnings(as.numeric(x)))

# --- design --------------------------------------------------------------------------------------------

# Values of the most precise assays, for the principal components
main_components <- function(values, n = 2) {
    values <- values[rowMeans(is.na(values)) < 0.1, , drop = FALSE]
    values <- values - rowMeans(values, na.rm = TRUE)
    values[is.na(values)] <- 0
    svd(values, nu = 0, nv = n)[["v"]]
}

# Design matrix X and the comparisons L. Trait columns come last, so that a trait that is mixed up with a covariate is noticed
build_design <- function(info, values, extra = NULL, loud = FALSE) {
    n <- nrow(info)
    parts <- list()
    add <- function(name, x) {
        if (is.character(x) && !numeric_column(x)) {
            x <- factor(x)
            if (nlevels(x) < 2) return(invisible())
            x <- model.matrix(~x)[, -1, drop = FALSE]
            colnames(x) <- paste0(name, ":", sub("^x", "", colnames(x)))
        } else {
            x <- matrix(as.numeric(x), ncol = 1, dimnames = list(NULL, name))
            x[is.na(x)] <- mean(x, na.rm = TRUE)
            if (!is.finite(sd(x)) || sd(x) == 0) return(invisible())
            x <- (x - mean(x)) / sd(x)
        }
        parts[[name]] <<- x
    }
    named <- c(if (!is_meta && length(unique(info[["dataset"]])) > 1) "@batch", covariates, extra)
    for (name in unique(named)) {
        if (name == "@npx_pcs") {
            pcs <- main_components(values)
            for (i in seq_len(ncol(pcs))) add(paste0("@npx_pc", i), pcs[, i])
        } else {
            add(name, info[[switch(name, `@batch` = "dataset", `@plate` = "plate_of_sample", `@preanalytics` = "red_cell_score", name)]])
        }
    }
    X <- cbind(`(Intercept)` = rep(1, n), do.call(cbind, unname(parts)))
    q <- qr(X)
    dropped <- colnames(X)[setdiff(seq_len(ncol(X)), q[["pivot"]][seq_len(q[["rank"]])])]
    if (loud && length(dropped)) check("Covariates", "note", paste("Left out, because other covariates already contain the information:", several(dropped)))
    X <- X[, setdiff(colnames(X), dropped), drop = FALSE]
    if (kind == "survival") return(list(X = X, L = NULL, table = NULL, covariates = names(parts)))

    x <- info[[model[["trait"]]]]
    trait <- model[["trait"]]
    if (kind == "continuous") {
        coded <- transformed(x)
        if (isTRUE(model[["nonlinear"]])) {
            coded <- splines::ns(coded, df = 3)
            colnames(coded) <- paste0(trait, "_curve", 1:3)
        } else {
            coded <- matrix(coded, ncol = 1, dimnames = list(NULL, trait))
        }
        base <- diag(ncol(coded))
        colnames(base) <- colnames(coded)
        labels <- colnames(coded)
    } else if (kind == "ordinal") {
        levels <- as.character(model[["levels"]])
        coded <- matrix(match(x, levels) - 1, ncol = 1, dimnames = list(NULL, trait))
        base <- matrix(1, 1, 1, dimnames = list(NULL, trait))
        labels <- trait
    } else {
        reference <- as.character(model[["reference"]])
        levels <- c(reference, sort(setdiff(unique(x), reference)))
        coded <- vapply(levels[-1], function(level) as.numeric(x == level), numeric(n))
        coded <- matrix(coded, nrow = n, dimnames = list(NULL, paste0(trait, ":", levels[-1])))
        pairs <- if (is.null(model[["contrasts"]])) paste0(levels[-1], "-", reference) else model[["contrasts"]]
        base <- vapply(strsplit(pairs, "-", fixed = TRUE), function(pair) {
            if (!all(pair %in% levels)) fail("Model '", model[["name"]], "': the contrast ", paste(pair, collapse = "-"), " uses a level that no sample of this analysis has. Levels: ", paste(levels, collapse = ", "), ".")
            (levels[-1] == pair[1]) - (levels[-1] == pair[2])
        }, numeric(length(levels) - 1))
        base <- matrix(base, nrow = length(levels) - 1, dimnames = list(NULL, pairs))
        labels <- pairs
    }
    k <- ncol(coded)
    table <- data.frame(contrast = labels, kind = "main", group = "")
    if (is.null(modifier)) {
        block <- coded
        L <- base
    } else if (numeric_column(info[[modifier]]) && length(unique(info[[modifier]])) > 5) {
        z <- as.numeric(info[[modifier]])
        z <- (z - mean(z)) / sd(z)
        X <- cbind(X, matrix(z, ncol = 1, dimnames = list(NULL, modifier)))
        block <- cbind(coded, coded * z)
        L <- cbind(rbind(base, base * 0), rbind(base * 0, base))
        table <- rbind(table, data.frame(contrast = paste0(labels, " per SD of ", modifier), kind = "difference", group = modifier))
    } else {
        z <- factor(info[[modifier]])
        dummies <- model.matrix(~z)[, -1, drop = FALSE]
        colnames(dummies) <- paste0(modifier, ":", levels(z)[-1])
        X <- cbind(X, dummies[, !(colnames(dummies) %in% colnames(X)), drop = FALSE])
        block <- cbind(coded, do.call(cbind, lapply(seq_len(ncol(dummies)), function(j) coded * dummies[, j])))
        m <- nlevels(z)
        L <- NULL
        table <- NULL
        for (j in seq_len(m)) {
            pick <- rbind(base, do.call(rbind, lapply(seq_len(m - 1), function(i) base * (i == j - 1))))
            L <- cbind(L, pick)
            table <- rbind(table, data.frame(contrast = paste0(labels, " in ", modifier, " ", levels(z)[j]), kind = "subgroup", group = levels(z)[j]))
        }
        for (j in seq_len(m)[-1]) {
            L <- cbind(L, rbind(base * 0, do.call(rbind, lapply(seq_len(m - 1), function(i) base * (i == j - 1)))))
            table <- rbind(table, data.frame(contrast = paste0(labels, " difference ", levels(z)[j], "-", levels(z)[1]), kind = "difference", group = levels(z)[j]))
        }
    }
    colnames(block) <- make.unique(if (ncol(block) == k) colnames(coded) else paste0(rep(colnames(coded), length.out = ncol(block)), ".", rep(seq_len(ncol(block) / k), each = k)))
    if (qr(cbind(X, block))[["rank"]] < qr(X)[["rank"]] + ncol(block)) return(list(confounded = TRUE, X = X, block = block, covariates = names(parts)))
    full <- cbind(X, block)
    L <- rbind(matrix(0, ncol(X), ncol(L)), L)
    dimnames(L) <- list(colnames(full), table[["contrast"]])
    list(X = full, L = L, table = table, trait_columns = colnames(block)[seq_len(k)], covariates = names(parts), confounded = FALSE)
}

# --- methods ----------------------------------------------------------------------------------------------

# A sample without the name of a person counts as a person of its own
people_of <- function(info) length(unique(if (is.null(info[["subject_id"]])) info[["key"]] else ifelse(nzchar(info[["subject_id"]]), info[["subject_id"]], info[["key"]])))
repeated <- function(info) length(random) > 0 && any(vapply(random, function(name) anyDuplicated(info[[name]]) > 0, logical(1)))

# One row per protein and contrast. A small panel cannot show how the variance depends on the level
fit_model <- function(values, info, design, moderate = TRUE) {
    X <- design[["X"]]
    L <- design[["L"]]
    plain <- paste0("x", seq_len(ncol(X)))
    trend <- moderate && nrow(values) >= 100
    if (repeated(info)) {
        frame <- data.frame(X)
        names(frame) <- plain
        groups <- random[vapply(random, function(name) anyDuplicated(info[[name]]) > 0, logical(1))]
        for (name in groups) frame[[paste0("r_", name)]] <- factor(info[[name]])
        rownames(frame) <- colnames(values)
        rows <- L
        dimnames(rows) <- list(plain, paste0("c", seq_len(ncol(L))))
        right <- paste("~ 0 +", paste(plain, collapse = " + "), paste0("+ (1|r_", groups, ")", collapse = " "))
        empty <- matrix(NA_real_, nrow(values), ncol(L))
        coefficient <- spread <- df <- empty
        sigma <- rest <- rep(NA_real_, nrow(values))
        whole <- rowSums(is.na(values)) == 0
        if (sum(whole) > 1) {
            workers <- if (CPUS > 1) BiocParallel::MulticoreParam(CPUS, progressbar = FALSE) else BiocParallel::SerialParam()
            fit <- tryCatch(
                suppressMessages(suppressWarnings(variancePartition::dream(values[whole, , drop = FALSE], as.formula(right), frame, L = rows, BPPARAM = workers, quiet = TRUE))),
                error = function(e) {
                    # BiocParallel stops with this error if the system ended a worker. With this exit status the task is repeated with more memory
                    if (!grepl("argument is of length zero", conditionMessage(e), fixed = TRUE)) stop(e)
                    message("A parallel worker was stopped, most likely because the memory was not enough.")
                    quit(status = 137)
                }
            )
            at <- match(rownames(fit), rownames(values))
            coefficient[at, ] <- fit[["coefficients"]][, colnames(rows)]
            spread[at, ] <- fit[["stdev.unscaled"]][, colnames(rows)]
            df[at, ] <- fit[["df.residual"]][, colnames(rows)]
            sigma[at] <- fit[["sigma"]]
            rest[at] <- fit[["rdf"]]
        }
        # dream() of variancePartition 1.40 fails for a protein with a missing value. The same model is fitted here for these proteins
        single <- which(is.na(sigma))
        fits <- parallel::mclapply(single, function(i) {
            ok <- !is.na(values[i, ])
            tryCatch(suppressWarnings(suppressMessages({
                one <- lmerTest::lmer(as.formula(paste("y", right)), cbind(y = values[i, ok], frame[ok, , drop = FALSE]))
                tests <- lapply(seq_len(ncol(L)), function(j) lmerTest::contest1D(one, unname(L[, j])))
                rbind(vapply(tests, function(x) c(x[["Estimate"]], x[["Std. Error"]] / sigma(one), x[["df"]]), numeric(3)), sigma(one), as.numeric(variancePartition::rdf.merMod(one)))
            })), error = function(e) NULL)
        }, mc.cores = CPUS)
        for (k in seq_along(single)) {
            if (!is.matrix(fits[[k]])) next
            coefficient[single[k], ] <- fits[[k]][1, ]
            spread[single[k], ] <- fits[[k]][2, ]
            df[single[k], ] <- fits[[k]][3, ]
            sigma[single[k]] <- fits[[k]][4, 1]
            rest[single[k]] <- fits[[k]][5, 1]
        }
        # The same moderation as in eBayes() of variancePartition
        spare <- sigma
        if (moderate) {
            ok <- is.finite(sigma) & is.finite(rest)
            prior <- suppressWarnings(squeezeVar(sigma[ok]^2, rest[ok], covariate = if (trend) rowMeans(values, na.rm = TRUE)[ok], robust = nrow(values) >= 100))
            spare[ok] <- sqrt(prior[["var.post"]])
            df[ok, ] <- pmin(df[ok, , drop = FALSE] + prior[["df.prior"]], sum(rest[ok]))
        }
        statistic <- coefficient / (spread * spare)
    } else {
        fit <- suppressWarnings(lmFit(values, X))
        fit <- contrasts.fit(fit, L)
        if (moderate) fit <- suppressWarnings(eBayes(fit, trend = trend, robust = nrow(values) >= 100))
        coefficient <- fit[["coefficients"]]
        sigma <- fit[["sigma"]]
        statistic <- if (moderate) fit[["t"]] else coefficient / (fit[["stdev.unscaled"]] * sigma)
        df <- matrix(if (moderate) fit[["df.total"]] else fit[["df.residual"]], nrow(values), ncol(L))
    }
    statistic[!is.finite(statistic)] <- NA
    error <- abs(coefficient / statistic)
    list(effect = unname(coefficient), se = unname(error), t = unname(statistic), df = unname(df), sigma = unname(sigma), engine = if (repeated(info)) "dream" else "limma")
}
p_value <- function(fit, limit = 0) {
    far <- abs(fit[["effect"]])
    if (limit == 0) return(2 * pt(-far / fit[["se"]], fit[["df"]]))
    pt(-(far - limit) / fit[["se"]], fit[["df"]]) + pt(-(far + limit) / fit[["se"]], fit[["df"]])
}
# Test of several columns together, for traits with more than two levels and for curves. Complete values use one design for all proteins
overall_test <- function(values, info, design, columns) {
    small <- design[["X"]][, setdiff(colnames(design[["X"]]), columns), drop = FALSE]
    clusters <- if (repeated(info)) info[[random[1]]] else NULL
    unlist(parallel::mclapply(seq_len(nrow(values)), function(i) {
        ok <- !is.na(values[i, ])
        y <- values[i, ok]
        tryCatch(if (is.null(clusters)) {
            full <- lm.fit(design[["X"]][ok, , drop = FALSE], y)
            less <- lm.fit(small[ok, , drop = FALSE], y)
            top <- full[["rank"]] - less[["rank"]]
            if (top == 0) return(NA_real_)
            pf((sum(less[["residuals"]]^2) - sum(full[["residuals"]]^2)) / top / (sum(full[["residuals"]]^2) / full[["df.residual"]]), top, full[["df.residual"]], lower.tail = FALSE)
        } else {
            g <- factor(clusters[ok])
            fits <- lapply(list(design[["X"]], small), function(M) {
                M <- M[ok, , drop = FALSE]
                suppressWarnings(suppressMessages(lme4::lmer(y ~ 0 + M + (1 | g), REML = FALSE)))
            })
            pchisq(2 * as.numeric(logLik(fits[[1]]) - logLik(fits[[2]])), length(columns), lower.tail = FALSE)
        }, error = function(e) NA_real_)
    }, mc.cores = CPUS))
}
matrix_of <- function(rows, keys, column = "value") {
    features <- sort(unique(rows[["feature_id"]]), method = "radix")
    out <- matrix(NA_real_, length(features), length(keys), dimnames = list(features, keys))
    at <- match(rows[["key"]], keys)
    out[cbind(match(rows[["feature_id"]], features)[!is.na(at)], at[!is.na(at)])] <- as.numeric(rows[[column]])[!is.na(at)]
    out
}
cramer <- function(a, b) {
    counts <- table(a, b)
    if (min(dim(counts)) < 2) return(0)
    sqrt(suppressWarnings(chisq.test(counts, correct = FALSE))[["statistic"]] / sum(counts) / (min(dim(counts)) - 1))
}

# --- checks of the design -----------------------------------------------------------------------------------

# Samples of one group that were collected or stored in another way differ for this reason, which can look like biology
HANDLING <- c(tube_type = "tube type", time_to_centrifugation = "time to centrifugation", time_to_freezer = "time to the freezer", storage_time = "storage time", freeze_thaw = "freeze and thaw cycles")
check_handling <- function(info, place) {
    trait <- info[[model[["trait"]]]]
    groups <- if (kind == "continuous") NULL else factor(trait)
    for (name in setdiff(intersect(names(HANDLING), names(info)), c(model[["trait"]], modifier))) {
        title <- paste0("Trait and ", HANDLING[[name]], place)
        value <- info[[name]]
        known <- nzchar(value) & !is.na(value)
        if (!any(known)) next
        absent <- if (is.null(groups)) character() else levels(groups)[tapply(known, groups, sum) == 0]
        if (length(absent)) {
            check(title, "warning", paste0("The ", HANDLING[[name]], " is not known for any sample of the group ", paste(absent, collapse = ", "), ", so the groups cannot be compared"))
            next
        }
        value <- value[known]
        if (length(unique(value)) < 2 || length(value) < 10) next
        is_number <- name != "tube_type" && numeric_column(value)
        if (is_number) value <- as.numeric(value)
        ranked <- function(x, by) {
            test <- kruskal.test(x, factor(by))
            c(test[["p.value"]], test[["statistic"]] / (length(x) - 1))
        }
        found <- if (is.null(groups) && is_number) {
            test <- suppressWarnings(cor.test(transformed(trait)[known], value, method = "spearman", exact = FALSE))
            c(test[["p.value"]], test[["estimate"]]^2)
        } else if (is.null(groups)) {
            ranked(transformed(trait)[known], value)
        } else if (is_number) {
            ranked(value, groups[known])
        } else {
            c(suppressWarnings(chisq.test(groups[known], value, correct = FALSE))[["p.value"]], cramer(groups[known], value)^2)
        }
        # With many samples a small difference is significant too. It has to explain a noticeable part
        clear <- all(is.finite(found)) && found[1] < 0.01 && found[2] >= 0.04
        numbers <- if (!is.null(groups) && is_number) paste0(" (median ", paste0(levels(groups), ": ", signif(tapply(value, groups[known], median), 3), collapse = ", "), ")") else ""
        if (!clear) {
            check(title, "ok", paste0("No clear link between '", model[["trait"]], "' and the ", HANDLING[[name]], numbers))
        } else if (name %in% covariates) {
            check(title, "ok", paste0("The ", HANDLING[[name]], " differs with '", model[["trait"]], "'", numbers, ". It is a covariate of the model"))
        } else {
            apart <- !is.null(groups) && !is_number && found[2] >= 0.99
            check(title, if (apart) "serious" else "warning", paste0(
                "The ", HANDLING[[name]], " differs with '", model[["trait"]], "'", numbers, ". This can look like a difference in biology",
                if (apart) ", and no calculation can tell the two apart" else paste0(". Consider the covariate ", name)
            ))
        }
    }
}


check_design <- function(info, design) {
    place <- if (is_meta) paste0(" (", info[["dataset"]][1], ")") else ""
    if (isTRUE(design[["confounded"]])) {
        alone <- vapply(design[["covariates"]], function(name) {
            own <- design[["X"]][, colnames(design[["X"]]) == name | startsWith(colnames(design[["X"]]), paste0(name, ":")), drop = FALSE]
            qr(cbind(1, own, design[["block"]]))[["rank"]] < qr(cbind(1, own))[["rank"]] + ncol(design[["block"]])
        }, logical(1))
        if (qr(cbind(1, design[["block"]]))[["rank"]] < ncol(design[["block"]]) + 1) finish("skipped", paste0("all samples of this analysis have the same '", model[["trait"]], "', or a combination of the trait and '", modifier, "' has no sample", place))
        fail(
            "Model '", model[["name"]], "'", place, ": the trait '", model[["trait"]], "' cannot be separated from ", if (any(alone)) paste(sub("^@batch$", "the dataset", design[["covariates"]][alone]), collapse = " and ") else "the covariates together",
            ". Every group is measured in its own part, so no calculation can tell the two apart. Remove the model, or use samples in which both occur."
        )
    }
    subjects <- info[["subject_id"]]
    if (!is.null(subjects) && !("subject_id" %in% random) && anyDuplicated(subjects[nzchar(subjects)])) {
        fail("Model '", model[["name"]], "'", place, ": ", sum(table(subjects[nzchar(subjects)]) > 1), " people have more than one sample in this analysis. They are not independent. Add 'random: [subject_id]' or choose one time point with 'subset'.")
    }
    if (!is.null(subjects)) check(paste0("Repeated people", place), "ok", paste(nrow(info), "samples from", people_of(info), if (repeated(info)) "people. The model accounts for the repeated measurements" else "people"))
    if (kind %in% c("binary", "categorical", "ordinal")) {
        numbers <- table(info[[model[["trait"]]]])
        check(paste0("Samples per group", place), if (min(numbers) < 10) "warning" else "ok", paste0(paste(names(numbers), numbers, sep = ": ", collapse = ", "), if (min(numbers) < 10) ". With fewer than 10 samples in a group only very large differences can be found" else ""))
        for (one in list(c("dataset", "dataset"), c("plate", "plate_of_sample"))) {
            other <- info[[one[2]]]
            if (length(unique(other)) < 2) next
            v <- cramer(info[[model[["trait"]]]], other)
            limit <- 0.5 / sqrt(max(1, min(length(numbers), length(unique(other))) - 1))
            token <- c(dataset = "@batch", plate = "@plate")[[one[1]]]
            # Fewer samples need a stronger link. The same limit as in the table of the plates
            uneven <- token == "@plate" && !(token %in% covariates) && suppressWarnings(chisq.test(info[[model[["trait"]]]], other, correct = FALSE))[["p.value"]] < 0.01
            text <- paste0("Strength of the link between '", model[["trait"]], "' and the ", one[1], ": ", round(v, 2), " (0 none, 1 complete)")
            if (v >= 0.995) {
                check(paste0("Trait and ", one[1], place), "serious", paste0(text, ". The groups are on different ", one[1], "s. A difference between groups can be a difference between ", one[1], "s"))
            } else if (v > limit || uneven) {
                check(paste0("Trait and ", one[1], place), "warning", paste0(
                    text, if (v > limit) paste0(". Groups and ", one[1], "s overlap strongly") else paste0(". The groups are not spread evenly over the ", one[1], "s, so differences between ", one[1], "s can look like differences between groups"),
                    if (!(token %in% covariates) && token != "@batch") paste0(". Consider the covariate ", token) else ""
                ))
            } else {
                check(paste0("Trait and ", one[1], place), "ok", text)
            }
        }
    }
    if (kind != "survival") {
        check_handling(info, place)
        first <- design[["X"]][, design[["trait_columns"]][1]]
        others <- design[["X"]][, !(colnames(design[["X"]]) %in% rownames(design[["L"]])[rowSums(abs(design[["L"]])) > 0]), drop = FALSE]
        explained <- 1 - sum(lm.fit(others, first)[["residuals"]]^2) / sum((first - mean(first))^2)
        inflation <- 1 / max(1e-6, 1 - explained)
        check(paste0("Trait and covariates", place), if (inflation > 5) "warning" else "ok", paste0("The covariates explain ", round(100 * max(0, explained)), "% of the trait", if (inflation > 5) ". The effect of the trait is hard to separate from them, and small effects will be missed" else ""))
    }
}

# --- one dataset, or connected datasets -----------------------------------------------------------------------

technical <- if (length(args[["assay_qc"]])) {
    table <- read_tables(args[["assay_qc"]])
    cv <- suppressWarnings(pmax(as.numeric(table[["intra_cv"]]), as.numeric(table[["inter_cv"]]), na.rm = TRUE))
    table[["sd"]] <- sqrt(log(1 + (cv / 100)^2)) / log(2) # percent CV of a log-normal value as SD in NPX
    table
}

analyse <- function(info, loud = TRUE) {
    # Not a data frame, because R would make a name for each of the millions of rows
    wanted <- which(data[["key"]] %in% info[["key"]])
    rows <- lapply(data[c("key", "feature_id", "value", "below_lod", "lod")], function(x) x[wanted])
    values <- matrix_of(rows, info[["key"]])
    below <- matrix_of(rows, info[["key"]], "below_lod")
    lod <- matrix_of(rows, info[["key"]], "lod")
    design <- build_design(info, values, loud = loud)
    check_design(info, design)

    # Proteins with too few values
    n <- rowSums(!is.na(values))
    fewest <- if (kind %in% c("binary", "categorical")) {
        # pmin() and not apply(), which fails for a single row
        do.call(pmin, lapply(unique(info[[model[["trait"]]]]), function(level) rowSums(!is.na(values[, info[[model[["trait"]]]] == level, drop = FALSE]))))
    } else n
    flat <- apply(values, 1, function(x) sd(x, na.rm = TRUE)) %in% c(0, NA)
    reason <- ifelse(n < min_n, paste("only", n, "values"), ifelse(fewest < 3, "fewer than 3 values in a group", ifelse(flat, "all values are equal", "")))
    untested <- data.frame(model = model[["name"]], feature_id = rownames(values), reason = reason)[nzchar(reason), ]
    keep <- !nzchar(reason)
    list(info = info, design = design, values = values[keep, , drop = FALSE], below = below[keep, , drop = FALSE], lod = lod[keep, , drop = FALSE], untested = untested)
}

# Rows of the result table for all contrasts
result_rows <- function(set, fit) {
    table <- set[["design"]][["table"]]
    p <- p_value(fit, min_effect)
    names <- rows_of_features(rownames(set[["values"]]))
    do.call(rbind, lapply(seq_len(nrow(table)), function(j) {
        effect <- fit[["effect"]][, j]
        quantile <- qt(0.975, fit[["df"]][, j])
        shrunken <- tryCatch(
            {
                ok <- is.finite(effect) & is.finite(fit[["se"]][, j]) & fit[["se"]][, j] > 0
                out <- rep(NA_real_, length(effect))
                out[ok] <- ashr::ash(effect[ok], fit[["se"]][ok, j], df = round(median(fit[["df"]][ok, j])))[["result"]][["PosteriorMean"]]
                out
            },
            error = function(e) rep(NA_real_, length(effect))
        )
        data.frame(
            analysis = option("analysis"), model = model[["name"]], contrast = table[["contrast"]][j], kind = table[["kind"]][j], names,
            effect = effect, ci_low = effect - quantile * fit[["se"]][, j], ci_high = effect + quantile * fit[["se"]][, j], fold_change = 2^effect, percent_change = 100 * (2^effect - 1),
            shrunken_effect = shrunken, standardised_effect = effect / fit[["sigma"]], se = fit[["se"]][, j], statistic = fit[["t"]][, j], df = fit[["df"]][, j], p = p[, j], fdr = p.adjust(p[, j], "BH"),
            method = fit[["engine"]], stringsAsFactors = FALSE
        )
    }))
}
known <- data[!duplicated(data[["feature_id"]]), c("feature_id", "uniprot", "assay", "panel")]
rows_of_features <- function(ids) known[match(ids, known[["feature_id"]]), ]

# Words for the direction, so that nobody has to know which group was the reference
direction <- function(results) {
    label <- model[["effect_label"]]
    up <- if (is.null(label)) NULL else label[["up"]]
    down <- if (is.null(label)) NULL else label[["down"]]
    first <- sub("( in | difference | per SD of ).*$", "", results[["contrast"]])
    if (kind == "categorical") {
        pair <- strsplit(first, "-", fixed = TRUE)
        up <- vapply(pair, function(x) paste("higher in", x[1], "than in", x[2]), "")
        down <- vapply(pair, function(x) paste("lower in", x[1], "than in", x[2]), "")
    } else if (is.null(up)) {
        up <- paste("rises with", model[["trait"]])
        down <- paste("falls with", model[["trait"]])
    }
    words <- ifelse(results[["effect"]] > 0, up, down)
    group <- results[["kind"]]
    words[group == "difference"] <- ifelse(results[["effect"]] > 0, "effect is higher", "effect is lower")[group == "difference"]
    ifelse(is.na(results[["effect"]]), NA, words)
}

# --- values below the limit of detection -----------------------------------------------------------------------

# Left-censored regression: a value below the LOD only says that the true value is below it
censored <- function(set, results) {
    X <- set[["design"]][["X"]]
    L <- set[["design"]][["L"]]
    share <- 100 * rowMeans(set[["below"]], na.rm = TRUE)
    ids <- rownames(set[["values"]])[which(share > 5 & share < 100)]
    traits <- set[["design"]][["trait_columns"]]
    cluster <- if (repeated(set[["info"]])) set[["info"]][[random[1]]] else NULL
    rows <- parallel::mclapply(ids, function(id) {
        y <- set[["values"]][id, ]
        low <- set[["below"]][id, ] %in% 1
        limit <- set[["lod"]][id, ]
        ok <- !is.na(y) & !(low & is.na(limit))
        y[low] <- limit[low]
        out <- data.frame(feature_id = id, contrast = colnames(L), censored_effect = NA_real_, censored_p = NA_real_, detection_p = NA_real_)
        frame <- list(y = survival::Surv(y[ok], !low[ok], type = "left"), X = X[ok, , drop = FALSE], cluster = if (is.null(cluster)) seq_len(sum(ok)) else cluster[ok])
        fit <- tryCatch(suppressWarnings(survival::survreg(y ~ 0 + X, data = frame, dist = "gaussian", cluster = if (is.null(cluster)) NULL else cluster)), error = function(e) NULL)
        if (!is.null(fit) && !anyNA(coef(fit)) && all(is.finite(coef(fit)))) {
            k <- ncol(X)
            out[["censored_effect"]] <- as.numeric(t(L) %*% coef(fit))
            error <- sqrt(diag(t(L) %*% vcov(fit)[seq_len(k), seq_len(k)] %*% L))
            out[["censored_p"]] <- 2 * pnorm(-abs(out[["censored_effect"]] / error))
        }
        if (share[id] >= 25 && share[id] <= 75) {
            seen <- as.numeric(!low[ok])
            two <- tryCatch(suppressWarnings(list(glm.fit(X[ok, , drop = FALSE], seen, family = binomial()), glm.fit(X[ok, setdiff(colnames(X), traits), drop = FALSE], seen, family = binomial()))), error = function(e) NULL)
            if (!is.null(two)) out[["detection_p"]] <- pchisq(two[[2]][["deviance"]] - two[[1]][["deviance"]], length(traits), lower.tail = FALSE)
        }
        out
    }, mc.cores = CPUS)
    extra <- do.call(rbind, rows)
    at <- match(paste(results[["feature_id"]], results[["contrast"]]), if (is.null(extra)) character() else paste(extra[["feature_id"]], extra[["contrast"]]))
    for (column in c("censored_effect", "censored_p", "detection_p")) results[[column]] <- if (is.null(extra)) NA_real_ else extra[[column]][at]
    percent <- share[results[["feature_id"]]]
    results[["percent_below_lod"]] <- percent
    ratio <- results[["censored_effect"]] / results[["effect"]]
    results[["lod_check"]] <- ifelse(is.na(percent), "no_lod", ifelse(percent <= 5, "not_needed", ifelse(is.na(ratio), "not_possible", ifelse(ratio < 0, "sign_change", ifelse(ratio >= KEEP & results[["censored_p"]] < 0.05, "robust", "attenuated")))))
    results
}

# --- checks of the significant proteins ----------------------------------------------------------------------------

robustness <- function(set, results) {
    hits <- results[which(results[["significant"]] == "yes"), ]
    hits <- hits[order(hits[["p"]], method = "radix"), ]
    ids <- head(unique(hits[["feature_id"]]), MAX_CHECKED)
    hits <- hits[hits[["feature_id"]] %in% ids, ]
    if (nrow(hits) == 0) return(NULL)
    values <- set[["values"]][ids, , drop = FALSE]
    info <- set[["info"]]
    design <- set[["design"]]
    row <- match(hits[["feature_id"]], ids)
    column <- match(hits[["contrast"]], colnames(design[["L"]]))
    again <- function(values, keep = rep(TRUE, nrow(info)), extra = NULL) {
        one <- if (all(keep) && is.null(extra)) design else tryCatch(build_design(info[keep, ], values[, keep, drop = FALSE], extra), error = function(e) NULL)
        if (is.null(one) || isTRUE(one[["confounded"]]) || !identical(colnames(one[["L"]]), colnames(design[["L"]]))) return(NULL)
        fit <- tryCatch(fit_model(values[, keep, drop = FALSE], info[keep, ], one, moderate = FALSE), error = function(e) NULL)
        if (is.null(fit)) return(NULL)
        list(effect = fit[["effect"]][cbind(row, column)], p = p_value(fit)[cbind(row, column)])
    }
    rows <- list()
    add <- function(name, effect, p, strict = TRUE) {
        ratio <- effect / hits[["effect"]]
        result <- ifelse(is.na(ratio), "not_possible", ifelse(ratio < 0, "sign_change", ifelse(ratio >= KEEP & (!strict | p < 0.05), "pass", "fail")))
        rows[[length(rows) + 1]] <<- data.frame(model = model[["name"]], contrast = hits[["contrast"]], feature_id = hits[["feature_id"]], assay = hits[["assay"]], check = name, result = result, effect = effect, p = p)
    }
    missing <- function(name) rows[[length(rows) + 1]] <<- data.frame(model = model[["name"]], contrast = hits[["contrast"]], feature_id = hits[["feature_id"]], assay = hits[["assay"]], check = name, result = "not_possible", effect = NA_real_, p = NA_real_)

    # Ranks: a few extreme values cannot make the result
    ranks <- t(apply(values, 1, function(x) (rank(x, na.last = "keep") / (sum(!is.na(x)) + 1))))
    ranks <- qnorm(ranks) * apply(values, 1, sd, na.rm = TRUE)
    one <- again(ranks)
    if (is.null(one)) missing("ranks") else add("ranks", one[["effect"]], one[["p"]])
    # Influence: without the sample that moves the result most
    if (repeated(info) || nrow(info) > ncol(design[["X"]]) + 2) {
        H <- design[["X"]] %*% solve(crossprod(design[["X"]]))
        effect <- p <- rep(NA_real_, nrow(hits))
        for (j in unique(column)) {
            weight <- as.numeric(H %*% design[["L"]][, j])
            leverage <- rowSums(H * design[["X"]])
            less <- values
            for (i in seq_len(nrow(values))) {
                ok <- !is.na(values[i, ])
                left <- rep(0, ncol(values))
                left[ok] <- lm.fit(design[["X"]][ok, , drop = FALSE], values[i, ok])[["residuals"]]
                less[i, which.max(abs(left * weight / pmax(1e-6, 1 - leverage)))] <- NA
            }
            one <- again(less)
            if (!is.null(one)) effect[column == j] <- one[["effect"]][column == j]
            if (!is.null(one)) p[column == j] <- one[["p"]][column == j]
        }
        add("most_influential_sample", effect, p)
    }
    # Every plate and every dataset left out once. The number of samples is smaller, so only the size counts
    for (one in list(c("each_dataset", "dataset"), c("each_plate", "plate_of_sample"))) {
        groups <- unique(info[[one[2]]])
        if (length(groups) < 2 || (one[1] == "each_plate" && length(groups) > 24)) next
        fits <- lapply(groups, function(group) again(values, info[[one[2]]] != group))
        fits <- fits[!vapply(fits, is.null, logical(1))]
        if (!length(fits)) {
            missing(one[1])
            next
        }
        effects <- matrix(vapply(fits, function(x) x[["effect"]], numeric(nrow(hits))), nrow = nrow(hits))
        ratio <- effects / hits[["effect"]]
        worst <- apply(ratio, 1, function(x) if (all(is.na(x))) 1L else which.min(x))
        add(one[1], effects[cbind(seq_len(nrow(hits)), worst)], vapply(seq_len(nrow(hits)), function(i) fits[[worst[i]]][["p"]][i], numeric(1)), strict = FALSE)
    }
    if (!is.null(info[["qc_status"]]) && any(info[["qc_status"]] %in% c("FLAG", "FAIL"))) {
        one <- again(values, !(info[["qc_status"]] %in% c("FLAG", "FAIL")))
        if (is.null(one)) missing("without_flagged_samples") else add("without_flagged_samples", one[["effect"]], one[["p"]], strict = FALSE)
    }
    if (!is.null(info[["red_cell_score"]]) && !("@preanalytics" %in% covariates) && sum(nzchar(info[["red_cell_score"]]) & !is.na(info[["red_cell_score"]])) > nrow(info) / 2) {
        one <- again(values, extra = "@preanalytics")
        if (is.null(one)) missing("with_red_cell_score") else add("with_red_cell_score", one[["effect"]], one[["p"]])
    }
    do.call(rbind, rows)
}

# --- time to an event ------------------------------------------------------------------------------------------------

survival_rows <- function(set) {
    info <- set[["info"]]
    time <- suppressWarnings(as.numeric(info[[model[["time"]]]]))
    event <- suppressWarnings(as.numeric(info[[model[["event"]]]]))
    if (anyNA(time) || any(time <= 0) || !all(event %in% c(0, 1))) fail("Model '", model[["name"]], "': '", model[["time"]], "' must have numbers above 0, and '", model[["event"]], "' 0 (no event) or 1 (event).")
    if (repeated(info)) fail("Model '", model[["name"]], "': survival models need one sample per person. Choose the first time point with 'subset'.")
    X <- set[["design"]][["X"]][, -1, drop = FALSE]
    per <- sum(event) / (ncol(X) + 1)
    if (per < 10) fail("Model '", model[["name"]], "' has ", sum(event), " events for ", ncol(X) + 1, " parameters. At least 10 events for each parameter are needed. Use fewer covariates.")
    check("Events", "ok", paste0(sum(event), " events in ", length(event), " people, ", round(per), " for each parameter of the model"))
    out <- parallel::mclapply(seq_len(nrow(set[["values"]])), function(i) {
        y <- set[["values"]][i, ]
        ok <- !is.na(y)
        fit <- tryCatch(suppressWarnings(survival::coxph(survival::Surv(time[ok], event[ok]) ~ cbind(protein = y[ok], X[ok, , drop = FALSE]))), error = function(e) NULL)
        if (is.null(fit)) return(rep(NA_real_, 5))
        zph <- tryCatch(survival::cox.zph(fit, terms = FALSE)[["table"]][1, "p"], error = function(e) NA_real_)
        c(coef(fit)[1], sqrt(vcov(fit)[1, 1]), sd(y[ok]), zph, sum(event[ok]))
    }, mc.cores = CPUS)
    out <- do.call(rbind, out)
    p <- 2 * pnorm(-abs(out[, 1] / out[, 2]))
    data.frame(
        analysis = option("analysis"), model = model[["name"]], contrast = paste(model[["event"]], "per", if (value_unit == "on the log2 scale") "doubling" else value_unit), kind = "main", rows_of_features(rownames(set[["values"]])),
        effect = out[, 1], ci_low = out[, 1] - 1.96 * out[, 2], ci_high = out[, 1] + 1.96 * out[, 2], hazard_ratio = exp(out[, 1]), hazard_ratio_per_sd = exp(out[, 1] * out[, 3]),
        se = out[, 2], statistic = out[, 1] / out[, 2], df = Inf, p = p, fdr = p.adjust(p, "BH"), events = out[, 5], proportional_hazards_p = out[, 4], method = "Cox model", stringsAsFactors = FALSE
    )
}

# --- run ------------------------------------------------------------------------------------------------------------------

accounted <- function(design) sub("^@batch$", "dataset", sub("^@plate$", "plate", sub("^@preanalytics$", "red cell score", sub("^@npx_pc", "principal component ", design[["covariates"]]))))
listing <- function(x) if (length(x) < 2) x else paste(paste(head(x, -1), collapse = ", "), "and", tail(x, 1))

if (is_meta) {
    # Connected products share their IDs. Between other products the assays are matched by protein
    products <- lapply(sets, function(info) unique(data[["feature_id"]][data[["dataset"]] == info[["dataset"]][1]]))
    if (length(Reduce(intersect, products)) < 0.2 * min(lengths(products))) {
        share <- aggregate(below_lod ~ dataset + feature_id + uniprot, data, mean)
        share <- share[order(share[["dataset"]], share[["uniprot"]], share[["below_lod"]], share[["feature_id"]], method = "radix"), ]
        share <- share[!duplicated(share[c("dataset", "uniprot")]), ]
        data <- data[paste(data[["dataset"]], data[["feature_id"]]) %in% paste(share[["dataset"]], share[["feature_id"]]), ]
        data[["feature_id"]] <- data[["uniprot"]]
        known <- data[!duplicated(data[["feature_id"]]), c("feature_id", "uniprot", "assay", "panel")]
        check("Assays of the datasets", "note", "The products have different assays. They were matched by protein, and the assay with the fewest values below the LOD was used")
    }
    parts <- lapply(sets, function(info) {
        set <- analyse(info)
        if (DESIGN_ONLY) return(NULL)
        list(set = set, rows = censored(set, result_rows(set, fit_model(set[["values"]], info, set[["design"]]))))
    })
    if (DESIGN_ONLY) finish("checked", "")
    results <- do.call(rbind, lapply(names(parts), function(name) cbind(dataset = name, parts[[name]][["rows"]])))
    each <- split(results, paste(results[["contrast"]], results[["feature_id"]], sep = "\r"))
    joined <- parallel::mclapply(each, function(x) {
        x <- x[is.finite(x[["effect"]]) & is.finite(x[["se"]]), ]
        if (nrow(x) < 2) return(NULL)
        fit <- tryCatch(metafor::rma.uni(yi = x[["effect"]], sei = x[["se"]], method = "REML"), error = function(e) metafor::rma.uni(yi = x[["effect"]], sei = x[["se"]], method = "DL"))
        out <- x[1, c("analysis", "model", "contrast", "kind", "feature_id", "uniprot", "assay", "panel")]
        cbind(out, data.frame(
            effect = as.numeric(fit[["beta"]]), ci_low = fit[["ci.lb"]], ci_high = fit[["ci.ub"]], fold_change = 2^as.numeric(fit[["beta"]]), percent_change = 100 * (2^as.numeric(fit[["beta"]]) - 1), se = fit[["se"]], statistic = fit[["zval"]], df = Inf, p = fit[["pval"]],
            heterogeneity_percent = fit[["I2"]], heterogeneity_p = fit[["QEp"]], datasets = nrow(x), effect_by_dataset = paste0(x[["dataset"]], ": ", formatC(x[["effect"]], digits = 2, format = "f"), collapse = "; "),
            same_direction = if (length(unique(sign(x[["effect"]]))) == 1) "yes" else "no", percent_below_lod = max(c(-Inf, x[["percent_below_lod"]]), na.rm = TRUE),
            lod_check = if ("sign_change" %in% x[["lod_check"]]) "sign_change" else if ("attenuated" %in% x[["lod_check"]]) "attenuated" else x[["lod_check"]][1], method = paste("metafor,", x[["method"]][1])
        ))
    }, mc.cores = CPUS)
    results <- do.call(rbind, joined)
    if (is.null(results)) finish("skipped", "no protein was measured in two datasets")
    results[["percent_below_lod"]][!is.finite(results[["percent_below_lod"]])] <- NA
    results[["fdr"]] <- ave(results[["p"]], results[["contrast"]], FUN = function(p) p.adjust(p, "BH"))
    set <- parts[[1]][["set"]]
    untested <- do.call(rbind, lapply(names(parts), function(name) transform(parts[[name]][["set"]][["untested"]], reason = if (nrow(parts[[name]][["set"]][["untested"]])) paste0(name, ": ", reason) else reason)))
    info <- do.call(rbind, sets)
    engine <- paste("meta-analysis of", length(sets), "datasets")
} else {
    info <- samples
    set <- analyse(info)
    if (DESIGN_ONLY) finish("checked", "")
    # The matrices have all values. Without the long table the parallel workers need much less memory
    rm(data)
    invisible(gc())
    untested <- set[["untested"]]
    if (nrow(set[["values"]]) == 0) finish("skipped", "no protein has enough values", untested = untested)
    if (kind == "survival") {
        results <- survival_rows(set)
        results[["percent_below_lod"]] <- 100 * rowMeans(set[["below"]], na.rm = TRUE)[results[["feature_id"]]]
        results[["lod_check"]] <- ifelse(is.na(results[["percent_below_lod"]]), "no_lod", ifelse(results[["percent_below_lod"]] <= 5, "not_needed", "not_possible"))
        engine <- "Cox model"
    } else {
        fit <- fit_model(set[["values"]], info, set[["design"]])
        results <- censored(set, result_rows(set, fit))
        engine <- fit[["engine"]]
    }
}

# Traits with several levels: the overall test comes first
several_columns <- !is_meta && kind != "survival" && length(set[["design"]][["trait_columns"]]) > 1
if (several_columns) {
    columns <- rownames(set[["design"]][["L"]])[rowSums(abs(set[["design"]][["L"]])) > 0]
    overall <- overall_test(set[["values"]], info, set[["design"]], columns)
    names(overall) <- rownames(set[["values"]])
    results[["overall_p"]] <- overall[results[["feature_id"]]]
    results[["overall_fdr"]] <- p.adjust(overall, "BH")[results[["feature_id"]]]
}
if (kind == "ordinal" && !is_meta && is.null(modifier) && length(model[["levels"]]) > 2) {
    present <- as.character(model[["levels"]])[as.character(model[["levels"]]) %in% info[[model[["trait"]]]]]
    if (length(present) > 2) {
        extra <- vapply(present[-c(1, 2)], function(level) as.numeric(info[[model[["trait"]]]] == level), numeric(nrow(info)))
        colnames(extra) <- paste0("extra", seq_len(ncol(extra)))
        free <- overall_test(set[["values"]], info, list(X = cbind(set[["design"]][["X"]], extra)), colnames(extra))
        results[["not_linear_p"]] <- free[match(results[["feature_id"]], rownames(set[["values"]]))]
    }
}
results[["significant"]] <- ifelse(results[["fdr"]] < FDR & (if (several_columns) results[["overall_fdr"]] < FDR else TRUE), "yes", "no")
if (isTRUE(model[["nonlinear"]])) {
    # The three columns of a curve have no meaning alone. One row per protein has the overall test
    results <- results[results[["contrast"]] == results[["contrast"]][1], ]
    results[["contrast"]] <- paste(model[["trait"]], "curve")
    curve <- set[["values"]]
    third <- info[[model[["trait"]]]]
    third <- transformed(third)
    low <- third <= quantile(third, 1 / 3)
    high <- third >= quantile(third, 2 / 3)
    # The effect shown is the difference between the highest and the lowest third, only as a description
    results[["effect"]] <- (rowMeans(curve[, high, drop = FALSE], na.rm = TRUE) - rowMeans(curve[, low, drop = FALSE], na.rm = TRUE))[results[["feature_id"]]]
    results[["fold_change"]] <- 2^results[["effect"]]
    results[["percent_change"]] <- 100 * (results[["fold_change"]] - 1)
    results[c("ci_low", "ci_high", "se", "shrunken_effect", "standardised_effect", "statistic", "censored_effect", "censored_p")] <- NA_real_
    results[["p"]] <- results[["overall_p"]]
    results[["fdr"]] <- results[["overall_fdr"]]
    results[["significant"]] <- ifelse(results[["fdr"]] < FDR, "yes", "no")
    results[["lod_check"]] <- ifelse(results[["lod_check"]] %in% c("no_lod", "not_needed"), results[["lod_check"]], "not_possible")
}
results[["significant"]][is.na(results[["significant"]])] <- "no"
results[["direction"]] <- direction(results)
if (!is.null(technical) && kind != "survival") {
    sd <- tapply(technical[["sd"]], technical[["feature_id"]], function(x) if (all(is.na(x))) NA_real_ else max(x, na.rm = TRUE))
    results[["technical_sd"]] <- as.numeric(sd[results[["feature_id"]]])
    results[["effect_in_technical_sd"]] <- abs(results[["effect"]]) / results[["technical_sd"]]
}

# Numbers and means of the groups
values <- if (is_meta) NULL else set[["values"]]
if (!is_meta) {
    at <- match(results[["feature_id"]], rownames(values))
    results[["samples"]] <- rowSums(!is.na(values))[at]
    if (kind %in% c("binary", "categorical", "ordinal")) {
        levels <- unique(c(as.character(model[["reference"]]), as.character(model[["levels"]]), sort(unique(info[[model[["trait"]]]]))))
        for (level in levels[levels %in% info[[model[["trait"]]]]]) {
            own <- info[[model[["trait"]]]] == level
            results[[paste0("samples_", level)]] <- rowSums(!is.na(values[, own, drop = FALSE]))[at]
            results[[paste0("mean_", level)]] <- rowMeans(values[, own, drop = FALSE], na.rm = TRUE)[at]
            results[[paste0("percent_below_lod_", level)]] <- 100 * rowMeans(set[["below"]][, own, drop = FALSE], na.rm = TRUE)[at]
        }
    }
}

robust <- if (option("skip_robustness", "no") == "yes" || is_meta || kind == "survival" || isTRUE(model[["nonlinear"]])) NULL else robustness(set, results)

# How to read the result: what could have been found, and whether the P values look as they should
context <- do.call(rbind, lapply(unique(results[["contrast"]]), function(name) {
    one <- results[results[["contrast"]] == name & is.finite(results[["p"]]), ]
    hits <- one[one[["significant"]] == "yes", ]
    strict <- FDR / nrow(one)
    smallest <- (qt(1 - strict / 2, one[["df"]]) + qt(0.8, one[["df"]])) * one[["se"]] + min_effect
    inflation <- median(qchisq(one[["p"]], 1, lower.tail = FALSE)) / qchisq(0.5, 1)
    real <- tryCatch(1 - propTrueNull(one[["p"]]), error = function(e) NA_real_)
    ranks <- NA_real_
    if (kind == "binary" && !is_meta && one[["kind"]][1] == "main") ranks <- 2 / choose(nrow(info), sum(info[[model[["trait"]]]] == model[["reference"]]))
    high <- mean(one[["p"]] > 0.9)
    words <- if (nrow(one) < 100) "There are too few proteins to judge the distribution of the P values." else if (high > 0.2) "There are more large P values than expected. The model may not fit the data." else if (inflation > 1.5) "Many proteins show small P values. This can be a broad effect of the trait, or something else that differs between the samples, such as handling." else "The P values are distributed as expected."
    data.frame(
        analysis = option("analysis"), model = model[["name"]], contrast = name, tested = nrow(one), significant = nrow(hits), up = sum(hits[["effect"]] > 0, na.rm = TRUE), down = sum(hits[["effect"]] < 0, na.rm = TRUE),
        smallest_p = min(one[["p"]]), detectable_effect = median(smallest, na.rm = TRUE), inflation = inflation, share_with_effect = real, smallest_rank_p = ranks, p_values = words
    )
}))

# Single values of the clearest proteins, so that everybody can see what a result looks like in the data
shown <- if (kind != "survival") do.call(rbind, lapply(unique(results[["contrast"]]), function(name) {
    hits <- results[results[["contrast"]] == name & results[["significant"]] == "yes", ]
    ids <- head(hits[["feature_id"]][order(hits[["p"]], hits[["feature_id"]], method = "radix")], MAX_SHOWN)
    do.call(rbind, lapply(if (is_meta) lapply(parts, `[[`, "set") else list(set), function(one) do.call(rbind, lapply(intersect(ids, rownames(one[["values"]])), function(id) {
        y <- one[["values"]][id, ]
        data.frame(
            contrast = name, feature_id = id, assay = rows_of_features(id)[["assay"]], dataset = one[["info"]][["dataset"]], trait = one[["info"]][[model[["trait"]]]],
            subgroup = if (is.null(modifier)) "" else one[["info"]][[modifier]], value = y, below_lod = ifelse(one[["below"]][id, ] %in% 1, "yes", "no"), lod = one[["lod"]][id, ], row.names = NULL
        )[!is.na(y), ]
    }))))
}))
if (!is.null(shown) && kind != "continuous") {
    order_of_groups <- unique(c(as.character(model[["reference"]]), as.character(model[["levels"]]), sort(unique(shown[["trait"]]), method = "radix")))
    shown <- shown[order(match(shown[["contrast"]], unique(shown[["contrast"]])), match(shown[["feature_id"]], unique(shown[["feature_id"]])), match(shown[["trait"]], order_of_groups)), ]
}
# Level and spread of each protein. The spread should not depend much on the level
noise <- if (!is_meta && kind != "survival") data.frame(rows_of_features(rownames(set[["values"]]))[c("feature_id", "assay")], mean = rowMeans(set[["values"]], na.rm = TRUE), residual_sd = fit[["sigma"]], row.names = NULL)

changed <- !is.null(model[["transform"]]) && model[["transform"]] != "none"
verb <- switch(kind, binary = "was compared between the groups with", categorical = "was compared between the groups with", continuous = paste0("was related to ", model[["trait"]], if (changed) paste0(" (changed with ", model[["transform"]], ")"), " with"), ordinal = paste0("was tested for a steady change over the levels of ", model[["trait"]], " with"), survival = "was related to the time to the event with")
what <- switch(sub(" .*", "", engine), limma = "a linear model", dream = "a mixed model for repeated measurements", Cox = "a Cox model", "a model in each dataset, and the results were joined with a random-effects meta-analysis")
used <- accounted(set[["design"]])
sentence <- paste0("Each protein ", verb, " ", what, if (length(used)) paste0(" that accounts for ", listing(used)), if (!is.null(modifier)) paste0(", separately by ", modifier), ".")
order <- order(match(results[["contrast"]], unique(results[["contrast"]])), results[["p"]], results[["feature_id"]], method = "radix")
if (is_score) results <- results[setdiff(names(results), c("fold_change", "percent_change"))]
first <- c("analysis", "model", "contrast", "kind", "feature_id", "uniprot", "assay", "panel", "direction", "effect", "ci_low", "ci_high", "fold_change", "percent_change", "hazard_ratio", "hazard_ratio_per_sd", "p", "fdr", "significant", "overall_p", "overall_fdr", "percent_below_lod", "lod_check")
results <- results[order, c(intersect(first, names(results)), setdiff(names(results), first))]
finish("done", "", results, robust, untested, context, c(if (changed) list(transform = model[["transform"]]), list(
    method = engine, sentence = sentence, trait = model[["trait"]], trait_type = kind, effect_label = model[["effect_label"]], unit = model[["unit"]], unit_size = model[["unit_size"]], value_unit = value_unit, samples = nrow(info),
    people = people_of(info), datasets = as.list(unique(info[["dataset"]])), accounted_for = as.list(used), modifier = modifier, fdr = FDR, min_effect = min_effect,
    checked = if (is.null(robust)) 0 else length(unique(robust[["feature_id"]]))
)), shown, noise)
