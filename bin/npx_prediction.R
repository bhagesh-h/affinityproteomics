#!/usr/bin/env Rscript
#
# How well do the proteins predict the trait of a model, and do they add something to the clinical variables?
#   three models   clinical variables alone, proteins alone, and both together (elastic net, glmnet)
#   validation     repeated cross-validation. Every choice is made again without the people who are predicted
#   datasets       each dataset predicted by a model of the other datasets, and datasets that were kept back (validate_on)
#   final model    fitted to all people, as a table that can be applied to another study with --score_models
# The clinical variables are the covariates of the model. They are never penalised.
#

suppressPackageStartupMessages(library(survival))

source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "npx_common.R"))
FOLDS <- as.integer(option("folds", "5"))
REPEATS <- as.integer(option("repeats", "5"))
RESAMPLES <- 500 # for the intervals
SMALLEST <- 20 # people in the smaller group, or events
ALPHAS <- c(0.5, 1) # mixture of the elastic net, 1 is the lasso
# The same numbers with one core and with several
RNGkind("L'Ecuyer-CMRG")
set.seed(as.integer(option("seed", "1")))

model <- jsonlite::fromJSON(option("model"), simplifyVector = TRUE)
kind <- model[["trait_type"]]
analysis <- option("analysis")
tables <- list(performance = "model", calibration = "model", decisions = "threshold", proteins = "feature_id", people = "sample_id", subgroups = "group", final = "term")
finish <- function(status, reason, facts = list(), results = list()) {
    for (name in names(tables)) {
        table <- results[[name]]
        if (is.null(table)) table <- setNames(data.frame(character()), tables[[name]])
        write_tsv(table, paste0("_", name, ".tsv"))
    }
    facts <- c(list(analysis = analysis, name = model[["name"]], question = model[["question"]], status = status, reason = reason, notes = as.list(notes)), facts)
    writeLines(jsonlite::toJSON(facts, auto_unbox = TRUE, null = "null", na = "null", digits = 6, pretty = TRUE), paste0(PREFIX, "_prediction.json"))
    message(model[["name"]], ": ", status, if (nzchar(reason)) paste0(", ", reason))
    quit(status = 0)
}

# --- people --------------------------------------------------------------------------------------

data <- load_values(args[["npx"]])
clinical <- as.character(unlist(model[["covariates"]]))
clinical <- clinical[!startsWith(clinical, "@")]
main <- if (kind == "survival") c(model[["time"]], model[["event"]]) else model[["trait"]]
people <- load_people(args[["samples"]], data[["key"]], model, c(main, clinical))
if (kind == "binary") {
    reference <- as.character(model[["reference"]])
    level <- setdiff(unique(people[[main]]), reference)
    if (length(level) != 1 || !(reference %in% people[[main]])) finish("skipped", "this analysis has only one of the two groups")
    outcome <- as.numeric(people[[main]] == level)
} else if (kind == "continuous") {
    outcome <- numeric_or_na(people[[main]])
} else {
    outcome <- Surv(numeric_or_na(people[[main[1]]]), numeric_or_na(people[[main[2]]]))
}
held <- people[["dataset"]] %in% as.character(unlist(model[["validate_on"]]))
if (all(held)) finish("skipped", "all datasets of this analysis are kept back with 'validate_on'")
missing_sets <- setdiff(as.character(unlist(model[["validate_on"]])), people[["dataset"]])
if (length(missing_sets)) note("Dataset ", paste(missing_sets, collapse = ", "), " of 'validate_on' is not part of this analysis, because it is not connected with bridge samples. Apply the final model to it with --score_models")
training_events <- if (kind == "binary") min(table(factor(outcome[!held], 0:1))) else if (kind == "continuous") sum(!held) else sum(outcome[!held, "status"])
what <- if (kind == "binary") "people in the smaller group" else if (kind == "continuous") "people" else "people with the event"
if (training_events < SMALLEST) finish("skipped", paste0("only ", training_events, " ", what, ", and a prediction needs at least ", SMALLEST))

# --- clinical variables and proteins ---------------------------------------------------------------

Z <- design_of(people, clinical, !held)
per_variable <- if (ncol(Z)) training_events / ncol(Z) else Inf
if (per_variable < 10) finish("skipped", paste0(training_events, " ", what, " are too few for ", ncol(Z), " clinical variables. At least 10 for each are needed"))
if (per_variable < 20) note("Only ", round(per_variable), " ", what, " for each clinical variable. At least 20 are better")

known <- one_assay(data)
X <- matrix_of(data, people, known)
X <- X[, colMeans(is.na(X[!held, , drop = FALSE])) <= 0.2, drop = FALSE]
if (ncol(X) < 10) finish("skipped", "fewer than 10 proteins have a value for at least 80% of the people")

# --- the models ------------------------------------------------------------------------------------

family <- c(binary = "binomial", continuous = "gaussian", survival = "cox")[[kind]]
rows <- function(y, i) if (is.matrix(y)) y[i, ] else y[i]
# People of each group and each dataset are spread evenly over the folds
make_folds <- function(i, k) {
    y <- rows(outcome, i)
    block <- paste(people[["dataset"]][i], if (kind == "binary") y else if (kind == "survival") y[, "status"] else cut(rank(y, ties.method = "first"), 4, labels = FALSE))
    fold <- integer(length(i))
    start <- 0
    for (one in sort(unique(block), method = "radix")) {
        at <- which(block == one)
        fold[at[sample.int(length(at))]] <- (start + seq_along(at) - 1) %% k + 1
        start <- start + length(at)
    }
    fold
}
# Center, spread and missing values come from the people of the training only
scaling <- function(M) list(center = colMeans(M, na.rm = TRUE), spread = apply(M, 2, sd, na.rm = TRUE))
scaled <- function(M, by) {
    M <- sweep(sweep(M, 2, by[["center"]]), 2, ifelse(by[["spread"]] > 0, by[["spread"]], Inf), "/")
    M[is.na(M)] <- 0
    M
}
fit_clinical <- function(i) {
    by <- scaling(Z[i, , drop = FALSE])
    M <- scaled(Z[i, , drop = FALSE], by)
    y <- rows(outcome, i)
    beta <- suppressWarnings(if (kind == "survival") c(0, coef(coxph(y ~ M))) else coef(glm(y ~ M, family = family)))
    beta[is.na(beta)] <- 0
    list(clinical = by, proteins = NULL, start = beta[1], beta = beta[-1])
}
fit_net <- function(i, with_clinical) {
    own <- list(clinical = if (with_clinical && ncol(Z)) scaling(Z[i, , drop = FALSE]), proteins = scaling(X[i, , drop = FALSE]))
    M <- cbind(if (!is.null(own[["clinical"]])) scaled(Z[i, , drop = FALSE], own[["clinical"]]), scaled(X[i, , drop = FALSE], own[["proteins"]]))
    free <- if (is.null(own[["clinical"]])) 0 else ncol(Z)
    inner <- make_folds(i, 10)
    fits <- lapply(ALPHAS, function(alpha) suppressWarnings(glmnet::cv.glmnet(M, rows(outcome, i), family = family, alpha = alpha, foldid = inner, penalty.factor = rep(0:1, c(free, ncol(M) - free)), standardize = FALSE)))
    best <- fits[[which.min(vapply(fits, function(fit) min(fit[["cvm"]]), 0))]]
    beta <- as.matrix(coef(best, s = "lambda.min"))[, 1]
    c(own, list(start = if (kind == "survival") 0 else beta[1], beta = if (kind == "survival") beta else beta[-1]))
}
predicted <- function(fit, i) {
    M <- cbind(if (!is.null(fit[["clinical"]])) scaled(Z[i, , drop = FALSE], fit[["clinical"]]), if (!is.null(fit[["proteins"]])) scaled(X[i, , drop = FALSE], fit[["proteins"]]))
    as.numeric(fit[["start"]] + M %*% fit[["beta"]])
}
NAMES <- c(clinical = "Clinical variables", proteins = "Proteins", both = "Clinical variables and proteins")
used <- if (ncol(Z)) names(NAMES) else "proteins"
if (!ncol(Z)) note("The model has no covariates, so there is nothing to compare with. Whether the proteins add something to age, sex and the usual clinical variables is not known")
fit_all <- function(i) sapply(used, function(name) if (name == "clinical") fit_clinical(i) else fit_net(i, name == "both"), simplify = FALSE)

# --- validation -------------------------------------------------------------------------------------

training <- which(!held)
jobs <- expand.grid(fold = seq_len(FOLDS), turn = seq_len(REPEATS))
folds <- lapply(seq_len(REPEATS), function(turn) make_folds(training, FOLDS))
done <- parallel::mclapply(seq_len(nrow(jobs)), function(j) {
    out <- training[folds[[jobs[["turn"]][j]]] == jobs[["fold"]][j]]
    fits <- fit_all(setdiff(training, out))
    list(out = out, predicted = lapply(fits, predicted, out), chosen = colnames(X)[(if (is.null(fits[["both"]])) fits[["proteins"]][["beta"]] else fits[["both"]][["beta"]][-seq_len(ncol(Z))]) != 0])
}, mc.cores = CPUS)
broken <- vapply(done, inherits, TRUE, "try-error")
if (any(broken)) stop(done[[which(broken)[1]]])
# One column for each repeat
guess <- sapply(used, function(name) {
    all <- matrix(NA_real_, nrow(people), REPEATS)
    for (j in seq_len(nrow(jobs))) all[done[[j]][["out"]], jobs[["turn"]][j]] <- done[[j]][["predicted"]][[name]]
    all
}, simplify = FALSE)
fold_of <- matrix(1L, nrow(people), REPEATS)
fold_of[training, ] <- do.call(cbind, folds)

# People are compared within a fold, because each fold has its own model
quality <- function(y, x, strata) {
    if (kind == "continuous") return(1 - sum((y - x)^2) / sum((y - mean(y))^2))
    tryCatch(unname(concordance(y ~ x + strata(strata), reverse = kind == "survival")[["concordance"]]), error = function(e) NA_real_)
}
measure <- c(binary = "AUC", continuous = "R2", survival = "C-index")[[kind]]
over_repeats <- function(all, i) mean(vapply(seq_len(ncol(all)), function(turn) quality(rows(outcome, i), all[i, turn], fold_of[i, turn]), 0), na.rm = TRUE)
performance <- function(all, i, validation) {
    # People are drawn again with repetition, the same for all models, so that the difference has an interval as well
    draws <- lapply(seq_len(RESAMPLES), function(b) i[sample.int(length(i), replace = TRUE)])
    values <- sapply(names(all), function(name) over_repeats(all[[name]], i))
    drawn <- do.call(rbind, parallel::mclapply(draws, function(draw) vapply(all, over_repeats, 0, draw), mc.cores = CPUS))
    interval <- function(x) unname(quantile(x, c(0.025, 0.975), na.rm = TRUE))
    table <- data.frame(analysis = analysis, model = model[["name"]], validation = validation, uses = unname(NAMES[names(all)]), measure = measure, value = unname(values), ci_low = NA_real_, ci_high = NA_real_, people = length(i))
    for (k in seq_along(all)) table[k, c("ci_low", "ci_high")] <- interval(drawn[, k])
    if (all(c("clinical", "both") %in% names(all))) {
        gain <- interval(drawn[, "both"] - drawn[, "clinical"])
        table <- rbind(table, data.frame(analysis = analysis, model = model[["name"]], validation = validation, uses = "Gain from the proteins", measure = measure, value = unname(values["both"] - values["clinical"]), ci_low = gain[1], ci_high = gain[2], people = length(i)))
    }
    table
}
INTERNAL <- "cross-validation"
results <- performance(guess, training, INTERNAL)

# Does the prediction hold in a dataset that was not used for the training?
enough <- function(i) if (kind == "continuous") length(i) >= SMALLEST else if (kind == "binary") min(table(factor(outcome[i], 0:1))) >= 10 else sum(outcome[i, "status"]) >= 10
sets <- split(training, people[["dataset"]][training])
if (length(sets) > 1) for (name in names(sets)) {
    rest <- setdiff(training, sets[[name]])
    if (!enough(sets[[name]]) || !enough(rest)) next
    results <- rbind(results, performance(lapply(fit_all(rest), function(fit) matrix(replace(rep(NA_real_, nrow(people)), sets[[name]], predicted(fit, sets[[name]])))), sets[[name]], paste("dataset", name, "predicted by the others")))
}
final <- fit_all(training)
external <- NULL
if (any(held)) {
    out <- which(held)
    fold_of[out, ] <- 1L
    if (enough(out)) {
        external <- lapply(final, function(fit) matrix(replace(rep(NA_real_, nrow(people)), out, predicted(fit, out))))
        results <- rbind(results, performance(external, out, "kept back"))
    } else {
        note("The datasets that were kept back have too few people for a validation")
    }
}

# --- are the predicted numbers right? -----------------------------------------------------------------

best <- if ("both" %in% used) "both" else "proteins"
risk <- function(x) if (kind == "binary") plogis(x) else x
calibration <- do.call(rbind, lapply(used, function(name) {
    x <- rowMeans(guess[[name]][training, , drop = FALSE])
    y <- rows(outcome, training)
    line <- suppressWarnings(if (kind == "survival") coef(coxph(y ~ x)) else coef(glm(y ~ x, family = family)))
    if (kind == "survival") return(data.frame(model = model[["name"]], uses = NAMES[[name]], slope = line[[1]], group = NA, people = length(training), predicted = NA_real_, observed = NA_real_))
    group <- cut(rank(x, ties.method = "first"), 5, labels = FALSE)
    data.frame(model = model[["name"]], uses = NAMES[[name]], slope = line[[2]], group = 1:5, people = as.integer(table(group)), predicted = as.numeric(tapply(risk(x), group, mean)), observed = as.numeric(tapply(y, group, mean)))
}))
# Net benefit: people who are found, minus people who are treated for nothing, weighted by the threshold
decisions <- if (kind == "binary") {
    y <- outcome[training]
    thresholds <- seq(0.05, 0.95, 0.05)
    benefit <- function(treated, p) mean(treated & y == 1) - mean(treated & y == 0) * p / (1 - p)
    do.call(rbind, c(
        list(data.frame(threshold = thresholds, uses = "Everybody", net_benefit = vapply(thresholds, function(p) benefit(rep(TRUE, length(y)), p), 0)), data.frame(threshold = thresholds, uses = "Nobody", net_benefit = 0)),
        lapply(used, function(name) data.frame(threshold = thresholds, uses = NAMES[[name]], net_benefit = vapply(thresholds, function(p) benefit(plogis(rowMeans(guess[[name]][training, , drop = FALSE])) >= p, p), 0)))
    ))
}
groups <- list()
for (name in intersect(c("sex", "reported_sex"), names(people))) for (one in setdiff(sort(unique(people[[name]][training])), "")) groups[[paste0(name, ": ", one)]] <- training[people[[name]][training] == one]
if ("age" %in% names(people)) {
    age <- numeric_or_na(people[["age"]][training])
    if (sum(!is.na(age)) >= 2 * SMALLEST) {
        middle <- median(age, na.rm = TRUE)
        groups[[paste("age up to", signif(middle, 3))]] <- training[!is.na(age) & age <= middle]
        groups[[paste("age above", signif(middle, 3))]] <- training[!is.na(age) & age > middle]
    }
}
groups <- groups[vapply(groups, enough, TRUE)]
subgroups <- do.call(rbind, lapply(names(groups), function(name) {
    row <- performance(guess[best], groups[[name]], INTERNAL)
    cbind(group = name, row[c("uses", "measure", "value", "ci_low", "ci_high", "people")])
}))

# --- the final model -------------------------------------------------------------------------------------

chosen <- table(factor(unlist(lapply(done, `[[`, "chosen")), colnames(X))) / nrow(jobs)
at <- match(colnames(X), known[["feature_id"]])
protein_weights <- function(name) tail(final[[name]][["beta"]], ncol(X))
proteins <- data.frame(model = model[["name"]], feature_id = colnames(X), uniprot = known[["uniprot"]][at], assay = known[["assay"]][at], chosen_percent = 100 * as.numeric(chosen), weight = unname(protein_weights(best)))
proteins <- proteins[proteins[["chosen_percent"]] > 0 | proteins[["weight"]] != 0, ]
proteins <- proteins[order(-proteins[["chosen_percent"]], -abs(proteins[["weight"]]), proteins[["feature_id"]], method = "radix"), ]
one <- final[[best]]
final_table <- data.frame(term = "start value", kind = "start value", uniprot = NA, assay = NA, weight = unname(one[["start"]]), center = NA_real_, spread = NA_real_)
if (!is.null(one[["clinical"]])) final_table <- rbind(final_table, data.frame(term = colnames(Z), kind = "clinical variable", uniprot = NA, assay = NA, weight = unname(head(one[["beta"]], ncol(Z))), center = one[["clinical"]][["center"]], spread = one[["clinical"]][["spread"]]))
kept <- protein_weights(best) != 0
if (any(kept)) final_table <- rbind(final_table, data.frame(term = colnames(X)[kept], kind = "protein", uniprot = known[["uniprot"]][at][kept], assay = known[["assay"]][at][kept], weight = unname(protein_weights(best)[kept]), center = one[["proteins"]][["center"]][kept], spread = one[["proteins"]][["spread"]][kept]))
# The proteins alone, in the format of --score_models
kept <- protein_weights("proteins") != 0
if (any(kept)) {
    score <- data.frame(
        score = paste0(PREFIX, "_proteins"), platform = if (is.null(data[["platform"]])) "olink" else data[["platform"]][1], uniprot = known[["uniprot"]][at][kept], coefficient = protein_weights("proteins")[kept], mean = final[["proteins"]][["proteins"]][["center"]][kept],
        sd = final[["proteins"]][["proteins"]][["spread"]][kept], intercept = unname(final[["proteins"]][["start"]]), predicts = if (identical(model[["trait"]], "age")) "age" else "other", source = paste("this study, model", model[["name"]]), licence = "own result"
    )
    # A protein complex is found again with its first protein
    score[["uniprot"]] <- sub("[_;, ].*$", "", score[["uniprot"]])
    write_tsv(score[!duplicated(score[["uniprot"]]), ], "_score_model.tsv")
} else {
    note("No protein was chosen for the final model of the proteins alone")
}
predictions <- people[c("dataset", "sample_id")]
predictions[["fold"]] <- ifelse(held, "kept back", "cross-validation")
for (name in used) predictions[[paste0("predicted_by_", name)]] <- risk(ifelse(held, if (is.null(external)) NA_real_ else external[[name]][, 1], rowMeans(guess[[name]])))

# --- in words ------------------------------------------------------------------------------------------------

number <- function(x) formatC(x, digits = 2, format = "f")
shown <- function(row) paste0(number(row[["value"]]), " (95% interval ", number(row[["ci_low"]]), " to ", number(row[["ci_high"]]), ")")
pick <- function(uses, validation = INTERNAL) results[results[["uses"]] == uses & results[["validation"]] == validation, ]
scale <- c(binary = "AUC, 0.5 is chance and 1 is perfect", continuous = "R2, the part of the differences that is explained", survival = "C-index, 0.5 is chance and 1 is perfect")[[kind]]
sentences <- paste0("With the ", tolower(NAMES[[best]]), " the prediction reached ", shown(pick(NAMES[[best]])), ". The measure is the ", scale, ".")
if ("clinical" %in% used) {
    gain <- pick("Gain from the proteins")
    sentences <- c(sentences, paste0("The clinical variables alone (", paste(clinical, collapse = ", "), ") reached ", shown(pick(NAMES[["clinical"]])), ". ", if (gain[["ci_low"]] > 0) "The proteins add to them: " else "It is not shown that the proteins add to them: ", "difference ", shown(gain), "."))
}
if (!is.null(external)) sentences <- c(sentences, paste0("In the people who were kept back it reached ", shown(pick(NAMES[[best]], "kept back")), ".")) else note("Only validated inside this study. In other people a prediction is usually worse")
slope <- calibration[["slope"]][calibration[["uses"]] == NAMES[[best]]][1]
if (kind != "continuous" && pick(NAMES[[best]])[["value"]] > 0.98) {
    note("The people are separated almost completely, so it cannot be judged if the predicted values are right. Check that the difference is not technical, for example the plate or the handling of the samples")
} else if (is.finite(slope) && (slope < 0.8 || slope > 1.25)) note("The predicted values are too ", if (slope < 0.8) "extreme" else "close to each other", " (calibration slope ", number(slope), ", ideal is 1)")
if (kind == "binary") note("The predicted probabilities belong to the mixture of groups in this study. If the groups were chosen, as in a case-control study, they are not the risk of a person in the population")
if (length(unique(people[["dataset"]])) > 1) note("The datasets were connected with samples of all people before the validation. This step does not know the trait")
note("For research only, not for decisions about patients")

finish("done", "", list(
    trait = paste(main, collapse = ", "), trait_type = kind, measure = measure, sentences = as.list(sentences), clinical = as.list(clinical), people = length(training), events = training_events, proteins_offered = ncol(X), proteins_in_final_model = sum(proteins[["weight"]] != 0),
    folds = FOLDS, repeats = REPEATS, calibration_slope = slope, kept_back = as.list(unique(people[["dataset"]][held]))
), list(performance = results, calibration = calibration, decisions = decisions, proteins = proteins, people = predictions, subgroups = subgroups, final = final_table))
