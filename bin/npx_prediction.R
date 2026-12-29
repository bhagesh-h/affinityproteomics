#!/usr/bin/env Rscript
#
# How well do the proteins predict the trait of a model, and do they add something to the clinical variables?
#   three models   clinical variables alone, proteins alone, and both together (elastic net, glmnet)
#   validation     repeated cross-validation. Every choice is made again without the people who are predicted
#   comparison     a random forest (ranger), which also finds curves and combinations of proteins
#   small panel    how good is the prediction with only 1, 2, 3, 5, 10, 20 or 50 proteins?
#   datasets       each dataset predicted by a model of the other datasets, and datasets that were kept back (validate_on)
#   final model    fitted to all people, as a table that can be applied to another study with --score_models
# The clinical variables are the covariates of the model. They are never penalised.
#

suppressPackageStartupMessages(library(survival))

source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "npx_common.R"))
FOLDS <- as.integer(option("folds", "5"))
REPEATS <- as.integer(option("repeats", "5"))
RESAMPLES <- 500 # for the intervals in datasets that were not used for the training
SMALLEST <- 20 # people in the smaller group, or events
ALPHAS <- c(0.5, 1) # mixture of the elastic net, 1 is the lasso
SIZES <- c(1, 2, 3, 5, 10, 20, 50) # proteins in a small panel
TREES <- 500 # of the random forest
LOSS <- 0.01 # a small panel may be worse than all proteins by this much
# The same numbers with one core and with several
RNGkind("L'Ecuyer-CMRG")
SEED <- as.integer(option("seed", "1"))
set.seed(SEED)

model <- jsonlite::fromJSON(option("model"), simplifyVector = TRUE)
kind <- model[["trait_type"]]
analysis <- option("analysis")
tables <- list(performance = "model", calibration = "model", decisions = "threshold", proteins = "feature_id", people = "sample_id", subgroups = "group", final = "term", panels = "proteins", small_panel = "feature_id")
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
# The proteins in the order in which the lasso lets them in, and the ridge regression with the first ones
both_scaled <- function(i, own) cbind(if (!is.null(own[["clinical"]])) scaled(Z[i, , drop = FALSE], own[["clinical"]]), scaled(X[i, , drop = FALSE], own[["proteins"]]))
own_scaling <- function(i, with_clinical) list(clinical = if (with_clinical && ncol(Z)) scaling(Z[i, , drop = FALSE]), proteins = scaling(X[i, , drop = FALSE]))
entry_order <- function(i, with_clinical) {
    M <- both_scaled(i, own_scaling(i, with_clinical))
    free <- ncol(M) - ncol(X)
    fit <- suppressWarnings(glmnet::glmnet(M, rows(outcome, i), family = family, alpha = 1, penalty.factor = rep(0:1, c(free, ncol(X))), standardize = FALSE, nlambda = 200, dfmax = free + 2 * max(SIZES)))
    beta <- as.matrix(fit[["beta"]])[free + seq_len(ncol(X)), , drop = FALSE]
    first <- apply(beta != 0, 1, function(x) if (any(x)) which(x)[1] else NA_integer_)
    order(first, -abs(beta[cbind(seq_along(first), ifelse(is.na(first), 1L, first))]))[seq_len(sum(!is.na(first)))]
}
fit_panel <- function(i, panel, with_clinical) {
    own <- own_scaling(i, with_clinical)
    M <- both_scaled(i, own)
    free <- ncol(M) - ncol(X)
    used <- c(seq_len(free), free + panel)
    # glmnet needs two columns. A column of zeros gets no weight
    fit <- suppressWarnings(glmnet::cv.glmnet(cbind(M[, used, drop = FALSE], 0), rows(outcome, i), family = family, alpha = 0, foldid = make_folds(i, 10), penalty.factor = rep(0:1, c(free, length(panel) + 1)), standardize = FALSE, lambda.min.ratio = 1e-6))
    found <- as.matrix(coef(fit, s = "lambda.min"))[, 1]
    beta <- numeric(ncol(M))
    beta[used] <- (if (kind == "survival") found else found[-1])[seq_along(used)]
    c(own, list(start = if (kind == "survival") 0 else found[[1]], beta = beta))
}
predicted <- function(fit, i) {
    M <- cbind(if (!is.null(fit[["clinical"]])) scaled(Z[i, , drop = FALSE], fit[["clinical"]]), if (!is.null(fit[["proteins"]])) scaled(X[i, , drop = FALSE], fit[["proteins"]]))
    as.numeric(fit[["start"]] + M %*% fit[["beta"]])
}
# Many decision trees. They need no straight line and no sum of effects, and are only used for a comparison
fit_forest <- function(i, out, seed) {
    own <- own_scaling(i, TRUE)
    M <- both_scaled(i, own)
    N <- both_scaled(out, own)
    colnames(M) <- colnames(N) <- paste0("x", seq_len(ncol(M)))
    y <- rows(outcome, i)
    forest <- function(...) ranger::ranger(x = M, num.trees = TREES, num.threads = 1, seed = seed, ...)
    # Survival: the usual search for the best place to split takes hours in large studies. The best of five random places is as good
    fit <- if (kind == "survival") forest(y = y, splitrule = "extratrees", num.random.splits = 5) else if (kind == "binary") forest(y = factor(y, 0:1), probability = TRUE) else forest(y = y)
    found <- predict(fit, N, num.threads = 1)
    # A sum over time of the risk for survival. Only the order of the people is used
    if (kind == "survival") rowSums(found[["chf"]]) else if (kind == "binary") found[["predictions"]][, "1"] else found[["predictions"]]
}
NAMES <- c(clinical = "Clinical variables", proteins = "Proteins", both = "Clinical variables and proteins", forest = "Random forest")
used <- if (ncol(Z)) c("clinical", "proteins", "both") else "proteins"
best <- if (ncol(Z)) "both" else "proteins"
sizes <- SIZES[SIZES < ncol(X)]
if (!ncol(Z)) note("The model has no covariates, so there is nothing to compare with. Whether the proteins add something to age, sex and the usual clinical variables is not known")
fit_all <- function(i) sapply(used, function(name) if (name == "clinical") fit_clinical(i) else fit_net(i, name == "both"), simplify = FALSE)

# --- validation -------------------------------------------------------------------------------------

training <- which(!held)
jobs <- expand.grid(fold = seq_len(FOLDS), turn = seq_len(REPEATS))
folds <- lapply(seq_len(REPEATS), function(turn) make_folds(training, FOLDS))
done <- in_parallel(seq_len(nrow(jobs)), function(j) {
    out <- training[folds[[jobs[["turn"]][j]]] == jobs[["fold"]][j]]
    inside <- setdiff(training, out)
    fits <- fit_all(inside)
    entered <- entry_order(inside, best == "both")
    panels <- lapply(sizes, function(size) predicted(fit_panel(inside, head(entered, size), best == "both"), out))
    list(out = out, entered = entered, panels = panels, predicted = c(lapply(fits, predicted, out), list(forest = fit_forest(inside, out, SEED + j))), chosen = colnames(X)[(if (is.null(fits[["both"]])) fits[["proteins"]][["beta"]] else fits[["both"]][["beta"]][-seq_len(ncol(Z))]) != 0])
}, CPUS)
broken <- vapply(done, inherits, TRUE, "try-error")
if (any(broken)) stop(done[[which(broken)[1]]])
# One column for each repeat
guess <- sapply(c(used, "forest"), function(name) {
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
# The same for every fold of every repeat. R2 is the ratio of two sums, and a fold has too few people for it. Its linear form is used,
# in which people who are far from the mean count for both sums. The mean over folds of the same size is the R2 of all people
over_folds <- function(all, i) {
    if (kind == "continuous") {
        far <- (outcome - mean(outcome[i]))^2
        spread <- mean(far[i])
    }
    unlist(lapply(seq_len(REPEATS), function(turn) vapply(seq_len(FOLDS), function(fold) {
        at <- i[fold_of[i, turn] == fold]
        if (length(at) < 2) return(NA_real_)
        if (kind == "continuous") {
            left <- mean((outcome[i] - all[i, turn])^2) / spread
            return(1 - left - mean((outcome[at] - all[at, turn])^2 - left * far[at]) / spread)
        }
        quality(rows(outcome, at), all[at, turn], rep(1L, length(at)))
    }, 0)))
}
RANGE <- c(if (kind == "continuous") -Inf else 0, 1)
performance <- function(all, i, validation) {
    values <- sapply(names(all), function(name) over_repeats(all[[name]], i))
    if (validation == INTERNAL) {
        drawn <- sapply(all, over_folds, i)
        interval <- function(x, value, range = c(-Inf, Inf)) interval_of_folds(value, x, FOLDS, range)
    } else {
        # The model is fixed here. People are drawn again with repetition, the same for all models, so that the difference has an interval as well
        draws <- lapply(seq_len(RESAMPLES), function(b) i[sample.int(length(i), replace = TRUE)])
        drawn <- do.call(rbind, parallel::mclapply(draws, function(draw) vapply(all, over_repeats, 0, draw), mc.cores = CPUS))
        interval <- function(x, ...) unname(quantile(x, c(0.025, 0.975), na.rm = TRUE))
    }
    table <- data.frame(analysis = analysis, model = model[["name"]], validation = validation, uses = unname(NAMES[names(all)]), measure = measure, value = unname(values), ci_low = NA_real_, ci_high = NA_real_, people = length(i))
    for (k in seq_along(all)) table[k, c("ci_low", "ci_high")] <- interval(drawn[, k], values[[k]], RANGE)
    difference <- function(name, more, less) {
        if (!all(c(more, less) %in% names(all))) return(NULL)
        gain <- interval(drawn[, more] - drawn[, less], values[[more]] - values[[less]])
        data.frame(analysis = analysis, model = model[["name"]], validation = validation, uses = name, measure = measure, value = unname(values[more] - values[less]), ci_low = gain[1], ci_high = gain[2], people = length(i))
    }
    rbind(table, difference("Gain from the proteins", "both", "clinical"), difference("Gain from the random forest", "forest", best))
}
INTERNAL <- "cross-validation"
results <- performance(guess, training, INTERNAL)

# Does the prediction hold in a dataset that was not used for the training?
enough <- function(i) if (kind == "continuous") length(i) >= SMALLEST else if (kind == "binary") min(table(factor(outcome[i], 0:1))) >= 10 else sum(outcome[i, "status"]) >= 10
# One column with the prediction of these people for each model
tested_in <- function(fits, i, out) lapply(c(lapply(fits, predicted, out), list(forest = fit_forest(i, out, SEED))), function(x) matrix(replace(rep(NA_real_, nrow(people)), out, x)))
sets <- split(training, people[["dataset"]][training])
if (length(sets) > 1) for (name in names(sets)) {
    rest <- setdiff(training, sets[[name]])
    if (!enough(sets[[name]]) || !enough(rest)) next
    results <- rbind(results, performance(tested_in(fit_all(rest), rest, sets[[name]]), sets[[name]], paste("dataset", name, "predicted by the others")))
}
final <- fit_all(training)
external <- NULL
if (any(held)) {
    out <- which(held)
    fold_of[out, ] <- 1L
    if (enough(out)) {
        external <- tested_in(final, training, out)
        results <- rbind(results, performance(external, out, "kept back"))
    } else {
        note("The datasets that were kept back have too few people for a validation")
    }
}

# --- are the predicted numbers right? -----------------------------------------------------------------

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

# --- how few proteins are enough? ----------------------------------------------------------------------

small <- lapply(seq_along(sizes), function(k) {
    all <- matrix(NA_real_, nrow(people), REPEATS)
    for (j in seq_len(nrow(jobs))) all[done[[j]][["out"]], jobs[["turn"]][j]] <- done[[j]][["panels"]][[k]]
    all
})
compared <- c(small, guess[best])
values <- vapply(compared, over_repeats, 0, training)
folded <- vapply(compared, over_folds, numeric(FOLDS * REPEATS), training)
full <- length(compared)
limits <- function(M, value, ...) t(vapply(seq_along(value), function(k) interval_of_folds(value[[k]], M[, k], FOLDS, ...), c(0, 0)))
alone <- limits(folded, values, RANGE)
lost <- limits(folded[, full] - folded, values[full] - values)
panels <- data.frame(model = model[["name"]], proteins = c(sizes, NA), uses = c(rep("small panel", length(sizes)), "elastic net of all proteins"), measure = measure, value = values, ci_low = alone[, 1], ci_high = alone[, 2], loss = values[full] - values, loss_low = lost[, 1], loss_high = lost[, 2])
useful <- if ("clinical" %in% used) results[results[["uses"]] == "Gain from the proteins" & results[["validation"]] == INTERNAL, "ci_low"] > 0 else panels[["ci_low"]][full] > if (kind == "continuous") 0 else 0.5
few <- if (useful) which(panels[["loss"]][-full] <= LOSS)[1] else NA
small_panel <- NULL
if (!is.na(few)) {
    entered <- head(entry_order(training, best == "both"), sizes[few])
    at <- match(colnames(X)[entered], known[["feature_id"]])
    often <- rowMeans(vapply(done, function(one) entered %in% head(one[["entered"]], sizes[few]), logical(length(entered))) |> matrix(nrow = length(entered)))
    small_panel <- data.frame(model = model[["name"]], order = seq_along(entered), feature_id = colnames(X)[entered], uniprot = known[["uniprot"]][at], assay = known[["assay"]][at], chosen_percent = 100 * often, weight = tail(fit_panel(training, entered, best == "both")[["beta"]], ncol(X))[entered])
}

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
as_score <- function(name, fit) {
    weight <- tail(fit[["beta"]], ncol(X))
    kept <- weight != 0
    if (!any(kept)) return(NULL)
    score <- data.frame(
        score = paste0(PREFIX, name), platform = if (is.null(data[["platform"]])) "olink" else data[["platform"]][1], uniprot = known[["uniprot"]][at][kept], coefficient = weight[kept], mean = fit[["proteins"]][["center"]][kept],
        sd = fit[["proteins"]][["spread"]][kept], intercept = unname(fit[["start"]]), predicts = if (identical(model[["trait"]], "age")) "age" else "other", source = paste("this study, model", model[["name"]]), licence = "own result"
    )
    # A protein complex is found again with its first protein
    score[["uniprot"]] <- sub("[_;, ].*$", "", score[["uniprot"]])
    score[!duplicated(score[["uniprot"]]), ]
}
scores <- rbind(as_score("_proteins", final[["proteins"]]), if (!is.null(small_panel)) as_score("_small_panel", fit_panel(training, match(small_panel[["feature_id"]], colnames(X)), FALSE)))
if (is.null(scores)) note("No protein was chosen for the final model of the proteins alone") else write_tsv(scores, "_score_model.tsv")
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
curves <- pick("Gain from the random forest")
sentences <- c(sentences, paste0(
    "A random forest, which also finds curves and combinations of proteins, reached ", shown(pick(NAMES[["forest"]])), ". ",
    if (curves[["ci_low"]] > 0) "This is better, so a sum of straight lines misses a part of the relation: " else if (curves[["ci_high"]] < 0) "This is worse, so the simpler model is enough: " else "It is not shown that this is better or worse: ", "difference ", shown(curves), "."
))
if (!is.null(external)) sentences <- c(sentences, paste0("In the people who were kept back it reached ", shown(pick(NAMES[[best]], "kept back")), ".")) else note("Only validated inside this study. In other people a prediction is usually worse")
if (!is.null(small_panel)) {
    sentences <- c(sentences, paste0("A small panel is enough: with ", nrow(small_panel), if (nrow(small_panel) == 1) " protein" else " proteins", if (best == "both") " and the clinical variables", " the prediction reached ", shown(panels[few, ]), "."))
    note("The size of the small panel was chosen with the same people. Test the panel in other people before you use it, for example with --score_models")
} else if (useful) {
    sentences <- c(sentences, paste0("No panel of up to ", max(sizes), " proteins is as good as all proteins."))
}
slope <- calibration[["slope"]][calibration[["uses"]] == NAMES[[best]]][1]
if (kind != "continuous" && pick(NAMES[[best]])[["value"]] > 0.98) {
    note("The people are separated almost completely, so it cannot be judged if the predicted values are right. Check that the difference is not technical, for example the plate or the handling of the samples")
} else if (is.finite(slope) && (slope < 0.8 || slope > 1.25)) note("The predicted values are too ", if (slope < 0.8) "extreme" else "close to each other", " (calibration slope ", number(slope), ", ideal is 1)")
if (kind == "binary") note("The predicted probabilities belong to the mixture of groups in this study. If the groups were chosen, as in a case-control study, they are not the risk of a person in the population")
if (length(unique(people[["dataset"]])) > 1) note("The datasets were connected with samples of all people before the validation. This step does not know the trait")
if (length(training) < 200) note("With fewer than 200 people the chosen model depends much on who took part. The true uncertainty is often larger than the intervals of the cross-validation")
note("For research only, not for decisions about patients")

# --- a draft for the report of the study ------------------------------------------------------------------------

# What the pipeline knows for the items of the TRIPOD+AI statement. The rest has to be written by the authors
tripod <- function() {
    short <- function(x) formatC(x, digits = 3, format = "fg", flag = "#") |> sub(pattern = "\\.$", replacement = "")
    middle <- function(x) if (all(is.na(x))) "" else paste0(short(median(x, na.rm = TRUE)), " (", paste(short(quantile(x, c(0.25, 0.75), na.rm = TRUE)), collapse = " to "), ")")
    share <- function(x) paste0(sum(x), " (", round(100 * mean(x)), "%)")
    several <- length(unique(people[["dataset"]])) > 1
    # People, outcome, clinical variables and the strongest proteins, for each source of people
    sources <- c(list(`Model development` = training), if (several) split(seq_len(nrow(people)), paste("Dataset", people[["dataset"]])), if (any(held)) list(`Kept back` = which(held)))
    strongest <- proteins[order(-abs(proteins[["weight"]]))[seq_len(min(5, sum(proteins[["weight"]] != 0)))], ]
    row <- function(name, value) paste0("| ", name, " | ", paste(vapply(sources, value, ""), collapse = " | "), " |")
    described <- c(
        paste0("| | ", paste(names(sources), collapse = " | "), " |"), paste0("| --- |", strrep(" --- |", length(sources))),
        row("People", function(i) as.character(length(i))),
        if (kind == "binary") row(paste0(main, ": ", level), function(i) share(outcome[i] == 1)),
        if (kind == "continuous") row(main, function(i) middle(outcome[i])),
        if (kind == "survival") c(row(paste0("With the event (", main[2], ")"), function(i) share(outcome[i, "status"] == 1)), row(paste0("Time of observation (", main[1], ")"), function(i) middle(outcome[i, "time"]))),
        unlist(lapply(clinical, function(name) {
            x <- numeric_or_na(people[[name]])
            if (!anyNA(x)) return(row(name, function(i) middle(x[i])))
            vapply(sort(unique(people[[name]]), method = "radix"), function(one) row(paste0(name, ": ", one), function(i) share(people[[name]][i] == one)), "")
        })),
        row("Missing protein values", function(i) paste0(short(100 * mean(is.na(X[i, , drop = FALSE]))), "%")),
        vapply(seq_len(nrow(strongest)), function(k) row(paste("Protein", strongest[["assay"]][k]), function(i) middle(X[i, strongest[["feature_id"]][k]])), "")
    )
    count <- function(i) paste0(length(i), " people", if (kind == "binary") paste0(" (", sum(outcome[i]), " ", level, ")") else if (kind == "survival") paste0(" (", sum(outcome[i, "status"]), " with the event)"))
    file <- function(name) paste0("`", PREFIX, "_", name, ".tsv`")
    link <- c(binary = "The result x becomes a probability with 1 / (1 + exp(-x))", continuous = "The result is the predicted value", survival = "The result is a risk compared with other people, on the logarithmic scale. It is not the probability of an event until a certain time")[[kind]]
    across <- results[startsWith(results[["validation"]], "dataset ") & results[["uses"]] == NAMES[[best]], ]
    tested <- !is.null(external)
    lines <- c(
        "# Draft for the TRIPOD+AI checklist", "",
        paste0("Question: ", model[["question"]]), "",
        "The numbers are the items of the [TRIPOD+AI statement](https://doi.org/10.1136/bmj-2023-078378). Read the original text of each item. This draft has only what the pipeline knows. The other files that are named here are in the same folder.", "",
        "## Filled in", "",
        paste0("- **4, objectives:** development of a prediction model with internal validation", if (tested) paste0(", and evaluation in people who were kept back (dataset ", paste(unique(people[["dataset"]][held]), collapse = ", "), ")")),
        if (!is.null(model[["subset"]])) paste0("- **6b, who was included:** only samples with ", model[["subset"]][["column"]], " = ", paste(unlist(c(model[["subset"]][["equals"]], model[["subset"]][["in"]])), collapse = " or ")),
        "- **7, preparation of the data:** only values that passed the quality control, see the folder `quality_control/`",
        paste0("- **8a, outcome:** ", switch(kind, binary = paste0(main, ", ", level, " compared with ", reference), continuous = paste0(main, ", a number"), survival = paste0("time until the event, columns ", main[1], " and ", main[2]))),
        paste0("- **9a, choice of the predictors:** ", if (length(clinical)) paste0("clinical variables that were chosen by the authors: ", paste(clinical, collapse = ", ")) else "no clinical variables", ". All ", ncol(X), " proteins with a value for at least 80% of the people of the development were offered. If a protein was measured by several assays, the one with the fewest values below the limit of detection was used"),
        paste0("- **10, size of the study:** ", training_events, " ", what, if (ncol(Z)) paste0(", ", round(per_variable), " for each clinical variable"), ". The pipeline needs at least ", SMALLEST, ", and 10 for each clinical variable. It does not calculate a sample size"),
        "- **11, missing data:** people without a value for the outcome or a clinical variable are not used. A missing protein value is replaced by the mean of the people of the training",
        paste0("- **12a, use of the data:** ", count(training), " for the development, ", REPEATS, " times cross-validation with ", FOLDS, " parts", if (any(held)) paste0(". Kept back: ", count(which(held)), if (!tested) ", too few for an evaluation")),
        "- **12b, handling of the predictors:** each predictor has a linear effect. Mean and standard deviation come from the people of the training only",
        paste0("- **12c, type of the model:** elastic net (glmnet ", packageVersion("glmnet"), "). The mixture (", paste(ALPHAS, collapse = " or "), ") and the strength of the penalty were chosen with 10 parts of the training", if (ncol(Z)) ". The clinical variables have no penalty", ". All steps were repeated in each part of the cross-validation. For comparison: a random forest (ranger ", packageVersion("ranger"), ") with ", TREES, " trees", if (kind == "survival") ", split at the best of 5 random places", ", and the other settings as given by the package"),
        if (nrow(across)) "- **12d, differences between the datasets:** each dataset was predicted by a model of the others",
        paste0("- **12e, measures:** ", measure, " with a 95% interval from the results of the folds, corrected for the people that the trainings have in common (Nadeau and Bengio 2003)", if (kind == "binary") ", calibration and net benefit" else " and calibration", if (ncol(Z)) ". The model with proteins is compared with the clinical variables alone", if (any(results[["validation"]] != INTERNAL)) paste0(". In datasets that were not used for the training, the interval is from ", RESAMPLES, " samples of the people (bootstrap)")),
        if (tested) "- **12f and 24, updating:** the model was not changed after the evaluation",
        if (kind == "binary") "- **13, class imbalance:** no method was used",
        paste0("- **14, fairness:** no method was used. ", if (is.null(subgroups)) "The study has no groups by sex or age that are large enough for a separate result" else paste0("The performance by sex or age is in ", file("subgroups"))),
        paste0("- **15, output:** ", c(binary = "a probability. No threshold was chosen", continuous = "a number", survival = "a relative risk. No threshold was chosen")[[kind]]),
        "- **18f, code:** the pipeline is public, https://github.com/bhagesh-h/affinityproteomics. The versions are in `pipeline_info/`",
        paste0("- **20a, people:** ", length(unique(data[["key"]])), " samples passed the quality control. ", nrow(people), " people are used, each with one sample and without a gap in the outcome and the clinical variables"),
        "- **20b, description of the people:** see the table below", if (tested) "- **20c, comparison of development and evaluation:** see the table below",
        paste0("- **21, people in each analysis:** about ", round(length(training) * (1 - 1 / FOLDS)), " for each model of the cross-validation, ", length(training), " for the final model", if (tested) paste0(", ", sum(held), " for the evaluation")),
        paste0("- **12g and 22, full model:** start value + sum of weight x (value - center) / spread, see ", file("final"), ". ", link),
        paste0("- **23a, performance:** ", paste(sentences, collapse = " "), " All values are in ", file("performance")),
        if (nrow(across)) paste0("- **23b, performance by dataset:** ", paste0(sub(" predicted.*", "", across[["validation"]]), " ", vapply(seq_len(nrow(across)), function(k) shown(across[k, ]), ""), collapse = ", ")),
        "- **26, limits that the pipeline found:**", paste0("  - ", notes),
        "- **27a, missing input:** a missing protein counts like the mean of this study. Check the quality of new samples first", "",
        "### Description of the people", "", "Numbers are the median and the middle half, or people and their share.", "", described, "",
        "## To be written by you", "",
        "- **1 to 3:** title, abstract, medical background, existing models, intended use and users, known inequalities between groups of people",
        "- **5a and 5b:** where the data come from, why they represent the people for whom the prediction is meant, dates",
        "- **6a to 6c:** places, who could take part, treatments",
        "- **7:** was the quality of the data similar for different groups of people?",
        paste0("- **8a to 8c:** how and when the outcome was assessed", if (kind == "survival") ", the time for which the prediction is meant", ", by whom, and did they know the protein values?"),
        "- **9b and 9c:** how and when the clinical variables and the proteins were measured",
        "- **10:** why the study is large enough",
        if (tested) "- **16:** differences between the people of the development and the people who were kept back",
        "- **17 to 19:** ethics, funding, conflicts of interest, protocol, registration, access to the data, involvement of patients and the public",
        "- **25 to 27:** meaning of the results, fairness, limits, who can use the model, next steps", ""
    )
    writeLines(lines, paste0(PREFIX, "_tripod_ai.md"))
}
tripod()

finish("done", "", list(
    trait = paste(main, collapse = ", "), trait_type = kind, measure = measure, sentences = as.list(sentences), clinical = as.list(clinical), people = length(training), events = training_events, proteins_offered = ncol(X), proteins_in_final_model = sum(proteins[["weight"]] != 0),
    folds = FOLDS, repeats = REPEATS, calibration_slope = slope, kept_back = as.list(unique(people[["dataset"]][held]))
), list(performance = results, calibration = calibration, decisions = decisions, proteins = proteins, people = predictions, subgroups = subgroups, final = final_table, panels = panels, small_panel = small_panel))
