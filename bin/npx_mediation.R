#!/usr/bin/env Rscript
#
# How much of the effect of an exposure on an outcome could run through a protein?
#   exposure to protein   linear model with the covariates of the model and the common causes of exposure and protein
#   protein to outcome    linear or logistic model with the exposure, exposure times protein, the covariates, and the common causes
#                         of the outcome with the exposure or the protein
#   indirect effect       averaged over the people: what changes if only the protein changes as the exposure changes it
#   interval              the people are drawn again with repetition
#   weak point            how strong an unknown common cause of protein and outcome must be to explain the result (E-value)
# The exposure is the trait of the model. Only the order in time, which the user confirms, gives the result a direction.
#

source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "npx_common.R"))
FDR <- as.numeric(option("fdr", "0.05"))
DRAWS <- as.integer(option("draws", "1000"))
MOST <- 50 # proteins that get an indirect effect with an interval
SMALLEST <- 50 # people
# The same for groups of proteins that rise and fall together. Only the words differ
THING <- if (identical(option("groups"), "yes")) "group of proteins" else "protein"
THINGS <- if (identical(option("groups"), "yes")) "groups of proteins" else "proteins"
RNGkind("L'Ecuyer-CMRG")
set.seed(as.integer(option("seed", "1")))

model <- jsonlite::fromJSON(option("model"), simplifyVector = TRUE)
asked <- model[["mediation"]]
binary <- asked[["outcome_type"]] == "binary"
finish <- function(status, reason, facts = list(), results = NULL) {
    if (is.null(results)) results <- data.frame(feature_id = character(), uniprot = character(), assay = character(), p = numeric(), fdr = numeric())
    write_tsv(results, "_mediation.tsv")
    facts <- c(list(analysis = option("analysis"), name = model[["name"]], question = model[["question"]], status = status, reason = reason, exposure = model[["trait"]], outcome = asked[["outcome"]], order = asked[["order"]], notes = as.list(notes)), facts)
    writeLines(jsonlite::toJSON(facts, auto_unbox = TRUE, null = "null", na = "null", digits = 6, pretty = TRUE), paste0(PREFIX, "_mediation.json"))
    message(model[["name"]], ": ", status, if (nzchar(reason)) paste0(", ", reason))
    quit(status = 0)
}

# --- people --------------------------------------------------------------------------------------

data <- load_values(args[["npx"]])
covariates <- as.character(unlist(model[["covariates"]]))
covariates <- covariates[!startsWith(covariates, "@")]
causes <- lapply(asked[["common_causes"]], function(x) as.character(unlist(x)))
people <- load_people(args[["samples"]], data[["key"]], model, unique(c(model[["trait"]], asked[["outcome"]], covariates, unlist(causes, use.names = FALSE))))
if (nrow(people) < SMALLEST) finish("skipped", paste0("only ", nrow(people), " people have all values, and at least ", SMALLEST, " are needed"))
if (model[["trait_type"]] == "binary") {
    level <- setdiff(unique(people[[model[["trait"]]]]), as.character(model[["reference"]]))
    if (length(level) != 1) finish("skipped", "this analysis has only one group of the exposure")
    exposure <- as.numeric(people[[model[["trait"]]]] == level)
    step <- paste(level, "instead of", model[["reference"]])
} else {
    exposure <- numeric_or_na(people[[model[["trait"]]]])
    exposure <- (exposure - mean(exposure)) / sd(exposure)
    step <- paste("one standard deviation more of", model[["trait"]])
}
outcome <- numeric_or_na(people[[asked[["outcome"]]]])
if (anyNA(outcome)) finish("skipped", paste0("the outcome '", asked[["outcome"]], "' has values that are not numbers"))
if (binary && !all(outcome %in% 0:1)) finish("skipped", paste0("the outcome '", asked[["outcome"]], "' must be 0 or 1"))
if (binary && min(table(factor(outcome, 0:1))) < 20) finish("skipped", "fewer than 20 people with or without the outcome")
if (length(unique(exposure)) < 2 || length(unique(outcome)) < 2) finish("skipped", "the exposure or the outcome is the same for everybody")
batch <- if (length(unique(people[["dataset"]])) > 1) model.matrix(~dataset, people)[, -1, drop = FALSE]
# One set of columns for each of the two steps
Z_protein <- cbind(design_of(people, unique(c(covariates, causes[["exposure_protein"]]))), batch)
Z_outcome <- cbind(design_of(people, unique(c(covariates, causes[["exposure_outcome"]], causes[["protein_outcome"]]))), batch)
known <- one_assay(data)
X <- matrix_of(data, people, known)
X <- X[, colSums(!is.na(X)) >= SMALLEST, drop = FALSE]
X <- X[, apply(X, 2, sd, na.rm = TRUE) > 0, drop = FALSE]
if (!ncol(X)) finish("skipped", paste("no", THING, "has enough values"))

# --- which proteins lie on the way? ------------------------------------------------------------------------

# Both steps must be there. The larger P value of the two is a careful test of both together
family <- if (binary) binomial() else gaussian()
# One matrix for each step, because lm() cannot use a matrix without columns, as in a model without covariates
steps <- do.call(rbind, parallel::mclapply(seq_len(ncol(X)), function(j) {
    ok <- !is.na(X[, j])
    m <- (X[ok, j] - mean(X[ok, j])) / sd(X[ok, j])
    first <- summary(lm(m ~ cbind(exposure, Z_protein)[ok, , drop = FALSE]))[["coefficients"]]
    second <- summary(suppressWarnings(glm(outcome[ok] ~ cbind(m, cbind(exposure, Z_outcome)[ok, , drop = FALSE]), family = family)))[["coefficients"]]
    c(people = sum(ok), exposure_to_protein = first[2, 1], exposure_to_protein_p = first[2, 4], protein_to_outcome = second[2, 1], protein_to_outcome_p = second[2, 4])
}, mc.cores = CPUS))
at <- match(colnames(X), known[["feature_id"]])
results <- cbind(data.frame(analysis = option("analysis"), model = model[["name"]], feature_id = colnames(X), uniprot = known[["uniprot"]][at], assay = known[["assay"]][at]), steps)
results[["p"]] <- pmax(results[["exposure_to_protein_p"]], results[["protein_to_outcome_p"]])
results[["fdr"]] <- p.adjust(results[["p"]], "BH")
results[["on_the_way"]] <- ifelse(results[["fdr"]] < FDR, "possible", "not shown")

# --- how much? -----------------------------------------------------------------------------------------------

# Mean outcome if the exposure is a and the protein is as with the exposure b
effects <- function(i, j) {
    m <- X[i, j]
    x <- exposure[i]
    z_protein <- cbind(1, Z_protein[i, , drop = FALSE])
    z_outcome <- cbind(1, Z_outcome[i, , drop = FALSE])
    one <- lm.fit(cbind(x, z_protein), m)
    M <- cbind(m, x, m * x, z_outcome)
    two <- if (binary) suppressWarnings(glm.fit(M, outcome[i], family = binomial())) else lm.fit(M, outcome[i])
    a <- ifelse(is.na(coef(one)), 0, coef(one))
    b <- ifelse(is.na(coef(two)), 0, coef(two))
    # What differs between people of the same exposure is kept. The logistic model is not linear, so it is averaged over its spread
    rest <- if (binary) quantile(one[["residuals"]], (seq_len(15) - 0.5) / 15, names = FALSE) else 0
    low <- if (all(x %in% 0:1)) 0 else mean(x) - 0.5
    mean_of <- function(at, protein_at) {
        base <- drop(a[1] * protein_at + z_protein %*% a[-1])
        line <- drop(b[2] * at + z_outcome %*% b[-(1:3)])
        mean(vapply(rest, function(r) mean((if (binary) plogis else identity)(line + (b[1] + b[3] * at) * (base + r))), 0))
    }
    with_all <- mean_of(low + 1, low + 1)
    without_protein <- mean_of(low + 1, low)
    nothing <- mean_of(low, low)
    c(indirect = with_all - without_protein, direct = without_protein - nothing, total = with_all - nothing, ratio = if (binary) with_all / without_protein else exp(0.91 * (with_all - without_protein) / sd(outcome[i])))
}
chosen <- which(results[["fdr"]] < FDR)
chosen <- chosen[order(results[["p"]][chosen])][seq_len(min(MOST, length(chosen)))]
if (length(chosen) < sum(results[["fdr"]] < FDR)) note("The size of the effect was calculated for the ", MOST, " ", THINGS, " with the smallest P values")
found <- parallel::mclapply(chosen, function(j) {
    ok <- which(!is.na(X[, j]))
    now <- effects(ok, j)
    drawn <- vapply(seq_len(DRAWS), function(k) effects(ok[sample.int(length(ok), replace = TRUE)], j), numeric(4))
    limits <- apply(drawn, 1, quantile, c(0.025, 0.975), na.rm = TRUE)
    # E-value of VanderWeele and Ding: a common cause must be linked to the protein and to the outcome by at least this risk ratio
    e_value <- function(r) if (r < 1) e_value(1 / r) else r + sqrt(r * (r - 1))
    edge <- if (limits[1, "ratio"] <= 1 && limits[2, "ratio"] >= 1) 1 else if (now[["ratio"]] > 1) limits[1, "ratio"] else limits[2, "ratio"]
    data.frame(
        indirect_effect = now[["indirect"]], indirect_low = limits[1, "indirect"], indirect_high = limits[2, "indirect"], direct_effect = now[["direct"]], total_effect = now[["total"]], total_low = limits[1, "total"], total_high = limits[2, "total"],
        percent_through_protein = if (limits[1, "total"] * limits[2, "total"] > 0 && now[["indirect"]] * now[["total"]] > 0) min(100, 100 * now[["indirect"]] / now[["total"]]) else NA_real_, e_value = e_value(now[["ratio"]]), e_value_of_interval = e_value(edge)
    )
}, mc.cores = CPUS)
broken <- vapply(found, inherits, TRUE, "try-error")
if (any(broken)) stop(found[[which(broken)[1]]])
more <- c("indirect_effect", "indirect_low", "indirect_high", "direct_effect", "total_effect", "total_low", "total_high", "percent_through_protein", "e_value", "e_value_of_interval")
results[more] <- NA_real_
if (length(chosen)) results[chosen, more] <- do.call(rbind, found)[more]
results <- results[order(results[["p"]], results[["feature_id"]], method = "radix"), ]

# --- in words ------------------------------------------------------------------------------------------------------

possible <- sum(results[["fdr"]] < FDR)
in_time <- asked[["order"]] == "in_time"
sentence <- paste0(if (possible) paste0(possible, " of ", nrow(results), " ", THINGS, " could lie on the way from ", model[["trait"]], " to ", asked[["outcome"]]) else paste0("No ", THING, " was found on the way from ", model[["trait"]], " to ", asked[["outcome"]]), ".")
if (!in_time) note("Exploratory only: it is not confirmed that the exposure came before the protein and the protein before the outcome. The outcome may have changed the protein, and the data would look the same")
if (!length(c(covariates, unlist(causes)))) note("The model has no covariates. Every common cause of exposure, protein and outcome, for example age, can look like an effect through the protein")
note(if (THING == "protein") "Each protein was tested alone. Proteins that rise and fall together share the same effect, so the percentages must not be added" else "Each group is one number for a person, which stands for all proteins of the group. It does not show which of them matters")
note("Common causes that were not measured can explain the result. The E-value says how strong they must be: close to 1 means that a weak one is enough")
finish("done", "", list(step = step, outcome_type = asked[["outcome_type"]], sentence = sentence, people = nrow(people), tested = nrow(results), possible = possible, covariates = as.list(covariates), common_causes = if (length(causes)) lapply(causes, as.list), thing = THING), results)
