#!/usr/bin/env Rscript
#
# Does genetics support that a protein influences an outcome?
#   instruments     independent variants with a strong link to the protein
#   randomisation   effect of the protein on the outcome, calculated from these variants (Mendelian randomisation)
#   direction       do the variants explain more of the protein than of the outcome?
#   colocalisation  is it the same variant that changes the protein and the outcome (coloc)?
# Both studies come as summary statistics in local files. Nothing is downloaded, and no genotypes are needed. That is why only
# the best variant of each region is used: the relation between neighbouring variants is not known.
#

suppressPackageStartupMessages(library(data.table))

given <- commandArgs(TRUE)
starts <- grep("^--", given)
args <- lapply(seq_along(starts), function(i) given[seq_len(length(given)) > starts[i] & seq_len(length(given)) < c(starts, length(given) + 1)[i + 1]])
names(args) <- sub("^--", "", given[starts])
option <- function(name, default = NULL) if (length(args[[name]])) args[[name]] else default
PREFIX <- option("prefix")
FDR <- as.numeric(option("fdr", "0.05"))
STRONG <- as.numeric(option("instrument_p", "5e-8"))
WINDOW <- as.numeric(option("window", "1000000")) # variants closer than this are not independent
REGION <- WINDOW / 2 # on both sides of the best variant
SHARED <- 50 # variants of a region that both studies need for the colocalisation
SAME <- 0.8 # probability that is needed to say that both share a variant
setDTthreads(as.integer(option("cpus", "1")))
fail <- function(...) {
    message("ERROR: ", ...)
    quit(status = 1)
}
write_tsv <- function(table, name) {
    table <- as.data.frame(table)
    numbers <- vapply(table, is.double, logical(1))
    table[numbers] <- lapply(table[numbers], function(x) ifelse(is.na(x), NA, formatC(x, digits = 6, format = "g", width = 1)))
    write.table(table, paste0(PREFIX, name), sep = "\t", quote = FALSE, row.names = FALSE, na = "")
}

# --- both studies ----------------------------------------------------------------------------------

# Column names of the GWAS-SSF standard, https://www.ebi.ac.uk/gwas/docs/summary-statistics-format
needed <- c("chromosome", "base_pair_location", "effect_allele", "other_allele", "effect_allele_frequency", "beta", "standard_error", "p_value")
load_study <- function(path, more = character(), optional = character(), may_be_empty = FALSE) {
    # A damaged file stops here, and is not read up to the damage
    packed <- grepl("[.]gz$", path)
    if (packed && system2("gzip", c("-t", shQuote(path))) != 0) fail("The file ", basename(path), " is damaged or not a gz file.")
    source <- if (packed) list(cmd = paste("gzip -dc", shQuote(path))) else list(file = path)
    table <- do.call(fread, c(source, list(na.strings = c("NA", "", "#NA"), showProgress = FALSE)))
    missing <- setdiff(c(needed, more), names(table))
    if (length(missing)) fail("The file ", basename(path), " has no column ", paste0("'", missing, "'", collapse = ", "), ". Use the column names of the GWAS-SSF standard.")
    # Further columns could have the name of something in this script
    table <- table[, intersect(c(needed, more, optional, "rsid"), names(table)), with = FALSE]
    table[, `:=`(chromosome = sub("^chr", "", as.character(chromosome)), effect_allele = toupper(effect_allele), other_allele = toupper(other_allele))]
    before <- nrow(table)
    table <- table[is.finite(beta) & is.finite(standard_error) & standard_error > 0 & is.finite(effect_allele_frequency) & effect_allele_frequency > 0 & effect_allele_frequency < 1]
    if (!nrow(table) && may_be_empty) return(table)
    if (!nrow(table)) fail("The file ", basename(path), " has no variant with an effect, its standard error and an allele frequency.")
    if (nrow(table) < before) message(basename(path), ": ", before - nrow(table), " variants without an effect, its standard error or an allele frequency are not used")
    table
}
# The protein study can come from the genotypes of this run. Then it is small, and it can be without any variant
OWN <- option("own", "no") == "yes"
protein <- load_study(option("proteins"), "uniprot", c("protein", "cis", "epitope"), may_be_empty = OWN)
for (name in c("protein", "cis", "epitope", "rsid")) if (!(name %in% names(protein))) protein[, (name) := NA_character_]
outcome <- load_study(option("outcome"))
protein_n <- as.numeric(option("protein_n"))
outcome_n <- as.numeric(option("outcome_n"))
type <- option("outcome_type")
share <- as.numeric(option("case_fraction", NA))

# The same variant has the same place and the same two alleles, in any order
variant_key <- function(table) table[, paste(chromosome, base_pair_location, pmin(effect_allele, other_allele), pmax(effect_allele, other_allele), sep = ":")]
# Not with := because the table has a column of the same name
set(protein, j = "key", value = variant_key(protein))
set(outcome, j = "key", value = variant_key(outcome))
outcome <- outcome[key %in% protein[["key"]]]
outcome <- outcome[!duplicated(key)]
setkey(outcome, key)
both <- outcome[protein, on = "key", nomatch = NULL]
# Columns of the protein study have the prefix i. The outcome is turned to the same effect allele
turn <- both[["effect_allele"]] != both[["i.effect_allele"]]
both[, `:=`(out_beta = ifelse(turn, -beta, beta), out_se = standard_error, out_freq = ifelse(turn, 1 - effect_allele_frequency, effect_allele_frequency))]
# A/T and C/G variants look the same on both strands. Only the frequency can tell, and not close to one half
pairs <- both[, paste0(pmin(effect_allele, other_allele), pmax(effect_allele, other_allele))]
unclear <- pairs %in% c("AT", "CG") & (abs(both[["i.effect_allele_frequency"]] - 0.5) < 0.08 | abs(both[["out_freq"]] - 0.5) < 0.08)
switched <- pairs %in% c("AT", "CG") & !unclear & (both[["i.effect_allele_frequency"]] > 0.5) != (both[["out_freq"]] > 0.5)
both[switched, `:=`(out_beta = -out_beta, out_freq = 1 - out_freq)]
far <- abs(both[["i.effect_allele_frequency"]] - both[["out_freq"]]) > 0.2
message(sum(unclear), " variants with unclear strand and ", sum(far & !unclear), " variants with a very different frequency are not used")
both <- both[!unclear & !far]

# --- one protein -------------------------------------------------------------------------------------

best_variants <- function(table) {
    table <- table[order(p_value, base_pair_location)]
    kept <- integer()
    left <- which(table[["p_value"]] < STRONG)
    while (length(left)) {
        kept <- c(kept, left[1])
        near <- table[["chromosome"]][left] == table[["chromosome"]][left[1]] & abs(table[["base_pair_location"]][left] - table[["base_pair_location"]][left[1]]) < WINDOW
        left <- left[!near]
    }
    table[kept]
}
# Part of the differences between people that a variant explains
explained <- function(z, n) z^2 / (z^2 + n - 2)
weighted_median <- function(ratio, weight) {
    o <- order(ratio)
    at <- cumsum(weight[o]) / sum(weight) - weight[o] / sum(weight) / 2
    if (at[1] >= 0.5) return(ratio[o][1])
    approx(at, ratio[o], 0.5, rule = 2)[["y"]]
}
joined <- function(bx, by, sy) {
    # Inverse-variance weighted regression through zero. The interval is wider if the variants disagree
    w <- 1 / sy^2
    effect <- sum(w * bx * by) / sum(w * bx^2)
    q <- sum(w * (by - effect * bx)^2)
    c(effect = effect, se = sqrt(max(1, q / (length(bx) - 1)) / sum(w * bx^2)), q_p = pchisq(q, length(bx) - 1, lower.tail = FALSE))
}
colocalisation <- function(name, lead) {
    region <- both[uniprot == name & chromosome == lead[["chromosome"]] & abs(base_pair_location - lead[["base_pair_location"]]) <= REGION]
    region <- region[!duplicated(key)]
    if (nrow(region) < SHARED) return(list(n = nrow(region)))
    side <- function(beta, se, freq, n, kind) c(list(snp = region[["key"]], beta = beta, varbeta = se^2, MAF = pmin(freq, 1 - freq), N = n, type = if (kind == "binary") "cc" else "quant"), if (kind == "binary") list(s = share))
    first <- side(region[["i.beta"]], region[["i.standard_error"]], region[["i.effect_allele_frequency"]], protein_n, "quantitative")
    second <- side(region[["out_beta"]], region[["out_se"]], region[["out_freq"]], outcome_n, type)
    # The answer depends on how likely a shared variant is before looking at the data, so three values are used
    found <- vapply(c(1e-6, 1e-5, 1e-4), function(p12) {
        out <- NULL
        invisible(capture.output(out <- suppressWarnings(coloc::coloc.abf(first, second, p12 = p12))))
        out[["summary"]][c("PP.H3.abf", "PP.H4.abf")]
    }, c(0, 0))
    list(n = nrow(region), different = found[1, 2], same = found[2, 2], same_low = found[2, 1], same_high = found[2, 3])
}

one_protein <- function(name) {
    mine <- protein[uniprot == name]
    row <- data.table(protein_study = option("protein_study"), outcome = option("outcome_name"), uniprot = name, protein = mine[["protein"]][1], variants = 0L, best_variant = NA_character_, cis = NA_character_)
    leads <- best_variants(mine)
    if (!nrow(leads)) return(row[, `:=`(support = "not tested", reason = "no variant with a strong link to the protein")])
    # A variant that changes the binding of the antibody or aptamer changes the measured value and not the protein
    epitope <- tolower(leads[["epitope"]]) %in% c("yes", "true")
    mine <- both[uniprot == name]
    used <- best_variants(mine[, .(key, chromosome, base_pair_location, p_value = i.p_value, bx = i.beta, sx = i.standard_error, by = out_beta, sy = out_se, cis, epitope, rsid = if ("i.rsid" %in% names(mine)) i.rsid else rsid)])
    if (!nrow(used)) return(row[, `:=`(support = "not tested", reason = "none of the strong variants is in the file of the outcome")])
    is_cis <- tolower(used[["cis"]]) %in% c("yes", "true")
    # Variants near the gene of the protein are used alone if there are any. The others often act through other proteins
    if (any(is_cis)) used <- used[is_cis]
    lead <- used[1]
    ratio <- used[["by"]] / used[["bx"]]
    ratio_se <- used[["sy"]] / abs(used[["bx"]])
    single <- nrow(used) == 1
    fit <- if (single) c(effect = ratio, se = ratio_se, q_p = NA) else joined(used[["bx"]], used[["by"]], used[["sy"]])
    z <- fit[["effect"]] / fit[["se"]]
    row[, `:=`(
        variants = nrow(used), best_variant = ifelse(is.na(lead[["rsid"]]), lead[["key"]], lead[["rsid"]]), cis = if (all(is.na(used[["cis"]]))) NA_character_ else if (any(is_cis)) "yes" else "no",
        smallest_f = min((used[["bx"]] / used[["sx"]])^2), method = if (single) "ratio of one variant" else "inverse-variance weighted", effect = fit[["effect"]], ci_low = fit[["effect"]] - 1.96 * fit[["se"]], ci_high = fit[["effect"]] + 1.96 * fit[["se"]],
        p = 2 * pnorm(-abs(z)), variants_disagree_p = fit[["q_p"]]
    )]
    row[, c("weighted_median", "egger_effect", "egger_intercept_p", "without_one") := .(NA_real_, NA_real_, NA_real_, NA_character_)]
    if (nrow(used) >= 3) {
        left_out <- vapply(seq_len(nrow(used)), function(i) joined(used[["bx"]][-i], used[["by"]][-i], used[["sy"]][-i])[["effect"]], 0)
        row[, `:=`(weighted_median = weighted_median(ratio, 1 / ratio_se^2), without_one = if (all(sign(left_out) == sign(fit[["effect"]]))) "same direction" else "direction changes")]
    }
    # MR-Egger is not reliable with few variants
    if (nrow(used) >= 10) {
        flip <- sign(used[["bx"]])
        line <- summary(lm(I(by * flip) ~ I(bx * flip), used, weights = 1 / sy^2))[["coefficients"]]
        row[, `:=`(egger_effect = line[2, 1], egger_intercept_p = line[1, 4])]
    }
    more_protein <- sum(explained(used[["bx"]] / used[["sx"]], protein_n)) > sum(explained(used[["by"]] / used[["sy"]], outcome_n))
    shared <- colocalisation(name, lead)
    row[, `:=`(right_direction = if (more_protein) "yes" else "no", region_variants = shared[["n"]])]
    row[, c("same_variant", "same_variant_low", "same_variant_high", "different_variants") := if (is.null(shared[["same"]])) list(NA_real_, NA_real_, NA_real_, NA_real_) else shared[c("same", "same_low", "same_high", "different")]]
    row[, epitope := if (any(epitope)) "yes" else if (all(is.na(leads[["epitope"]]))) NA_character_ else "no"][]
}
results <- rbindlist(lapply(sort(unique(protein[["uniprot"]]), method = "radix"), one_protein), fill = TRUE)
if (!nrow(results)) results <- data.table(protein_study = character(), outcome = character(), uniprot = character(), protein = character(), variants = integer(), best_variant = character())

# --- what it means ---------------------------------------------------------------------------------------

columns <- list(cis = "", method = "", effect = 0, ci_low = 0, ci_high = 0, p = 0, right_direction = "", same_variant = 0, same_variant_low = 0, different_variants = 0, epitope = "", support = "", reason = "", smallest_f = 0, variants_disagree_p = 0, without_one = "", region_variants = 0L)
for (name in setdiff(names(columns), names(results))) set(results, j = name, value = columns[[name]][NA_integer_])
results[, fdr := p.adjust(p, "BH")]
tested <- is.na(results[["support"]])
judge <- function(row) {
    if (row[["fdr"]] >= FDR) return(c("no effect found", "the variants of the protein do not change the outcome clearly"))
    against <- c(
        if (row[["right_direction"]] == "no") "the variants explain more of the outcome than of the protein, so the outcome may change the protein",
        if (is.na(row[["same_variant"]])) paste0("only ", row[["region_variants"]], " variants of the region are in both files, so it cannot be tested if both have the same variant") else if (row[["same_variant"]] < SAME) paste0("the protein and the outcome do not clearly share a variant (probability ", signif(row[["same_variant"]], 2), ")"),
        if (row[["epitope"]] %in% "yes") "a variant changes the binding of the test, so it may change the measured value and not the protein",
        if (row[["smallest_f"]] < 10) "a variant is only weakly linked to the protein",
        if (row[["without_one"]] %in% "direction changes") "the direction depends on a single variant"
    )
    if (length(against)) return(c("weak", paste(against, collapse = "; ")))
    careful <- c(if (OWN) paste0("the variants were found in the ", format(protein_n, big.mark = ","), " people of this study, so their effect on the protein is probably too large, and the effect on the outcome looks too small"), if (row[["cis"]] %in% "no") "only variants far from the gene of the protein were found, and these often act through other proteins", if (option("people", "unknown") != "separate") "the same people may be in both studies, which can make a weak result look clear", if (row[["same_variant_low"]] < SAME) "the shared variant depends on the assumption about how common shared variants are", if (row[["variants_disagree_p"]] %in% NA) NULL else if (row[["variants_disagree_p"]] < 0.05) "the variants disagree more than expected")
    c("supported", if (length(careful)) paste0("but ", paste(careful, collapse = "; ")) else "")
}
for (i in which(tested)) set(results, i, c("support", "reason"), as.list(judge(as.list(results[i]))))

# What the study itself has observed, if a model asks the same question
observed <- if (length(args[["observed"]])) rbindlist(lapply(args[["observed"]], fread, sep = "\t", quote = "", colClasses = c(contrast = "character")), fill = TRUE)
if (!is.null(observed) && nrow(observed)) {
    observed <- observed[order(fdr)][!duplicated(uniprot), .(uniprot, observed_effect = effect, observed_fdr = fdr)]
    results <- merge(results, observed, by = "uniprot", all.x = TRUE, sort = FALSE)
    results[, same_direction_as_observed := ifelse(is.na(observed_effect) | is.na(effect), NA_character_, ifelse(sign(observed_effect) == sign(effect), "yes", "no"))]
}
first <- c("protein_study", "outcome", "uniprot", "protein", "support", "reason", "effect", "ci_low", "ci_high", "p", "fdr", "method", "variants", "best_variant", "cis", "smallest_f", "right_direction", "same_variant", "same_variant_low", "same_variant_high", "different_variants", "region_variants", "epitope")
setcolorder(results, intersect(first, names(results)))
results <- results[order(match(support, c("supported", "weak", "no effect found", "not tested")), p, uniprot)]
write_tsv(results, "_genetics.tsv")
message(PREFIX, ": ", paste(names(table(results[["support"]])), table(results[["support"]]), sep = ": ", collapse = ", "))
