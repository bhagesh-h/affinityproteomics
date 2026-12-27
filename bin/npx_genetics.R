#!/usr/bin/env Rscript
#
# Does genetics support that a protein influences an outcome?
#   instruments     independent variants with a strong link to the protein
#   randomisation   effect of the protein on the outcome, calculated from these variants (Mendelian randomisation)
#   direction       do the variants explain more of the protein than of the outcome?
#   colocalisation  is it the same variant that changes the protein and the outcome (coloc)?
# Both studies come as summary statistics in local files. Nothing is downloaded, and no genotypes are needed. Without them,
# only the best variant of each region is used, because the relation between neighbouring variants is not known.
# Genotypes of similar people (--linkage) show this relation, their linkage. Then a region can have several independent variants.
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
PANEL_PEOPLE <- 100 # with fewer, the linkage is too uncertain
SEPARATE <- 0.1 # squared correlation. Variants above it are not used together
COVERED <- 0.8 # part of a region, and of the strength of its best variant, that the linkage reference must have
DISTANCE <- 0.04 # between the allele frequencies. In the 1000 Genomes data, populations of Europe have up to 0.024, continents from 0.07 on
FIT <- 2 # mean square of what the signals of a region leave over. 1 is expected, more means that the linkage is wrong
setDTthreads(as.integer(option("cpus", "1")))
fail <- function(...) {
    message("ERROR: ", ...)
    quit(status = 2)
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

# --- linkage between variants, from the genotypes of similar people --------------------------------------

best_variants <- function(table) {
    # The P values of very strong variants are all 0 in many files, so the order comes from the effects
    table <- table[order(-abs(z), base_pair_location)]
    kept <- integer()
    left <- which(table[["p_value"]] < STRONG)
    while (length(left)) {
        kept <- c(kept, left[1])
        near <- table[["chromosome"]][left] == table[["chromosome"]][left[1]] & abs(table[["base_pair_location"]][left] - table[["base_pair_location"]][left[1]]) < WINDOW
        left <- left[!near]
    }
    table[kept]
}
plink <- function(..., threads = "1") {
    log <- suppressWarnings(system2("plink2", c(..., "--threads", threads, "--memory", option("memory", "2000")), stdout = TRUE, stderr = TRUE))
    status <- attr(log, "status")
    # 13 means that no variant is left
    if (!is.null(status) && status != 13) {
        message(paste(log, collapse = "\n"))
        fail("PLINK 2 could not read the linkage reference. Its message is above.")
    }
    is.null(status)
}
# Reads the variants near all instruments and compares their alleles with those of the studies
load_panel <- function(file) {
    strong <- both[i.p_value < STRONG]
    if (!nrow(strong)) return(NULL)
    near <- unique(strong[, best_variants(.SD[, .(chromosome, base_pair_location, p_value = i.p_value, z = i.beta / i.standard_error)]), by = uniprot][, .(chromosome, from = pmax(0, base_pair_location - REGION - 1), to = base_pair_location + REGION)])
    fwrite(near, "regions.bed", sep = "\t", col.names = FALSE, scipen = 50)
    stem <- shQuote(sub("[.](pgen|bed)$", "", file))
    source <- if (grepl("[.]bcf$", file)) c("--bcf", shQuote(file)) else if (grepl("[.]vcf([.]gz)?$", file)) c("--vcf", shQuote(file)) else if (grepl("[.]bgen$", file)) c("--bgen", shQuote(file), "ref-first", "--sample", shQuote(sub("[.]bgen$", ".sample", file))) else if (grepl("[.]bed$", file)) c("--bfile", stem) else c("--pfile", stem, if (file.exists(sub("[.]pgen$", ".pvar.zst", file))) "vzs")
    if (!plink(source, "--allow-extra-chr", "--autosome", "--max-alleles", "2", "--extract", "bed1", "regions.bed", "--set-all-var-ids", "'@:#:$r:$a'", "--new-id-max-allele-len", "50", "truncate", "--rm-dup", "exclude-all", "--geno", "0.05", "--maf", "0.01", "--make-pgen", "--sort-vars", "--out", "panel", threads = option("cpus", "1"))) return(NULL)
    plink("--pfile", "panel", "--freq", "--out", "panel")
    table <- fread("panel.afreq", colClasses = list(character = c("ID", "REF", "ALT")))
    people <- nrow(fread("panel.psam"))
    parts <- tstrsplit(table[["ID"]], ":", fixed = TRUE)
    table[, `:=`(effect = toupper(ALT), key = paste(parts[[1]], parts[[2]], pmin(toupper(REF), toupper(ALT)), pmax(toupper(REF), toupper(ALT)), sep = ":"))]
    study <- both[!duplicated(key)][match(table[["key"]], key)]
    # The correlation belongs to the alternative allele, and the effects of the studies to the effect allele
    turn <- table[["effect"]] != study[["i.effect_allele"]]
    frequency <- ifelse(turn, 1 - table[["ALT_FREQS"]], table[["ALT_FREQS"]])
    pairs <- paste0(pmin(study[["effect_allele"]], study[["other_allele"]]), pmax(study[["effect_allele"]], study[["other_allele"]]))
    switched <- pairs %in% c("AT", "CG") & (frequency > 0.5) != (study[["i.effect_allele_frequency"]] > 0.5)
    frequency <- ifelse(switched, 1 - frequency, frequency)
    table[, `:=`(sign = ifelse(turn != switched, -1, 1), good = !is.na(study[["key"]]) & abs(frequency - study[["i.effect_allele_frequency"]]) <= 0.2)]
    message("The linkage reference has ", people, " people and ", sum(!is.na(study[["key"]])), " variants of the regions. ", sum(!is.na(study[["key"]]) & !table[["good"]]), " of them have a very different frequency and are not used")
    # Every population has its own frequencies. What is expected from the number of people alone is taken away
    middle <- (frequency + study[["i.effect_allele_frequency"]]) / 2
    common <- which(middle > 0.05 & middle < 0.95)
    distance <- mean((frequency - study[["i.effect_allele_frequency"]])[common]^2 / (middle * (1 - middle))[common]) - 1 / (2 * people) - 1 / (2 * protein_n)
    message("Distance between its allele frequencies and those of the protein study: ", signif(distance, 2), " (at most ", DISTANCE, ")")
    list(people = people, distance = distance, variants = table[good == TRUE & !duplicated(key), .(key, ID, sign)])
}
# Correlation between the variants, for the effect alleles of the protein study. Variants that the reference does not have are left out
linkage <- function(keys, uniprot) {
    # The IDs come from a file, so they are not used as names of files. The proteins are tested side by side
    name <- paste0("protein_", match(uniprot, proteins))
    wanted <- panel[["variants"]][key %in% keys]
    if (nrow(wanted) < 2) return(NULL)
    writeLines(wanted[["ID"]], paste0(name, ".ids"))
    plink("--pfile", "panel", "--extract", paste0(name, ".ids"), "--r-unphased", "square", "ref-based", "bin4", "--out", name)
    ids <- readLines(paste0(name, ".unphased.vcor1.bin.vars"))
    r <- matrix(readBin(paste0(name, ".unphased.vcor1.bin"), "numeric", length(ids)^2, size = 4), length(ids))
    unlink(paste0(name, c(".ids", ".log", ".unphased.vcor1.bin", ".unphased.vcor1.bin.vars")))
    wanted <- wanted[match(ids, ID)]
    r <- r * outer(wanted[["sign"]], wanted[["sign"]])
    dimnames(r) <- list(wanted[["key"]], wanted[["key"]])
    r[!is.finite(r)] <- 0
    diag(r) <- 1
    r
}
panel <- NULL
no_panel <- NULL
if (!is.null(option("linkage"))) {
    panel <- load_panel(option("linkage"))
    if (is.null(panel) || !nrow(panel[["variants"]])) no_panel <- "it has no variants of the regions" else if (panel[["people"]] < PANEL_PEOPLE) no_panel <- paste0("it has only ", panel[["people"]], " people, and at least ", PANEL_PEOPLE, " are needed") else if (panel[["distance"]] %in% NaN || panel[["distance"]] > DISTANCE) no_panel <- "its allele frequencies show that its people have another ancestry than those of the protein study"
    if (!is.null(no_panel)) {
        message("The linkage reference is not used: ", no_panel)
        panel <- NULL
    }
}

proteins <- sort(unique(protein[["uniprot"]]), method = "radix")

# --- one protein -------------------------------------------------------------------------------------

# Further variants of a region that stay strong when the effects of the ones before are removed
separate_variants <- function(z, r) {
    needed <- qnorm(STRONG / 2, lower.tail = FALSE)
    kept <- which.max(abs(z))
    while (length(kept) < 10) {
        free <- which(abs(z) > needed & apply(r[, kept, drop = FALSE]^2, 1, max) < SEPARATE)
        if (!length(free)) break
        to <- r[free, kept, drop = FALSE]
        own <- solve(r[kept, kept, drop = FALSE], z[kept])
        rest <- z[free] - drop(to %*% own)
        spread <- 1 - rowSums((to %*% solve(r[kept, kept, drop = FALSE])) * to)
        # The correlation comes from a limited number of people. Its error matters next to a very strong variant
        error <- drop((1 - to^2)^2 %*% own^2) / panel[["people"]]
        strength <- abs(rest) / sqrt(spread + error)
        if (max(strength) < needed) break
        kept <- c(kept, free[which.max(strength)])
    }
    kept
}
# The independent variants of one region and their correlation. Without a usable reference, only the best variant
independent <- function(mine, lead, name) {
    alone <- function(problem = NULL) list(variants = lead, r = matrix(1, 1, 1, dimnames = list(lead[["key"]], lead[["key"]])), problem = problem)
    if (is.null(panel)) return(alone())
    strong <- mine[chromosome == lead[["chromosome"]] & abs(base_pair_location - lead[["base_pair_location"]]) <= REGION & p_value < STRONG]
    strong <- strong[key %in% panel[["variants"]][["key"]]]
    # A weak neighbour cannot stand in for the best variant
    if (!nrow(strong) || strong[, max(z^2)] < COVERED * lead[["z"]]^2) return(alone("it does not have the best variant"))
    if (nrow(strong) == 1) return(list(variants = strong, r = matrix(1, 1, 1, dimnames = list(strong[["key"]], strong[["key"]]))))
    r <- linkage(strong[["key"]], name)
    strong <- strong[match(rownames(r), key)]
    kept <- separate_variants(strong[["z"]], r)
    list(variants = strong[kept], r = r[kept, kept, drop = FALSE])
}
# Part of the differences between people that the variants explain together
explained <- function(z, n, r) {
    all <- sum(z * solve(r, z))
    all / (all + n - 2)
}
weighted_median <- function(ratio, weight) {
    o <- order(ratio)
    at <- cumsum(weight[o]) / sum(weight) - weight[o] / sum(weight) / 2
    if (at[1] >= 0.5) return(ratio[o][1])
    approx(at, ratio[o], 0.5, rule = 2)[["y"]]
}
# Divides by the errors and removes the correlation between the variants, so that they count like independent ones
freed <- function(values, sy, r) backsolve(chol(r), values / sy, transpose = TRUE)
joined <- function(bx, by, sy, r) {
    # Inverse-variance weighted regression through zero. The interval is wider if the variants disagree
    x <- freed(bx, sy, r)
    y <- freed(by, sy, r)
    effect <- sum(x * y) / sum(x^2)
    q <- sum((y - effect * x)^2)
    c(effect = effect, se = sqrt(max(1, q / (length(bx) - 1)) / sum(x^2)), q_p = pchisq(q, length(bx) - 1, lower.tail = FALSE))
}
PRIORS <- c(1e-6, 1e-5, 1e-4)
quietly <- function(expression) {
    invisible(capture.output(out <- suppressMessages(suppressWarnings(expression))))
    out
}
# The same question for regions with several variants that act: is the strongest one of the protein shared?
several <- function(first, second, r) {
    used <- first[["snp"]] %in% rownames(r)
    sides <- lapply(list(first, second), function(one) {
        one[c("snp", "beta", "varbeta", "MAF")] <- lapply(one[c("snp", "beta", "varbeta", "MAF")], `[`, used)
        c(one, list(LD = r[one[["snp"]], one[["snp"]]]))
    })
    fits <- tryCatch(quietly(lapply(sides, coloc::runsusie, repeat_until_convergence = FALSE, maxit = 100)), error = function(e) NULL)
    if (is.null(fits)) return(list(problem = "the signals of the region could not be separated"))
    # What is left of each side when its signals are removed. With wrong linkage much is left, and signals are invented
    left <- mapply(function(one, fit) {
        z <- one[["beta"]] / sqrt(one[["varbeta"]])
        z <- z * sqrt((one[["N"]] - 1) / (z^2 + one[["N"]] - 2))
        mean((z - sqrt(one[["N"]] - 1) * drop(one[["LD"]] %*% colSums(fit[["alpha"]] * fit[["mu"]])))^2)
    }, sides, fits)
    if (max(left) > FIT) return(list(problem = "its linkage does not fit to the studies in the region of the best variant"))
    sets <- lapply(fits, function(fit) fit[["sets"]][["cs"]])
    if (!length(sets[[1]]) || !length(sets[[2]])) return(list(problem = NULL, signals = length(sets[[1]])))
    found <- lapply(PRIORS, function(p12) quietly(coloc::coloc.susie(fits[[1]], fits[[2]], p12 = p12))[["summary"]])
    strength <- vapply(fits[[1]][["sets"]][["cs"]], function(at) max(abs(sides[[1]][["beta"]][at] / sqrt(sides[[1]][["varbeta"]][at]))), 0)
    best <- found[[2]][, .(same = max(PP.H4.abf)), by = idx1]
    main <- fits[[1]][["sets"]][["cs_index"]][which.max(strength)]
    pair <- found[[2]][, which(idx1 == main)][which.max(found[[2]][idx1 == main, PP.H4.abf])]
    list(different = found[[2]][["PP.H3.abf"]][pair], same = found[[2]][["PP.H4.abf"]][pair], same_low = found[[1]][["PP.H4.abf"]][pair], same_high = found[[3]][["PP.H4.abf"]][pair], signals = length(sets[[1]]), signals_shared = sum(best[["same"]] >= SAME))
}
colocalisation <- function(name, lead, use_panel) {
    region <- both[uniprot == name & chromosome == lead[["chromosome"]] & abs(base_pair_location - lead[["base_pair_location"]]) <= REGION]
    region <- region[!duplicated(key)]
    if (nrow(region) < SHARED) return(list(n = nrow(region)))
    side <- function(beta, se, freq, n, kind) c(list(snp = region[["key"]], beta = beta, varbeta = se^2, MAF = pmin(freq, 1 - freq), N = n, type = if (kind == "binary") "cc" else "quant"), if (kind == "binary") list(s = share))
    first <- side(region[["i.beta"]], region[["i.standard_error"]], region[["i.effect_allele_frequency"]], protein_n, "quantitative")
    second <- side(region[["out_beta"]], region[["out_se"]], region[["out_freq"]], outcome_n, type)
    # The answer depends on how likely a shared variant is before looking at the data, so three values are used
    found <- vapply(PRIORS, function(p12) quietly(coloc::coloc.abf(first, second, p12 = p12))[["summary"]][c("PP.H3.abf", "PP.H4.abf")], c(0, 0))
    simple <- list(n = nrow(region), different = found[1, 2], same = found[2, 2], same_low = found[2, 1], same_high = found[2, 3])
    if (is.null(panel) || !use_panel) return(simple)
    r <- linkage(region[["key"]], name)
    if (sum(region[["key"]] %in% rownames(r)) < max(SHARED, COVERED * nrow(region))) return(c(simple, problem = "it has too few variants of the region"))
    more <- several(first, second, r)
    c(more, simple[setdiff(names(simple), names(more))])
}

one_protein <- function(name) {
    mine <- protein[uniprot == name]
    row <- data.table(protein_study = option("protein_study"), outcome = option("outcome_name"), uniprot = name, protein = mine[["protein"]][1], variants = 0L, best_variant = NA_character_, cis = NA_character_)
    leads <- best_variants(mine[, z := beta / standard_error])
    if (!nrow(leads)) return(row[, `:=`(support = "not tested", reason = "no variant with a strong link to the protein")])
    mine <- both[uniprot == name]
    mine <- mine[, .(key, chromosome, base_pair_location, p_value = i.p_value, z = i.beta / i.standard_error, bx = i.beta, sx = i.standard_error, by = out_beta, sy = out_se, cis, epitope, rsid = if ("i.rsid" %in% names(mine)) i.rsid else rsid)][!duplicated(key)]
    used <- best_variants(mine)
    # With a linkage reference, a region can have several independent variants
    chosen <- lapply(seq_len(nrow(used)), function(i) independent(mine, used[i], name))
    used <- rbindlist(c(list(used[0]), lapply(chosen, `[[`, "variants")))
    if (!nrow(used)) return(row[, `:=`(support = "not tested", reason = "none of the strong variants is in the file of the outcome")])
    is_cis <- tolower(used[["cis"]]) %in% c("yes", "true")
    # Variants near the gene of the protein are used alone if there are any. The others often act through other proteins
    if (any(is_cis)) used <- used[is_cis]
    lead <- used[which.max(abs(z))]
    r <- diag(nrow(used))
    dimnames(r) <- list(used[["key"]], used[["key"]])
    for (one in chosen) {
        at <- intersect(rownames(one[["r"]]), used[["key"]])
        r[at, at] <- one[["r"]][at, at]
    }
    # A variant that changes the binding of the antibody or aptamer changes the measured value and not the protein
    epitope <- c(leads[["epitope"]], used[["epitope"]])
    ratio <- used[["by"]] / used[["bx"]]
    ratio_se <- used[["sy"]] / abs(used[["bx"]])
    single <- nrow(used) == 1
    fit <- if (single) c(effect = ratio, se = ratio_se, q_p = NA) else joined(used[["bx"]], used[["by"]], used[["sy"]], r)
    z <- fit[["effect"]] / fit[["se"]]
    row[, `:=`(
        variants = nrow(used), best_variant = ifelse(is.na(lead[["rsid"]]), lead[["key"]], lead[["rsid"]]), cis = if (all(is.na(used[["cis"]]))) NA_character_ else if (any(is_cis)) "yes" else "no",
        smallest_f = min((used[["bx"]] / used[["sx"]])^2), method = if (single) "ratio of one variant" else "inverse-variance weighted", effect = fit[["effect"]], ci_low = fit[["effect"]] - 1.96 * fit[["se"]], ci_high = fit[["effect"]] + 1.96 * fit[["se"]],
        p = 2 * pnorm(-abs(z)), variants_disagree_p = fit[["q_p"]]
    )]
    row[, c("weighted_median", "egger_effect", "egger_intercept_p", "without_one") := .(NA_real_, NA_real_, NA_real_, NA_character_)]
    if (nrow(used) >= 3) {
        left_out <- vapply(seq_len(nrow(used)), function(i) joined(used[["bx"]][-i], used[["by"]][-i], used[["sy"]][-i], r[-i, -i, drop = FALSE])[["effect"]], 0)
        row[, `:=`(weighted_median = weighted_median(ratio, 1 / ratio_se^2), without_one = if (all(sign(left_out) == sign(fit[["effect"]]))) "same direction" else "direction changes")]
    }
    # MR-Egger is not reliable with few variants
    if (nrow(used) >= 10) {
        flip <- sign(used[["bx"]])
        turned <- r * outer(flip, flip)
        line <- summary(lm(freed(used[["by"]] * flip, used[["sy"]], turned) ~ 0 + freed(rep(1, nrow(used)), used[["sy"]], turned) + freed(used[["bx"]] * flip, used[["sy"]], turned)))[["coefficients"]]
        row[, `:=`(egger_effect = line[2, 1], egger_intercept_p = line[1, 4])]
    }
    more_protein <- explained(used[["bx"]] / used[["sx"]], protein_n, r) > explained(used[["by"]] / used[["sy"]], outcome_n, r)
    # Only a clear effect needs the slower comparison with several signals, because it cannot change the other results
    shared <- colocalisation(name, lead, use_panel = 2 * pnorm(-abs(z)) < FDR)
    row[, `:=`(right_direction = if (more_protein) "yes" else "no", region_variants = shared[["n"]])]
    row[, c("same_variant", "same_variant_low", "same_variant_high", "different_variants") := if (is.null(shared[["same"]])) list(NA_real_, NA_real_, NA_real_, NA_real_) else shared[c("same", "same_low", "same_high", "different")]]
    if (!is.null(option("linkage"))) {
        problems <- unique(c(unlist(lapply(chosen, `[[`, "problem")), shared[["problem"]]))
        row[, `:=`(linkage = if (!is.null(no_panel)) paste("not used:", no_panel) else if (length(problems)) paste("partly used:", paste(problems, collapse = "; ")) else "used", signals = as.integer(shared[["signals"]] %||% NA), signals_shared = as.integer(shared[["signals_shared"]] %||% NA))]
    }
    row[, epitope := if (any(tolower(epitope) %in% c("yes", "true"))) "yes" else if (all(is.na(epitope))) NA_character_ else "no"][]
}
results <- parallel::mclapply(proteins, one_protein, mc.cores = if (is.null(panel)) 1 else as.integer(option("cpus", "1")), mc.preschedule = FALSE)
broken <- !vapply(results, is.data.frame, TRUE)
if (any(broken)) stop("These proteins could not be tested: ", paste(head(proteins[broken], 5), collapse = ", "), ". ", if (inherits(results[[which(broken)[1]]], "try-error")) results[[which(broken)[1]]] else "The task may need more memory.")
results <- rbindlist(results, fill = TRUE)
if (!nrow(results)) results <- data.table(protein_study = character(), outcome = character(), uniprot = character(), protein = character(), variants = integer(), best_variant = character())

# --- what it means ---------------------------------------------------------------------------------------

columns <- list(cis = "", method = "", effect = 0, ci_low = 0, ci_high = 0, p = 0, right_direction = "", same_variant = 0, same_variant_low = 0, different_variants = 0, epitope = "", support = "", reason = "", smallest_f = 0, variants_disagree_p = 0, without_one = "", region_variants = 0L, linkage = "")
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
