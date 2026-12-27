#!/usr/bin/env Rscript
#
# Which genetic variants change the level of a protein?
#   regions    variants with a strong link to a protein, near its gene (cis) or far away (trans)
#   causal     which variants of a region could be the reason (susieR)
#   caution    variants that change the protein itself, regions that change many proteins, inflation of the test
#   published  are the variants of a published study found again, and which regions are new?
#   swaps      do the proteins of a person fit to the genotypes of the same person?
# The tables contain no genotypes of single people.
#

suppressPackageStartupMessages(library(data.table))

given <- commandArgs(TRUE)
starts <- grep("^--", given)
args <- lapply(seq_along(starts), function(i) given[seq_len(length(given)) > starts[i] & seq_len(length(given)) < c(starts, length(given) + 1)[i + 1]])
names(args) <- sub("^--", "", given[starts])
option <- function(name, default = NULL) if (length(args[[name]])) args[[name]] else default
PREFIX <- option("prefix")
CPUS <- as.integer(option("cpus", "1"))
FDR <- as.numeric(option("fdr", "0.05"))
GENOME <- 5e-8 # P for one protein and the whole genome
WINDOW <- as.numeric(option("window", "1000000")) # variants closer than this are one region
FINE <- 500000 # on both sides of the best variant, for the search of the causal variants
MOST_REGIONS <- 1000 # regions with a search for the causal variants
MANY <- 5 # proteins that share a region
FEW_PEOPLE <- 500
INFLATED <- 1.1
KNOWN_R2 <- 0.5 # squared correlation. Above it, the best variant and a published one are the same signal
SWAP_ODDS <- 100 # a swap must be this many times more likely than no swap
# Regions that change many proteins, in GRCh38. The numbers are similar in GRCh37
KNOWN <- data.table(name = c("HLA", "ABO"), chromosome = c("6", "9"), from = c(25e6, 132e6), to = c(35e6, 137e6))
CHANGING <- c("missense", "stop_gained", "stop_lost", "start_lost", "frameshift", "inframe", "splice_acceptor", "splice_donor", "protein_altering")
setDTthreads(CPUS)
set.seed(1)
notes <- character()
note <- function(...) notes <<- c(notes, paste0(...))
write_tsv <- function(table, name) {
    table <- as.data.frame(table)
    numbers <- vapply(table, is.double, logical(1))
    table[numbers] <- lapply(table[numbers], function(x) ifelse(is.na(x), NA, formatC(x, digits = 6, format = "g", width = 1)))
    write.table(table, paste0(PREFIX, name), sep = "\t", quote = FALSE, row.names = FALSE, na = "")
}
plink <- function(...) {
    log <- suppressWarnings(system2("plink2", c(..., "--threads", CPUS, "--memory", option("memory", "2000")), stdout = TRUE, stderr = TRUE))
    if (!is.null(attr(log, "status"))) {
        message(paste(log, collapse = "\n"))
        quit(status = 1)
    }
}
# Copies of the effect allele of regenie (the alternative allele), one column for each variant
dosages <- function(ids) {
    writeLines(ids, "ids.txt")
    writeLines(paste(ids, sub("^.*:", "", ids), sep = "\t"), "alleles.txt")
    plink("--pfile", option("genotypes"), "--extract", "ids.txt", "--export", "A", "--export-allele", "alleles.txt", "--out", "part")
    part <- fread("part.raw", colClasses = list(character = 1:2))
    who <- part[["IID"]]
    X <- as.matrix(part[, -(1:6)])
    colnames(X) <- sub("_[^_]*$", "", colnames(X))
    X <- apply(X, 2, function(x) ifelse(is.na(x), mean(x, na.rm = TRUE), x))
    rownames(X) <- who
    X[, intersect(ids, colnames(X)), drop = FALSE]
}

proteins <- fread(option("proteins"), colClasses = list(character = c("phenotype", "chromosome")))
kept <- rbindlist(lapply(args[["kept"]], function(path) fread(cmd = paste("gzip -dc", shQuote(path)), colClasses = list(character = c("phenotype", "chromosome", "id", "other_allele", "effect_allele")))))
counts <- rbindlist(lapply(args[["counts"]], fread, colClasses = list(character = "phenotype")))
Y <- fread(option("phenotypes"), colClasses = list(character = 1:2))
Z <- fread(option("covariates"), colClasses = list(character = 1:2))
people <- intersect(Y[["IID"]], Z[["IID"]])
Y <- as.matrix(Y[match(people, IID), -(1:2)], rownames = people)
Z <- cbind(1, as.matrix(Z[match(people, IID), -(1:2)]))
if (length(people) < FEW_PEOPLE) note("Only ", length(people), " people have proteins and genotypes. With fewer than ", FEW_PEOPLE, ", only strong variants near the gene can be found")

# --- one row for each protein ----------------------------------------------------------------------

inflation <- function(class, variants) {
    order <- order(class)
    total <- cumsum(variants[order]) / sum(variants)
    at <- which(total >= 0.5)[1]
    before <- if (at > 1) total[at - 1] else 0
    (class[order][at] + (0.5 - before) / (total[at] - before)) / 100 / qchisq(0.5, 1)
}
proteins <- merge(proteins, counts[, .(variants_tested = sum(variants), inflation = inflation(class, variants)), by = phenotype], by = "phenotype", sort = FALSE)
if (nrow(kept)) kept[, `:=`(chromosome = sub("^chr", "", chromosome), r2 = (beta / se)^2 / ((beta / se)^2 + n - 2))]
near_gene <- kept[cis == "yes"]
near <- if (nrow(near_gene)) near_gene[, .(cis_variants = .N, cis_best = id[which.max(log10p)], cis_p = min(1, 10^-max(log10p) * .N)), by = phenotype] else data.table(phenotype = character(), cis_variants = integer(), cis_best = character(), cis_p = numeric())
proteins <- merge(proteins, near, by = "phenotype", all.x = TRUE, sort = FALSE)
proteins[, cis_fdr := p.adjust(cis_p, "BH")]
# The number of proteins is counted, because every protein is a scan of its own
limit <- -log10(GENOME / nrow(proteins))
middle <- median(proteins[["inflation"]])
wide <- proteins[inflation > INFLATED]
if (middle > 1.05) note("The test statistics are too large on average (inflation ", round(middle, 2), ", 1 is right). Related people or groups of different ancestry can be the reason. Be careful with results close to the limit")

# --- regions ---------------------------------------------------------------------------------------

leads_of <- function(rows) {
    out <- list()
    while (nrow(rows)) {
        best <- rows[which.max(log10p)]
        special <- KNOWN[chromosome == best[["chromosome"]] & from <= best[["position"]] & to >= best[["position"]]]
        out[[length(out) + 1]] <- best
        inside <- rows[["chromosome"]] == best[["chromosome"]] & abs(rows[["position"]] - best[["position"]]) <= WINDOW
        if (nrow(special)) inside <- inside | (rows[["chromosome"]] == best[["chromosome"]] & rows[["position"]] >= special[["from"]] & rows[["position"]] <= special[["to"]])
        rows <- rows[!inside]
    }
    rbindlist(out)
}
strong <- if (nrow(kept)) kept[log10p >= limit] else kept[, r2 := numeric()]
if (nrow(strong)) strong <- strong[, leads_of(.SD), by = phenotype, .SDcols = setdiff(names(strong), "phenotype")]
strong[, evidence := "genome-wide"]
# Near the gene fewer variants are tested, so weaker effects can be found there
extra <- near_gene[proteins[cis_fdr < FDR & !(phenotype %in% strong[cis == "yes", phenotype]), .(phenotype, id = cis_best)], on = c("phenotype", "id"), nomatch = NULL]
leads <- rbind(strong, extra[, evidence := "near the gene only"], use.names = TRUE)
leads <- merge(leads, proteins[, .(phenotype, feature_id, uniprot, assay, percent_below_lod, inflation, gene_known = !is.na(start))], by = "phenotype", sort = FALSE)
leads[, type := fifelse(cis == "yes", "cis", fifelse(gene_known, "trans", "gene position not known"))]

# Places that change many proteins say little about a single one. Counted are proteins whose gene is somewhere else
leads[, `:=`(proteins_here = NA_integer_, known_region = "")]
if (nrow(leads)) {
    far <- leads[type != "cis"]
    leads[, proteins_here := vapply(seq_len(.N), function(i) uniqueN(c(phenotype[i], far[chromosome == leads[["chromosome"]][i] & abs(position - leads[["position"]][i]) <= FINE, phenotype])), 1L)]
    for (k in seq_len(nrow(KNOWN))) leads[chromosome == KNOWN[["chromosome"]][k] & position >= KNOWN[["from"]][k] & position <= KNOWN[["to"]][k], known_region := KNOWN[["name"]][k]]
}

# --- probable causal variants ----------------------------------------------------------------------

residuals_of <- function(y, z = Z) qr.resid(qr(z), y)
setorder(leads, -log10p)
sets <- list()
leads[, `:=`(signals = NA_integer_, best_probability = NA_real_, variants_in_set = NA_integer_)]
for (k in seq_len(min(nrow(leads), MOST_REGIONS))) {
    lead <- leads[k]
    plink("--pfile", option("genotypes"), "--chr", lead[["chromosome"]], "--from-bp", max(1, lead[["position"]] - FINE), "--to-bp", lead[["position"]] + FINE, "--write-snplist", "allow-dups", "--out", "region")
    X <- dosages(readLines("region.snplist"))
    y <- Y[, lead[["phenotype"]]]
    use <- names(y)[!is.na(y) & names(y) %in% rownames(X)]
    z <- Z[match(use, people), , drop = FALSE]
    X <- X[use, , drop = FALSE]
    X <- residuals_of(X[, apply(X, 2, sd) > 0, drop = FALSE], z)
    fit <- tryCatch(suppressMessages(susieR::susie(X, residuals_of(y[use], z), L = 10, max_iter = 500)), error = function(e) NULL)
    if (is.null(fit) || !isTRUE(fit[["converged"]])) next
    found <- fit[["sets"]][["cs"]]
    leads[k, `:=`(signals = length(found), best_probability = max(fit[["pip"]]), variants_in_set = if (length(found)) min(lengths(found)) else NA_integer_)]
    for (name in names(found)) {
        members <- found[[name]]
        sets[[length(sets) + 1]] <- data.table(phenotype = lead[["phenotype"]], feature_id = lead[["feature_id"]], uniprot = lead[["uniprot"]], assay = lead[["assay"]], type = lead[["type"]], lead = lead[["id"]], signal = sub("^L", "", name), variant = colnames(X)[members], probability = fit[["pip"]][members], purity = fit[["sets"]][["purity"]][name, "min.abs.corr"])
    }
}
sets <- if (length(sets)) rbindlist(sets) else data.table(phenotype = character(), feature_id = character(), uniprot = character(), assay = character(), type = character(), lead = character(), signal = character(), variant = character(), probability = numeric(), purity = numeric())
if (nrow(leads) > MOST_REGIONS) note("The causal variants were searched in the ", MOST_REGIONS, " strongest of ", nrow(leads), " regions")

# A variant that changes the protein can change how well the antibody binds, and not the level of the protein
leads[, protein_changed := "not checked"]
sets[, consequence := ""]
if (length(args[["consequences"]])) {
    known <- fread(option("consequences"), colClasses = "character")
    missing <- setdiff(c("chromosome", "position", "ref", "alt", "gene", "consequence"), names(known))
    if (length(missing)) {
        message("ERROR: The table with the consequences of the variants has no column ", paste0("'", missing, "'", collapse = ", "), ".")
        quit(status = 1)
    }
    known <- known[grepl(paste(CHANGING, collapse = "|"), consequence)]
    known[, chromosome := sub("^chr", "", chromosome)]
    known <- rbind(known[, .(gene, consequence, variant = paste(chromosome, position, ref, alt, sep = ":"))], known[, .(gene, consequence, variant = paste(chromosome, position, alt, ref, sep = ":"))])
    of_gene <- function(assays, variants) vapply(seq_along(assays), function(i) paste(unique(known[variant == variants[i] & gene %in% strsplit(assays[i], "[_;, ]+")[[1]], consequence]), collapse = ", "), "")
    if (nrow(sets)) sets[, consequence := of_gene(assay, variant)]
    leads[, own := if (.N) of_gene(assay, id) else character()]
    changed <- sets[nzchar(consequence), paste(phenotype, lead)]
    leads[, protein_changed := fifelse(nzchar(own) | paste(phenotype, id) %in% changed, "yes", "no")][, own := NULL]
}

# --- published variants ----------------------------------------------------------------------------

leads[, `:=`(published = "", published_variant = "", published_r2 = NA_real_)]
compared <- NULL
if (length(args[["published"]])) {
    file <- option("published")
    stop_with <- function(...) {
        message("ERROR: The table with the published variants, ", basename(file), ", ", ...)
        quit(status = 1)
    }
    # A damaged file stops here, and is not read up to the damage
    packed <- grepl("[.]gz$", file)
    if (packed && system2("gzip", c("-t", shQuote(file))) != 0) stop_with("is damaged or not a gz file.")
    given <- do.call(fread, c(if (packed) list(cmd = paste("gzip -dc", shQuote(file))) else list(file = file), list(na.strings = c("NA", "", "#NA"), showProgress = FALSE)))
    needed <- c("uniprot", "chromosome", "base_pair_location", "effect_allele", "other_allele", "beta", "p_value")
    missing <- setdiff(needed, names(given))
    if (length(missing)) stop_with("has no column ", paste0("'", missing, "'", collapse = ", "), ". Use the column names of the GWAS-SSF standard.")
    given <- given[, intersect(c(needed, "effect_allele_frequency"), names(given)), with = FALSE]
    if (!("effect_allele_frequency" %in% names(given))) given[, effect_allele_frequency := NA_real_]
    given[, `:=`(uniprot = as.character(uniprot), chromosome = sub("^chr", "", as.character(chromosome)), effect_allele = toupper(effect_allele), other_allele = toupper(other_allele))]
    given <- given[is.finite(beta) & is.finite(p_value) & is.finite(base_pair_location)]
    given[, place := paste(chromosome, base_pair_location, pmin(effect_allele, other_allele), pmax(effect_allele, other_allele), sep = ":")]
    studied <- unique(given[["uniprot"]])
    # The variants of the genotypes with the same place and the same alleles. The effect is turned to the alternative allele
    mine <- fread(paste0(option("genotypes"), ".pvar"), skip = "#CHROM", select = "ID", colClasses = list(character = "ID"))[["ID"]]
    parts <- tstrsplit(mine, ":", fixed = TRUE)
    mine <- data.table(id = mine, alternative = parts[[4]], place = paste(parts[[1]], parts[[2]], pmin(parts[[3]], parts[[4]]), pmax(parts[[3]], parts[[4]]), sep = ":"))
    given <- merge(given[p_value < GENOME & uniprot %in% proteins[["uniprot"]]], mine[!duplicated(place)], by = "place", all.x = TRUE, sort = FALSE)
    given[!is.na(id) & effect_allele != alternative, `:=`(beta = -beta, effect_allele_frequency = 1 - effect_allele_frequency)]
    # The strongest variant of each region of the published study
    given <- given[order(p_value, -abs(beta), base_pair_location)]
    first <- given[, {
        kept_rows <- integer()
        left <- seq_len(.N)
        while (length(left)) {
            kept_rows <- c(kept_rows, left[1])
            left <- left[chromosome[left] != chromosome[left[1]] | abs(base_pair_location[left] - base_pair_location[left[1]]) > WINDOW]
        }
        .SD[kept_rows]
    }, by = uniprot]
    compared <- merge(proteins[, .(phenotype, feature_id, uniprot, assay, gene_chromosome = chromosome, start, end)], first, by = "uniprot", sort = FALSE, allow.cartesian = TRUE)
    compared[, type := fifelse(is.na(start), "gene position not known", fifelse(chromosome == gene_chromosome & base_pair_location >= start - WINDOW & base_pair_location <= end + WINDOW, "cis", "trans"))]
    compared[, `:=`(own_beta = NA_real_, own_se = NA_real_, own_p = NA_real_, frequency = NA_real_, chance = NA_real_)]
    # Tested again with the same covariates. Most of these variants are far from the limit of the whole genome
    for (part in split(which(!is.na(compared[["id"]])), ceiling(seq_len(sum(!is.na(compared[["id"]]))) / 1000))) {
        G <- dosages(unique(compared[["id"]][part]))
        for (i in part) {
            y <- Y[, compared[["phenotype"]][i]]
            x <- G[, compared[["id"]][i]][names(y)]
            use <- which(!is.na(y) & !is.na(x))
            z <- Z[use, , drop = FALSE]
            free <- length(use) - ncol(z) - 1
            if (free < 20 || sd(x[use]) == 0) next
            a <- residuals_of(x[use], z)
            b <- residuals_of(y[use], z)
            effect <- sum(a * b) / sum(a^2)
            error <- sqrt(sum((b - effect * a)^2) / free / sum(a^2))
            # How likely is P below 0.05 and the same direction here, if the effect is as large as published?
            expected <- abs(compared[["beta"]][i]) / error
            set(compared, i, c("own_beta", "own_se", "own_p", "frequency", "chance"), list(effect, error, 2 * pt(-abs(effect / error), free), mean(x[use]) / 2, pt(qt(0.975, free), free, expected, lower.tail = FALSE)))
        }
    }
    # The two strands of A/T and C/G variants look the same. Only the frequency can tell which one was meant, and not close to one half
    pairs <- compared[, paste0(pmin(effect_allele, other_allele), pmax(effect_allele, other_allele))] %in% c("AT", "CG")
    unclear <- pairs & (is.na(compared[["effect_allele_frequency"]]) | abs(compared[["effect_allele_frequency"]] - 0.5) < 0.08 | abs(compared[["frequency"]] - 0.5) < 0.08)
    turned <- pairs & !unclear & (compared[["effect_allele_frequency"]] > 0.5) != (compared[["frequency"]] > 0.5)
    compared[turned %in% TRUE, beta := -beta]
    compared[, result := fcase(is.na(id), "variant not in the genotypes", is.na(own_beta), "not tested", unclear, "alleles not clear", sign(beta) == sign(own_beta) & own_p < 0.05, "found again", sign(beta) == sign(own_beta), "same direction, not clear", own_p < 0.05, "opposite direction", default = "opposite direction, not clear")]

    # The other way round: is a region of this study known?
    for (i in seq_len(nrow(leads))) {
        near <- given[uniprot == leads[["uniprot"]][i] & chromosome == leads[["chromosome"]][i] & abs(base_pair_location - leads[["position"]][i]) <= WINDOW]
        state <- if (!(leads[["uniprot"]][i] %in% studied)) "protein not in the published study" else if (!nrow(near)) "new" else "known region"
        linked <- head(near[!is.na(id)], 200)
        if (nrow(linked)) {
            G <- dosages(unique(c(leads[["id"]][i], linked[["id"]])))
            r <- suppressWarnings(drop(cor(G[, leads[["id"]][i]], G[, linked[["id"]], drop = FALSE])))
            r[!is.finite(r)] <- 0
            best <- which.max(r^2)
            state <- if (r[best]^2 < KNOWN_R2) "known region, other variant" else if (sign(r[best]) * sign(linked[["beta"]][best]) == sign(leads[["beta"]][i])) "known" else "known, opposite direction"
            leads[i, `:=`(published_variant = linked[["id"]][best], published_r2 = r[best]^2)]
        }
        leads[i, published := state]
    }
    tested <- compared[result %in% c("found again", "same direction, not clear", "opposite direction", "opposite direction, not clear")]
    if (!nrow(compared)) {
        note("The published study has no variant with P below ", GENOME, " for a protein that was measured here")
    } else {
        note(nrow(tested), " of ", nrow(compared), " published variants could be tested here. ", sum(tested[["result"]] == "found again"), " were found again (same direction and P below 0.05), and about ", round(sum(tested[["chance"]])), " are expected with this number of people, if the published effects are in standard deviations. ", round(100 * mean(sign(tested[["beta"]]) == sign(tested[["own_beta"]]))), "% have the same direction")
        if (mean(is.na(compared[["id"]])) > 0.5) note("**Most of the published variants are not in the genotypes.** Check if both have the same genome build, and if the genotypes were imputed")
        clear_ones <- tested[own_p < 0.05]
        if (nrow(clear_ones) >= 5 && mean(clear_ones[["result"]] == "opposite direction") > 0.2) note("**Many published variants have the opposite direction here.** Check which allele the published effects belong to")
        if (sum(tested[["chance"]]) >= 5 && sum(tested[["result"]] == "found again") < sum(tested[["chance"]]) / 2) note("**Fewer than half of the expected published variants were found again.** Possible reasons are swapped samples, people of another ancestry, another platform, or published effects in other units")
    }
}

# --- swapped samples -------------------------------------------------------------------------------

names_of <- fread(option("people"), colClasses = "character")
swaps <- NULL
enough <- FALSE
clear <- leads[type == "cis" & r2 > 0.02][order(-r2)][!duplicated(phenotype)]
if (nrow(clear) >= 5) {
    G <- dosages(unique(clear[["id"]]))
    who <- intersect(people, rownames(G))
    a <- Y[who, clear[["phenotype"]], drop = FALSE]
    b <- G[who, clear[["id"]], drop = FALSE]
    # The covariates belong to the person and not to the sample, so only the values as they are can be compared
    scaled <- function(m) apply(m, 2, function(x) as.vector(scale(x)))
    a <- scaled(a)
    b <- scaled(b)
    r <- colMeans(a * b, na.rm = TRUE)
    left <- 1 - r^2
    # Row: proteins of a person, column: genotypes of a person. The logarithm of the likelihood
    fit <- Reduce(`+`, lapply(seq_along(r), function(p) {
        x <- -(outer(a[, p], r[p] * b[, p], "-"))^2 / (2 * left[p])
        ifelse(is.na(x), 0, x)
    }))
    rest <- (a - sweep(b, 2, r, "*"))
    size <- eigen(cor(rest, use = "pairwise.complete.obs"), symmetric = TRUE, only.values = TRUE)[["values"]]
    fit <- fit * sum(size)^2 / sum(size^2) / length(size)
    count <- length(who)
    me <- seq_len(count)
    best <- max.col(fit, ties.method = "first")
    own <- fit[cbind(me, me)]
    gain <- fit[cbind(me, best)] - own
    both <- gain + fit[cbind(best, me)] - own[best]
    needed <- log(count * (count - 1) / 2) + log(SWAP_ODDS)
    swapped <- best != me & best[best] == me & both > needed
    alone <- best != me & !swapped & gain > log(count) + log(SWAP_ODDS)
    # Would a swap be seen at all? The evidence that two swapped people give on average
    expected <- 2 * sum(r^2 / left) * sum(size)^2 / sum(size^2) / length(size)
    enough <- expected > 1.5 * needed
    at <- match(who, names_of[["genotype_id"]])
    swaps <- data.table(sample = names_of[["sample"]][at], subject_id = names_of[["subject_id"]][at], fits_genotypes_of = names_of[["subject_id"]][at][best], evidence = fifelse(swapped, both, gain) / log(10), status = fifelse(swapped, "probably swapped", fifelse(alone, "fits somebody else", "no sign of a swap")))
    if (!enough) note("The variants of this study explain too little of the proteins to find every swapped sample")
    if (any(swapped | alone)) note("Samples that fit the genotypes of somebody else better than those of their own person: ", sum(swapped | alone), ". They were not changed. Compare them with the check of the sex, and with the lists of the laboratory")
} else {
    note("Fewer than 5 proteins have a clear variant near their gene, so swapped samples cannot be found with the genotypes")
}

# --- tables ----------------------------------------------------------------------------------------

power <- function(p) uniroot(function(ncp) pchisq(qchisq(p, 1, lower.tail = FALSE), 1, ncp, lower.tail = FALSE) - 0.8, c(0, 500))[["root"]]
detect <- power(GENOME / nrow(proteins))
smallest <- detect / (length(people) + detect)
note("An effect has to explain ", signif(100 * smallest, 2), "% of the differences of a protein to be found with a chance of 80% anywhere in the genome")
if (!length(args[["consequences"]]) && nrow(leads)) note("It was not checked if a variant changes the protein itself. Then the antibody can bind worse, although the amount is the same. Give a table with --variant_consequences")
shared <- 0L
places <- if (nrow(leads)) leads[type != "cis" & proteins_here >= MANY][order(-proteins_here)] else leads
while (nrow(places)) {
    shared <- shared + 1L
    places <- places[chromosome != chromosome[1] | abs(position - position[1]) > WINDOW]
}
if (shared) note("Places in the genome that change ", MANY, " or more proteins whose genes are somewhere else: ", shared, ". They often change the blood cells or the whole immune system, not one protein")

columns <- c("feature_id", "uniprot", "assay", "variant", "chromosome", "position", "effect_allele", "other_allele", "frequency", "n", "beta", "se", "log10p", "percent_explained", "type", "evidence", "signals", "variants_in_set", "best_probability", "protein_changed", "proteins_here", "known_region", if (!is.null(compared)) c("published", "published_variant", "published_r2"), "percent_below_lod", "inflation")
leads[, `:=`(variant = id, percent_explained = 100 * r2)]
write_tsv(leads[order(-log10p), columns, with = FALSE], "_pqtl_regions.tsv")
write_tsv(sets[, !c("phenotype")], "_pqtl_causal_variants.tsv")
write_tsv(proteins[order(cis_fdr, cis_p), .(feature_id, uniprot, assay, chromosome, start, end, people, percent_below_lod, variants_tested, inflation, cis_variants, cis_best, cis_p, cis_fdr)], "_pqtl_proteins.tsv")
if (!is.null(compared)) write_tsv(compared[order(p_value, uniprot, chromosome, base_pair_location), .(feature_id, uniprot, assay, variant = fifelse(is.na(id), place, id), type, published_beta = beta, published_p = p_value, beta = own_beta, se = own_se, p = own_p, chance, result)], "_pqtl_published.tsv")
if (!is.null(swaps)) write_tsv(swaps[order(-evidence)], "_pqtl_swaps.tsv")
# Column names of the GWAS-SSF standard, so the file works with --genetic_studies and other programs
close <- if (nrow(leads)) unique(kept[leads[, .(phenotype, chromosome, from = position - WINDOW, to = position + WINDOW)], on = .(phenotype, chromosome, position >= from, position <= to), .(phenotype, id), nomatch = NULL]) else data.table(phenotype = character(), id = character())
export <- unique(rbind(near_gene[, .(phenotype, id)], close))
export <- merge(kept[export, on = c("phenotype", "id")], proteins[, .(phenotype, uniprot, protein = assay)], by = "phenotype")
# In the same words as in published studies: a variant that changes the protein can change the binding, and not the amount
export[, epitope := NA_character_]
for (state in c("no", "yes")) {
    places <- leads[protein_changed == state, .(phenotype, chromosome, from = position - WINDOW, to = position + WINDOW)]
    if (nrow(places)) export[places, on = .(phenotype, chromosome, position >= from, position <= to), epitope := state]
}
fwrite(export[order(uniprot, as.integer(chromosome), position), .(chromosome, base_pair_location = position, effect_allele, other_allele, beta, standard_error = se, effect_allele_frequency = frequency, p_value = pmax(10^-log10p, 1e-300), n, uniprot, protein, cis, epitope)], paste0(PREFIX, "_pqtl_summary_statistics.tsv.gz"), sep = "\t")

with_cis <- uniqueN(leads[type == "cis", phenotype])
with_trans <- uniqueN(leads[type == "trans", phenotype])
result <- list(
    status = "done", people = length(people), proteins = nrow(proteins), with_cis = with_cis, with_trans = with_trans, regions = nrow(leads), inflation = round(middle, 3), smallest_percent = signif(100 * smallest, 3), limit_p = signif(10^-limit, 3),
    swaps_can_be_found = enough, swaps = if (is.null(swaps)) 0L else sum(swaps[["status"]] != "no sign of a swap"),
    sentence = paste0("Proteins with a variant near their gene that changes their level: ", with_cis, " of ", nrow(proteins), ". Proteins with such a variant far away: ", with_trans, "."), published = if (is.null(compared)) 0L else sum(compared[["result"]] == "found again"), notes = as.list(notes)
)
writeLines(jsonlite::toJSON(result, auto_unbox = TRUE, pretty = TRUE), paste0(PREFIX, "_pqtl.json"))
