#!/usr/bin/env Rscript
#
# Gene sets whose proteins change together, for every comparison of a model.
#   main test     cameraPR of limma on the test statistics of all tested proteins
#   second view   over-representation of the significant proteins
# The background is always the set of tested proteins, because a panel is not a random part of all proteins.
#

suppressPackageStartupMessages(library(limma))

given <- commandArgs(TRUE)
starts <- grep("^--", given)
args <- lapply(seq_along(starts), function(i) given[seq_len(length(given)) > starts[i] & seq_len(length(given)) < c(starts, length(given) + 1)[i + 1]])
names(args) <- sub("^--", "", given[starts])
number <- function(name, default) if (length(args[[name]])) as.numeric(args[[name]]) else default
MIN_SET <- number("min_set", 5)
MAX_SET <- number("max_set", 500)
MIN_SHARE <- number("min_coverage", 0.1)
OVERLAP <- number("overlap", 0.5)
FDR <- number("fdr", 0.05)
MIN_PROTEINS <- number("min_proteins", 200)
# A complex has few members, so it has its own limits
COMPLEX_MIN_SET <- 2
COMPLEX_MIN_SHARE <- 0.5
# How strongly the proteins of one set go together without any effect. The default of limma (0.01) was made for RNA. In three public
# Olink datasets with people in random groups, it gave a false set in 23 to 74 of 100 runs, and these values in 0 to 11
RELATED <- 0.05
RELATED_CLOSELY <- 0.1 # proteins of one tissue or one complex
write_tsv <- function(table, name) {
    numbers <- vapply(table, is.double, logical(1))
    table[numbers] <- lapply(table[numbers], function(x) ifelse(is.na(x), NA, formatC(x, digits = 6, format = "g", width = 1)))
    write.table(table, paste0(args[["prefix"]], name), sep = "\t", quote = FALSE, row.names = FALSE, na = "")
}
columns <- c("analysis", "model", "contrast", "collection", "set", "direction", "measured", "total", "percent_measured", "p", "fdr", "significant", "fdr_strict", "mean_effect", "carried_by", "rests_on_one_protein", "over_represented_fdr", "group", "representative")
results <- list()
notes <- list()
note <- function(contrast, text) notes[[length(notes) + 1]] <<- data.frame(contrast = contrast, note = text)

lines <- unlist(lapply(args[["gene_sets"]], function(path) paste(sub("[.]gmt.*$", "", basename(path)), readLines(path, warn = FALSE), sep = "\t")))
parts <- strsplit(lines, "\t", fixed = TRUE)
parts <- parts[lengths(parts) > 3]
sets <- lapply(parts, function(x) unique(x[-(1:3)][nzchar(x[-(1:3)])]))
collection <- vapply(parts, `[`, "", 1)
min_set <- ifelse(collection == "complexes", COMPLEX_MIN_SET, MIN_SET)
min_share <- ifelse(collection == "complexes", COMPLEX_MIN_SHARE, MIN_SHARE)
related <- ifelse(collection %in% c("complexes", "tissue"), RELATED_CLOSELY, RELATED)
names(sets) <- vapply(parts, `[`, "", 2)

table <- read.delim(args[["results"]], quote = "")
if (nrow(table) && "statistic" %in% names(table)) table <- table[!is.na(table[["statistic"]]), ]
for (name in unique(table[["contrast"]])) {
    one <- table[table[["contrast"]] == name, ]
    # One value for each protein: the assay with the fewest values below the LOD, never the one with the smallest P
    one <- one[order(one[["percent_below_lod"]], one[["feature_id"]], method = "radix"), ]
    one <- one[!duplicated(one[["uniprot"]]), ]
    if (nrow(one) < MIN_PROTEINS) {
        note(name, paste0("Not tested: ", nrow(one), " proteins are too few for gene sets (at least ", MIN_PROTEINS, ")"))
        next
    }
    # Gene sets can use gene names or UniProt IDs. A protein complex counts once
    genes <- strsplit(one[["assay"]], "[_;, ]+")
    proteins <- strsplit(one[["uniprot"]], "[_;, ]+")
    lookup <- data.frame(id = c(unlist(genes), unlist(proteins)), row = c(rep(seq_len(nrow(one)), lengths(genes)), rep(seq_len(nrow(one)), lengths(proteins))))
    members <- lapply(sets, function(x) sort(unique(lookup[["row"]][lookup[["id"]] %in% x])))
    measured <- lengths(members)
    total <- lengths(sets)
    ok <- measured >= min_set & total <= MAX_SET & measured / total >= min_share & measured < nrow(one)
    for (from in unique(collection)) note(name, paste0(from, ": ", sum(ok & collection == from), " of ", sum(collection == from), " gene sets were tested"))
    note(name, paste0("The other gene sets have fewer than ", MIN_SET, " measured members, less than ", 100 * MIN_SHARE, "% of the members measured, or more than ", MAX_SET, " members"))
    if ("complexes" %in% collection) note(name, paste0("Protein complexes have their own limits: at least ", COMPLEX_MIN_SET, " measured members and ", 100 * COMPLEX_MIN_SHARE, "% of the members"))
    if (!any(ok)) next
    # Test statistics on one scale, because the degrees of freedom differ between proteins
    z <- zscoreT(one[["statistic"]], ifelse(is.na(one[["df"]]), Inf, one[["df"]]))
    main <- cameraPR(z, members[ok], inter.gene.cor = related[ok], sort = FALSE)
    strict <- cameraPR(z, members[ok], inter.gene.cor = 2 * related[ok], sort = FALSE)
    hits <- which(one[["significant"]] == "yes")
    over <- vapply(members[ok], function(x) if (length(hits)) phyper(length(intersect(x, hits)) - 1, length(hits), nrow(one) - length(hits), length(x), lower.tail = FALSE) else NA_real_, numeric(1))
    way <- ifelse(main[["Direction"]] == "Up", 1, -1)
    label <- vapply(members[ok], function(x) paste(head(one[["assay"]][x][order(-abs(z[x]))], 5), collapse = ", "), "")
    # Does one protein make the result?
    alone <- vapply(seq_along(way), function(i) {
        x <- members[ok][[i]]
        less <- x[-which.max(z[x] * way[i])]
        if (length(less) < 2) TRUE else cameraPR(z, less, inter.gene.cor = related[ok][i])[["PValue"]] > 0.05
    }, logical(1))
    # Each collection asks its own question, so the correction is made within a collection
    correct <- function(p) ave(p, collection[ok], FUN = function(x) p.adjust(x, "BH"))
    out <- data.frame(
        analysis = one[["analysis"]][1], model = one[["model"]][1], contrast = name, collection = collection[ok], set = names(sets)[ok], direction = ifelse(way > 0, "higher", "lower"), measured = measured[ok], total = total[ok],
        percent_measured = 100 * measured[ok] / total[ok], p = main[["PValue"]], fdr = correct(main[["PValue"]]), significant = "no", fdr_strict = correct(strict[["PValue"]]),
        mean_effect = vapply(members[ok], function(x) mean(one[["effect"]][x], na.rm = TRUE), numeric(1)), carried_by = label, rests_on_one_protein = ifelse(alone, "yes", "no"), over_represented_fdr = correct(over), group = NA_integer_, representative = ""
    )
    out[["significant"]][out[["fdr"]] < FDR] <- "yes"
    # Sets that share most of their measured proteins are one finding
    chosen <- which(out[["significant"]] == "yes")
    if (length(chosen)) {
        own <- members[ok][chosen]
        groups <- if (length(chosen) == 1) 1L else {
            distance <- 1 - outer(seq_along(own), seq_along(own), Vectorize(function(a, b) length(intersect(own[[a]], own[[b]])) / min(length(own[[a]]), length(own[[b]]))))
            cutree(hclust(as.dist(distance), "average"), h = 1 - OVERLAP)
        }
        out[["group"]][chosen] <- match(groups, unique(groups[order(out[["p"]][chosen])]))
        best <- chosen[order(-out[["percent_measured"]][chosen], out[["p"]][chosen])]
        out[["representative"]][best[!duplicated(out[["group"]][best])]] <- "yes"
    }
    results[[name]] <- out[order(out[["p"]], out[["set"]], method = "radix"), ]
}
results <- if (length(results)) do.call(rbind, unname(results)) else as.data.frame(setNames(rep(list(character()), length(columns)), columns))
write_tsv(results[columns], "_gene_sets.tsv")
write_tsv(if (length(notes)) do.call(rbind, notes) else data.frame(contrast = character(), note = character()), "_gene_set_notes.tsv")
