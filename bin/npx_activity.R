#!/usr/bin/env Rscript
#
# Activity of cytokines, pathways and transcription factors, estimated from the RNA of the same people.
#   activity    one value for each sample and signature
#   cytokines   does a cytokine that was measured in plasma agree with the response of the cells to it?
# Only RNA is used. The signatures describe how cells change their RNA, so proteins in plasma would give numbers without a meaning.
#

source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "npx_common.R"))
FDR <- as.numeric(option("fdr", "0.05"))
SMALLEST <- 15  # people for a comparison
PART <- 0.5     # of the genes of a signature must be in the RNA
GENES <- 5      # of a signature, at least
PENALTY <- 1e4  # of the ridge regression, the value of the authors of CytoSig
finish <- function(status, reason, results = list(), facts = list()) {
    empty <- list(activity_signatures = c("data", "type", "signature"), activity_cytokines = c("data", "cytokine"))
    for (name in names(empty)) write_tsv(if (is.null(results[[name]])) as.data.frame(setNames(rep(list(character()), length(empty[[name]])), empty[[name]])) else results[[name]], paste0("_", name, ".tsv"))
    writeLines(jsonlite::toJSON(c(list(analysis = option("analysis"), status = status, reason = reason, notes = as.list(notes)), facts), auto_unbox = TRUE, null = "null", digits = 6, pretty = TRUE), paste0(PREFIX, "_activity.json"))
    message(PREFIX, ": ", status, if (nzchar(reason)) paste0(", ", reason))
    quit(status = 0)
}
read_values <- function(path, ...) read.delim(path, check.names = FALSE, quote = "", ...)
signatures <- read_values(option("signatures"), colClasses = c(signature = "character", protein = "character", gene = "character"))
if (!all(c("type", "signature", "protein", "gene", "weight") %in% names(signatures))) stop("The table of --activity_signatures needs the columns type, signature, protein, gene and weight", call. = FALSE)
if (length(odd <- setdiff(signatures[["type"]], c("cytokines", "pathways", "transcription_factors")))) stop("Unknown type in --activity_signatures: ", paste(odd, collapse = ", "), call. = FALSE)
signatures[["gene"]] <- toupper(signatures[["gene"]])
signatures <- signatures[!duplicated(signatures[c("type", "signature", "gene")]), ]
samples <- read_values(option("samples"), colClasses = "character")

# --- activity ---------------------------------------------------------------------------------------------------

# The same columns as the values of the proteins, so that the same models can be used
write_for_models <- function(activity, type, name) {
    rows <- expand.grid(signature = seq_len(nrow(activity)), sample = seq_len(ncol(activity)))
    own <- samples[match(colnames(activity), samples[["sample"]])[rows[["sample"]]], ]
    names <- rownames(activity)[rows[["signature"]]]
    value <- as.vector(t(scale(t(activity))))
    long <- data.frame(
        dataset = own[["dataset"]], sample_id = own[["sample_id"]], sample_type = "SAMPLE", assay_type = "assay", feature_id = names, uniprot = names, assay = names,
        panel = gsub("_", " ", type), plate_id = own[["plate"]], value = value, unit = "SD", below_lod = NA, lod = NA_real_, use = !is.na(value)
    )
    arrow::write_parquet(long, paste0(PREFIX, "_", name, "_", type, ".parquet"))
}
load_rna <- function(path) {
    table <- read_values(path, colClasses = c(feature = "character", gene = "character"))
    values <- as.matrix(table[-(1:2)])
    # A gene with several rows counts once, with the row of the highest values
    order <- order(-rowMeans(values, na.rm = TRUE), table[["feature"]], method = "radix")
    order <- order[!duplicated(table[["gene"]][order]) & nzchar(table[["gene"]][order])]
    values <- values[order, , drop = FALSE]
    rownames(values) <- table[["gene"]][order]
    values <- values - rowMeans(values, na.rm = TRUE)
    values[is.na(values)] <- 0
    values
}
weights_of <- function(own, genes) {
    names <- unique(own[["signature"]])
    W <- matrix(0, length(genes), length(names), dimnames = list(genes, names))
    W[cbind(match(own[["gene"]], genes), match(own[["signature"]], names))] <- own[["weight"]]
    W
}
# Ridge regression of all cytokines together. The authors compare the coefficient with 1000 random orders of the genes.
# The mean (0) and the spread over all possible orders are known exactly, so nothing is random here
ridge <- function(values, own, genes) {
    values <- values[rownames(values) %in% genes, , drop = FALSE]
    X <- scale(weights_of(own, rownames(values)))
    Y <- scale(values)
    A <- solve(crossprod(X) + diag(PENALTY, ncol(X)), t(X))
    (A %*% Y) / sqrt(rowSums(A^2))
}
linear <- function(values, own, method) {
    network <- data.frame(source = own[["signature"]], target = own[["gene"]], mor = own[["weight"]])
    out <- as.data.frame(method(values, network, .source = "source", .target = "target", .mor = "mor", minsize = GENES))
    wide <- tapply(out[["score"]], list(out[["source"]], factor(out[["condition"]], colnames(values))), `[`, 1)
    wide[, colnames(values), drop = FALSE]
}
estimate <- function(type, values) {
    all <- signatures[signatures[["type"]] == type, ]
    if (!nrow(all)) return(NULL)
    own <- all[all[["gene"]] %in% rownames(values), ]
    total <- table(factor(all[["signature"]], unique(all[["signature"]])))
    measured <- table(factor(own[["signature"]], names(total)))
    ready <- names(total)[measured >= GENES & measured / total >= PART]
    out <- data.frame(type = type, signature = names(total), protein = all[["protein"]][match(names(total), all[["signature"]])], measured = as.vector(measured), genes = as.vector(total), used = ifelse(names(total) %in% ready, "yes", paste0("no, fewer than ", GENES, " genes or fewer than ", 100 * PART, "% of the genes are in the RNA")))
    own <- own[own[["signature"]] %in% ready, ]
    # Genes that no signature uses are kept for the linear models, they show what is usual in the sample
    activity <- if (length(ready)) switch(type, cytokines = ridge(values, own, all[["gene"]]), pathways = linear(values, own, decoupleR::run_mlm), transcription_factors = linear(values, own, decoupleR::run_ulm))
    list(summary = out, activity = activity)
}

# --- comparison with the plasma ---------------------------------------------------------------------------------------

protein <- as.matrix(read_values(option("matrix"), row.names = 1, colClasses = c(feature_id = "character")))
features <- read_values(option("features"), colClasses = c(feature_id = "character"))
features <- features[match(rownames(protein), features[["feature_id"]]), ]
genes_of <- strsplit(toupper(features[["assay"]]), "[_;, ]+")
cells <- grep("^cell_", names(samples), value = TRUE)
filled <- complete_columns(samples, c("age", "sex", "reported_sex", cells))
if (!length(cells)) note("The sample table has no columns with the shares of the blood cells (cell_...). The estimated activity also follows the mixture of cells")
compare <- function(name, activity) {
    known <- signatures[signatures[["type"]] == "cytokines" & !duplicated(signatures[c("type", "signature")]), ]
    wanted <- strsplit(toupper(known[["protein"]][match(rownames(activity), known[["signature"]])]), ",")
    index <- do.call(rbind, lapply(seq_along(wanted), function(k) {
        at <- which(vapply(genes_of, function(own) any(own %in% wanted[[k]]), TRUE))
        if (length(at)) data.frame(k = k, at = at)
    }))
    # Several visits of one person are no independent proof, the first one counts
    sample <- first_of_person(colnames(activity), samples)
    if (is.null(index) || length(sample) < SMALLEST) return(NULL)
    Z <- design_of(samples[match(sample, samples[["sample"]]), , drop = FALSE], filled)
    a <- ranks_left(protein[index[["at"]], sample, drop = FALSE], Z)
    b <- ranks_left(activity[, sample, drop = FALSE], Z)
    all <- vapply(seq_len(nrow(b)), function(k) vapply(seq_len(nrow(a)), function(i) {
        ok <- !is.na(a[i, ])
        if (sum(ok) >= SMALLEST) suppressWarnings(cor(a[i, ok], b[k, ok])) else NA_real_
    }, 0), numeric(nrow(a)))
    all <- matrix(all, nrow(a), nrow(b))
    own <- all[cbind(seq_len(nrow(a)), index[["k"]])]
    n <- rowSums(!is.na(a))
    out <- data.frame(data = name, cytokine = rownames(activity)[index[["k"]]], protein = features[["assay"]][index[["at"]]], feature_id = features[["feature_id"]][index[["at"]]], percent_below_lod = features[["percent_below_lod"]][index[["at"]]], samples = n, correlation = own, p = p_of_correlation(own, n, ncol(Z)))
    out[["fdr"]] <- p.adjust(out[["p"]], "BH")
    out[["place_of_own_response"]] <- rowSums(all > own) + 1
    out[["responses"]] <- nrow(b)
    out[["agreement"]] <- ifelse(is.na(out[["fdr"]]), NA, ifelse(out[["fdr"]] >= FDR, "not shown", ifelse(own <= 0, "opposite", ifelse(out[["place_of_own_response"]] <= 3, "agree", "agree, but other responses fit better"))))
    # Do the measured cytokines fit to their own response better than to the responses of the others?
    usable <- which(!is.na(own))
    chance <- NA_real_
    if (length(usable) >= 5) {
        set.seed(1)
        random <- replicate(10000, mean(all[cbind(usable, sample.int(nrow(b))[index[["k"]][usable]])]))
        chance <- (sum(random >= mean(own[usable])) + 1) / 10001
    }
    list(table = out[order(out[["p"]], out[["cytokine"]], out[["feature_id"]], method = "radix"), ], chance = chance, cytokines = length(unique(index[["k"]][usable])))
}

# --- all RNA data ----------------------------------------------------------------------------------------------------------

summaries <- compared <- facts <- list()
for (path in sort(args[["rna"]])) {
    name <- sub("^rna_", "", sub("[.]tsv[.]gz$", "", basename(path)))
    values <- load_rna(path)
    if (ncol(values) < 3) {
        note("'", name, "' has fewer than 3 samples and is not used")
        next
    }
    parts <- lapply(setNames(nm = unique(signatures[["type"]])), estimate, values = values)
    summaries[[name]] <- cbind(data = name, do.call(rbind, lapply(parts, `[[`, "summary")))
    activity <- do.call(rbind, lapply(names(parts), function(type) {
        one <- parts[[type]][["activity"]]
        if (is.null(one)) return(NULL)
        write_for_models(one, type, name)
        data.frame(type = type, signature = rownames(one), signif(one, 6), check.names = FALSE)
    }))
    if (is.null(activity)) {
        note("No signature has enough genes in '", name, "'. The names of the genes must be symbols, for example IL6")
        next
    }
    out <- gzfile(paste0(PREFIX, "_", name, "_activity.tsv.gz"), "w")
    write.table(activity, out, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
    close(out)
    result <- if (!is.null(parts[["cytokines"]][["activity"]])) compare(name, parts[["cytokines"]][["activity"]])
    compared[[name]] <- result[["table"]]
    agree <- sum(result[["table"]][["agreement"]] %in% "agree")
    facts[[name]] <- list(
        data = name, samples = ncol(values), genes = nrow(values), signatures = as.list(table(activity[["type"]])), measured_cytokines = if (is.null(result)) 0 else result[["cytokines"]], agree = agree, chance = if (is.null(result) || is.na(result[["chance"]])) NULL else result[["chance"]],
        sentence = if (is.null(result)) "No cytokine with a known response was measured in enough people." else paste0(agree, " of ", nrow(result[["table"]]), " measured cytokines agree with the response of the cells to them.", if (!is.na(result[["chance"]])) if (result[["chance"]] < 0.05) " Over all of them, the measured cytokines fit better to their own response than to the responses of other cytokines." else paste0(" Over all of them, the measured cytokines do not fit better to their own response than to the responses of other cytokines.", if (agree) " So the single agreements can have a common cause, for example the mixture of blood cells."))
    )
}
if (!length(facts)) finish("skipped", "no signature could be estimated", list(activity_signatures = do.call(rbind, summaries)))
note("The activity is estimated from the RNA. It says how much a sample looks like cells after contact with a cytokine, not that this cytokine was there")
note("Transcription factors with the same genes change together, so a list of several factors can have one common reason")
note("Cytokines act near the cells that release them. The amount in plasma and the response of blood cells can differ, and both can be right")
finish("done", "", list(activity_signatures = do.call(rbind, summaries), activity_cytokines = do.call(rbind, compared)), list(adjusted_for = as.list(filled), results = unname(facts)))
