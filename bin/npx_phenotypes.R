#!/usr/bin/env Rscript
#
# Protein values for a genetic study: one value for each person and protein.
#   people      one sample for each person, from the visit with the most people
#   values      the part that age, sex, dataset and plate do not explain, as ranks on a normal scale
# Values below the limit of detection stay, as in the large studies. Their share is in the table of the proteins.
#

source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "npx_common.R"))
MIN_PEOPLE <- 50
MIN_FILLED <- 0.8 # share of the people with a value
finish <- function(status, sentence) {
    writeLines(jsonlite::toJSON(list(status = status, sentence = sentence, notes = as.list(notes)), auto_unbox = TRUE, pretty = TRUE), paste0(PREFIX, "_phenotypes.json"))
    quit(status = 0)
}

data <- load_values(args[["npx"]])
samples <- load_people(args[["samples"]], unique(data[["key"]]), NULL, character())
every <- do.call(rbind, lapply(args[["samples"]], function(path) {
    table <- utils::read.delim(path, colClasses = "character", check.names = FALSE, quote = "\"")
    table[c("dataset", "sample_id", intersect(c("subject_id", "timepoint"), names(table)))]
}))
every[["key"]] <- paste(every[["dataset"]], every[["sample_id"]], sep = "|")
every <- every[every[["key"]] %in% data[["key"]], ]
if (!is.null(every[["timepoint"]]) && length(unique(every[["timepoint"]])) > 1) {
    # The visit with the most people, so that all values come from the same time
    visits <- sort(table(every[!duplicated(every[c("subject_id", "timepoint")]), "timepoint"]), decreasing = TRUE)
    wanted <- every[["key"]][every[["timepoint"]] == names(visits)[1]]
    paths <- file.path("one_visit", basename(args[["samples"]]))
    dir.create("one_visit")
    for (k in seq_along(paths)) {
        table <- utils::read.delim(args[["samples"]][k], colClasses = "character", check.names = FALSE, quote = "\"")
        utils::write.table(table[paste(table[["dataset"]], table[["sample_id"]], sep = "|") %in% wanted, , drop = FALSE], paths[k], sep = "\t", row.names = FALSE, na = "")
    }
    notes <- character()
    note("Only samples of the visit '", names(visits)[1], "' are used, because it has the most people")
    samples <- load_people(paths, unique(data[["key"]]), NULL, character())
}

# People of the genotypes
person <- if (is.null(samples[["subject_id"]])) samples[["sample_id"]] else ifelse(nzchar(samples[["subject_id"]]), samples[["subject_id"]], samples[["sample_id"]])
if (length(args[["genotype_samples"]])) {
    links <- utils::read.csv(option("genotype_samples"), sep = if (grepl("[.]tsv$", option("genotype_samples"))) "\t" else ",", colClasses = "character")
    samples[["genotype_id"]] <- links[["genotype_id"]][match(person, links[["subject_id"]])]
} else {
    samples[["genotype_id"]] <- person
}
samples[["person"]] <- person
samples <- samples[!is.na(samples[["genotype_id"]]) & nzchar(samples[["genotype_id"]]), ]

# Covariates: the ones of the user, or age and sex if the table has them
chosen <- if (length(args[["covariates"]])) strsplit(option("covariates"), ",")[[1]] else intersect(c("age", "reported_sex"), names(samples))
absent <- setdiff(chosen, names(samples))
if (length(absent)) {
    message("ERROR: The sample table has no column ", paste0("'", absent, "'", collapse = ", "), " (--genotype_covariates).")
    quit(status = 1)
}
filled <- Reduce(`&`, lapply(chosen, function(name) !is.na(samples[[name]]) & nzchar(samples[[name]])), rep(TRUE, nrow(samples)))
if (any(!filled)) note(sum(!filled), " people are not used, because ", paste(chosen, collapse = " or "), " is missing")
samples <- samples[filled, ]
if (nrow(samples) < MIN_PEOPLE) finish("not_possible", paste0("Only ", nrow(samples), " people have protein values and the covariates. At least ", MIN_PEOPLE, " are needed."))
note(if (length(chosen)) paste0("The effects of ", paste(chosen, collapse = ", "), " were removed from the protein values first") else "No covariates were given, and the sample table has no columns age and reported_sex")

known <- one_assay(data)
X <- matrix_of(data, samples, known)
known <- known[colMeans(!is.na(X)) >= MIN_FILLED & apply(X, 2, function(x) length(unique(x[!is.na(x)]))) > nrow(X) / 4, ]
if (!nrow(known)) finish("not_possible", "No protein has values for enough people.")
if (nrow(known) < ncol(X)) note(ncol(X) - nrow(known), " proteins are left out, because fewer than ", 100 * MIN_FILLED, "% of the people have a value, or most values are equal")
X <- X[, known[["feature_id"]], drop = FALSE]

# The plate and the dataset change the values of many samples at once
plates <- unique(as.data.frame(arrow::read_parquet(args[["npx"]][1], col_select = dplyr::any_of(c("dataset", "sample_id", "plate_id")))))
samples[["plate"]] <- plates[["plate_id"]][match(samples[["key"]], paste(plates[["dataset"]], plates[["sample_id"]], sep = "|"))]
technical <- Filter(function(name) length(unique(samples[[name]][!is.na(samples[[name]])])) %in% 2:max(2, floor(nrow(samples) / 10)) && !anyNA(samples[[name]]), c("dataset", "plate"))
Z <- design_of(samples, chosen)
W <- cbind(1, Z, design_of(samples, technical))
W <- W[, qr(W)[["pivot"]][seq_len(qr(W)[["rank"]])], drop = FALSE]
normal <- function(x) stats::qnorm((rank(x, na.last = "keep") - 0.5) / sum(!is.na(x)))
values <- apply(X, 2, function(x) {
    ok <- !is.na(x)
    x[ok] <- stats::residuals(stats::lm.fit(W[ok, , drop = FALSE], x[ok]))
    normal(x)
})

low <- tapply(data[["below_lod"]] %in% TRUE, data[["feature_id"]], mean)
places <- utils::read.delim(option("positions"), colClasses = "character")
at <- match(known[["uniprot"]], places[["uniprot"]])
short <- paste0("Y", seq_len(nrow(known)))
proteins <- data.frame(phenotype = short, known[c("feature_id", "uniprot", "assay")], people = colSums(!is.na(values)), percent_below_lod = 100 * low[known[["feature_id"]]], places[at, c("chromosome", "start", "end")])
without <- sum(is.na(proteins[["start"]]) | proteins[["start"]] == "")
if (without) note(without, " of ", nrow(proteins), " proteins have no gene with one known position. Variants near their gene cannot be told from others")
colnames(values) <- short
ids <- data.frame(FID = 0, IID = samples[["genotype_id"]])
utils::write.table(data.frame(ids, values), paste0(PREFIX, "_phenotypes.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
colnames(Z) <- if (ncol(Z)) make.names(colnames(Z), unique = TRUE)
utils::write.table(data.frame(ids, Z, check.names = FALSE), paste0(PREFIX, "_people_covariates.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write_tsv(data.frame(genotype_id = samples[["genotype_id"]], sample = paste(samples[["dataset"]], samples[["sample_id"]]), subject_id = samples[["person"]]), "_people.tsv")
write_tsv(proteins, "_pqtl_input.tsv")
finish("done", paste0(nrow(samples), " people and ", nrow(proteins), " proteins"))
