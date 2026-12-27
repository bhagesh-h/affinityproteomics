#!/usr/bin/env Rscript
#
# Published responses of cells in their RNA: cytokines (CytoSig), pathways (PROGENy) and transcription factors (CollecTRI).
# All become one table: type, signature, genes of the protein itself, gene, weight.
#

source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "npx_common.R"))
sources <- yaml::read_yaml(option("sources"))
advice <- "Try again later, or use the file multiomics/activity/activity_signatures.tsv.gz of an earlier run with --activity_signatures."

# The container can have the files, each with its checksum as name (containers/signatures)
store <- Sys.getenv("ACTIVITY_SIGNATURES")
origin <- c()
fetch <- function(name, source) {
    kept <- file.path(store, source[["sha256"]])
    if (nzchar(store) && file.exists(kept) && unname(tools::sha256sum(kept)) == source[["sha256"]]) {
        origin[[name]] <<- "container"
        return(kept)
    }
    origin[[name]] <<- "download"
    download(name, source)
}
download <- function(name, source) {
    path <- tempfile()
    options(timeout = 120)
    for (attempt in 1:3) {
        done <- tryCatch(utils::download.file(source[["url"]], path, mode = "wb", quiet = TRUE) == 0, error = function(e) FALSE, warning = function(w) FALSE)
        if (done) break
        if (attempt < 3) Sys.sleep(10)
    }
    if (!done) stop("'", name, "' could not be downloaded from ", source[["url"]], ". ", advice, call. = FALSE)
    found <- unname(tools::sha256sum(path))
    if (found != source[["sha256"]]) stop("The file of '", name, "' is not the expected one (checksum ", found, "). The source has changed it. ", advice, call. = FALSE)
    path
}
long <- function(type, signature, protein, gene, weight) {
    out <- data.frame(type = type, signature = signature, protein = protein, gene = toupper(gene), weight = weight)
    out[out[["weight"]] != 0 & !is.na(out[["weight"]]), ]
}
read_cytokines <- function(source) {
    table <- as.matrix(read.delim(fetch("cytokines", source), row.names = 1, check.names = FALSE))
    protein <- vapply(colnames(table), function(name) if (name %in% names(source[["genes"]])) paste(unlist(source[["genes"]][[name]]), collapse = ",") else name, "")
    long("cytokines", rep(colnames(table), each = nrow(table)), rep(protein, each = nrow(table)), rep(rownames(table), ncol(table)), as.vector(table))
}
read_pathways <- function(source) {
    space <- new.env()
    utils::data("model_human_full", package = source[["package"]], envir = space)
    table <- as.data.frame(space[["model_human_full"]])
    table <- table[order(table[["pathway"]], table[["p.value"]], table[["gene"]], method = "radix"), ]
    table <- table[ave(seq_len(nrow(table)), table[["pathway"]], FUN = seq_along) <= source[["top"]], ]
    long("pathways", as.character(table[["pathway"]]), "", as.character(table[["gene"]]), table[["weight"]])
}
read_factors <- function(source) {
    table <- read.csv(fetch("transcription_factors", source), colClasses = "character")
    table <- table[!duplicated(table[c("source", "target")]), ]
    long("transcription_factors", table[["source"]], "", table[["target"]], as.numeric(table[["weight"]]))
}
signatures <- rbind(read_cytokines(sources[["cytokines"]]), read_pathways(sources[["pathways"]]), read_factors(sources[["transcription_factors"]]))
out <- gzfile("activity_signatures.tsv.gz", "w")
signatures[["weight"]] <- signif(signatures[["weight"]], 6)
write.table(signatures, out, sep = "\t", quote = FALSE, row.names = FALSE)
close(out)
PREFIX <- ""
write_tsv(do.call(rbind, lapply(names(sources), function(name) {
    one <- sources[[name]]
    own <- signatures[signatures[["type"]] == name, ]
    version <- if (is.null(one[["package"]])) one[["version"]] else paste(one[["version"]], utils::packageVersion(one[["package"]]))
    data.frame(type = name, signatures = length(unique(own[["signature"]])), genes = length(unique(own[["gene"]])), version = version, licence = one[["licence"]], from = if (is.null(one[["package"]])) origin[[name]] else "R package", url = if (is.null(one[["url"]])) "" else one[["url"]], sha256 = if (is.null(one[["sha256"]])) "" else one[["sha256"]])
})), "activity_sources.tsv")
message(length(unique(paste(signatures[["type"]], signatures[["signature"]]))), " signatures")
