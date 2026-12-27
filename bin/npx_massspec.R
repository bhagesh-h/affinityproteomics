#!/usr/bin/env Rscript
#
# One value for each protein and run from a table of peptides (report or peptide matrix of DIA-NN, or quantms table in the MSstats layout).
#   limpa models the chance that a peptide is detected at its intensity. A missing peptide is
#   information (probably low), and nothing is filled in with a made-up constant.
# A protein without any detected peptide in a run gets the value that limpa expects, and a limit of
# detection above it, so all later steps treat it as "below the limit of detection".
#

suppressPackageStartupMessages(library(limpa))

given <- commandArgs(TRUE)
starts <- grep("^--", given)
args <- lapply(seq_along(starts), function(i) given[seq_len(length(given)) > starts[i] & seq_len(length(given)) < c(starts, length(given) + 1)[i + 1]])
names(args) <- sub("^--", "", given[starts])
MAX_Q <- 0.01 # share of wrong identifications that is accepted
CPUS <- if (length(args[["cpus"]])) as.integer(args[["cpus"]]) else 1L
PARTS <- 24 # of the proteins, which are calculated side by side
MIN_RUNS <- 4 # fewer runs do not show how detection depends on the intensity
stop_with <- function(...) {
    message("ERROR: ", ...)
    quit(status = 2)
}
notes <- character()
note <- function(...) notes <<- c(notes, paste0(...))

path <- args[["input"]]
COLUMNS <- c("Run", "Precursor.Id", "Protein.Group", "Genes", "Precursor.Normalised", "Decoy", "Q.Value", "Global.Q.Value", "Lib.Q.Value", "Global.PG.Q.Value", "Lib.PG.Q.Value", "ProteinName", "PeptideSequence", "PrecursorCharge", "Intensity")
first <- if (identical(readBin(path, "raw", 4), charToRaw("PAR1"))) "" else readLines(path, n = 1, warn = FALSE)
titles <- gsub('"', "", strsplit(first, "\t")[[1]])
if (all(c("Precursor.Id", "Protein.Group") %in% titles) && !"Run" %in% titles) {
    # The matrix has the runs as columns after the precursor, named by the raw files with their folders
    wide <- as.data.frame(arrow::read_delim_arrow(path, delim = "\t"))
    from <- match("Precursor.Id", titles) + 1
    if (from > length(titles)) stop_with(basename(path), " has no column with a run after 'Precursor.Id'.")
    columns <- from:length(titles)
    runs <- sub("[.](raw|d|wiff2?|mzml|dia|htrms)$", "", sub("^.*[/\\\\]", "", titles[columns]), ignore.case = TRUE)
    if (anyDuplicated(runs)) stop_with(basename(path), " has several columns for the run ", runs[duplicated(runs)][1], ".")
    data <- data.frame(
        Run = rep(runs, each = nrow(wide)), Precursor.Id = wide[["Precursor.Id"]], Protein.Group = wide[["Protein.Group"]], Genes = if ("Genes" %in% titles) wide[["Genes"]] else NA,
        Precursor.Normalised = as.numeric(unlist(wide[columns], use.names = FALSE))
    )
    note("The matrix of the peptides has no q values. DIA-NN filters it itself, usually at 0.01")
} else if (!nzchar(first)) {
    data <- arrow::read_parquet(path, col_select = tidyselect::any_of(COLUMNS))
} else {
    data <- arrow::read_delim_arrow(path, delim = if (grepl("\t", first)) "\t" else if (grepl(";", first)) ";" else ",", col_select = tidyselect::any_of(COLUMNS))
}
data <- as.data.frame(data)
if ("Precursor.Id" %in% names(data)) {
    names(data)[match(c("Run", "Precursor.Id", "Protein.Group", "Precursor.Normalised"), names(data))] <- c("run", "precursor", "group", "intensity")
    if ("Decoy" %in% names(data)) data <- data[data[["Decoy"]] == 0, ]
    # The library values count if DIA-NN searched twice ("match between runs"). Without that they are 0, and the global values count
    twice <- any(data[["Lib.Q.Value"]] > 0, na.rm = TRUE)
    for (name in intersect(c("Q.Value", if (twice) c("Lib.Q.Value", "Lib.PG.Q.Value") else c("Global.Q.Value", "Global.PG.Q.Value")), names(data))) {
        wrong <- is.na(data[[name]]) | data[[name]] > MAX_Q
        if (any(wrong)) note(sum(wrong), " of ", nrow(data), " rows left out, because ", name, " is above ", MAX_Q)
        data <- data[!wrong, ]
    }
} else {
    data[["precursor"]] <- paste0(data[["PeptideSequence"]], data[["PrecursorCharge"]])
    names(data)[match(c("Run", "ProteinName", "Intensity"), names(data))] <- c("run", "group", "intensity")
    # Several fragments of one peptide are one value
    data <- stats::aggregate(intensity ~ run + precursor + group, data[!is.na(data[["intensity"]]), ], sum)
}
foreign <- grepl("(^|;)(CON_|Cont_|contam_|CONTAMINANT_|DECOY_|rev_)", data[["group"]], ignore.case = TRUE)
if (any(foreign)) note(length(unique(data[["group"]][foreign])), " protein groups with contaminants or decoys are left out")
data <- data[!foreign & !is.na(data[["group"]]) & nzchar(data[["group"]]) & !is.na(data[["intensity"]]) & data[["intensity"]] > 0, ]
if (!nrow(data)) stop_with(basename(path), " has no peptide with an intensity and a q value of ", MAX_Q, " or less.")

runs <- sort(unique(as.character(data[["run"]])), method = "radix")
if (length(runs) < MIN_RUNS) stop_with(basename(path), " has ", length(runs), " runs. At least ", MIN_RUNS, " are needed to see how the detection of a peptide depends on its intensity.")
key <- paste(data[["group"]], data[["precursor"]], sep = "\t")
if (anyDuplicated(paste(key, data[["run"]], sep = "\t"))) stop_with(basename(path), " has several rows for the same peptide and run. Give the main report of one search.")
keys <- sort(unique(key), method = "radix")
values <- matrix(NA_real_, length(keys), length(runs), dimnames = list(keys, runs))
values[cbind(match(key, keys), match(data[["run"]], runs))] <- log2(data[["intensity"]])
genes <- data.frame(group = sub("\t.*$", "", keys), row.names = keys)
peptides <- new("EList", list(E = values, genes = genes))
note(length(keys), " peptides of ", length(unique(genes[["group"]])), " protein groups in ", length(runs), " runs, ", round(100 * mean(is.na(values)), 1), "% of the values are missing")

# The same steps as dpcQuant() of limpa. After the common settings are known, each protein is calculated on its own,
# so that they can be spread over the processors. The standard errors are not needed and would take most of the time
quantify <- function(slope_and_start) {
    ids <- genes[["group"]]
    common <- dpcQuantHyperparam(peptides, protein.id = ids, dpc.slope = slope_and_start[2])
    size <- table(factor(ids, unique(ids)))
    if (length(common[["sigma"]]) > 1) common[["sigma"]] <- setNames(common[["sigma"]], names(size))
    # The proteins with the most peptides take longest, so they are spread over the parts. The parts are the same for any number of
    # processors, because limpa starts its search for the best value from the averages of a part
    part <- setNames(integer(length(size)), names(size))
    part[order(-size, names(size), method = "radix")] <- rep_len(c(seq_len(PARTS), rev(seq_len(PARTS))), length(size))
    done <- parallel::mclapply(split(names(size), part), function(own) {
        rows <- ids %in% own
        peptides2Proteins(values[rows, , drop = FALSE], protein.id = ids[rows],
            sigma = if (length(common[["sigma"]]) > 1) unname(common[["sigma"]][unique(ids[rows])]) else common[["sigma"]], dpc = slope_and_start,
            prior.mean = common[["prior.mean"]], prior.sd = max(common[["prior.sd"]], 1), prior.logFC = max(common[["prior.logFC"]], 1))[["E"]]
    }, mc.cores = CPUS, mc.preschedule = FALSE)
    broken <- vapply(done, inherits, TRUE, "try-error")
    if (any(broken)) stop(done[[which(broken)[1]]])
    do.call(rbind, unname(done))[names(size), , drop = FALSE]
}

# The slope says how fast the chance of detection falls with the intensity. Without missing values there is nothing to learn
fitted <- if (anyNA(values)) tryCatch(suppressWarnings(dpc(peptides)), error = function(e) NULL)
if (is.null(fitted) || !all(is.finite(fitted[["dpc"]]))) {
    note("The chance of detection could not be estimated from these data, the usual slope of 0.8 is used")
    E <- quantify(c(estimateDPCIntercept(peptides, dpc.slope = 0.8), 0.8))
} else {
    note("Chance of detection: slope ", signif(fitted[["dpc"]][2], 3), " for each doubling of the intensity (0 means that missing values are random)")
    E <- quantify(fitted[["dpc"]])
}
seen <- rowsum((!is.na(values)) * 1L, genes[["group"]])[rownames(E), , drop = FALSE]
lowest <- apply(ifelse(seen > 0, E, NA), 1, min, na.rm = TRUE)
limit <- matrix(lowest, nrow(E), ncol(E))
limit[seen == 0] <- pmax(limit, E + 0.001)[seen == 0]
note(sum(seen == 0), " of ", length(E), " protein values have no detected peptide. They count as below the limit of detection")

# The first protein of a group is used to match other platforms and gene sets. The whole group stays in the ID
first <- sub("-[0-9]+$", "", sub("^(sp|tr)[|]([^|]+)[|].*$", "\\2", sub(";.*$", "", rownames(E))))
label <- if ("Genes" %in% names(data)) sub(";.*$", "", data[["Genes"]][match(rownames(E), data[["group"]])]) else rep(NA, nrow(E))
label <- ifelse(is.na(label) | !nzchar(label), first, label)
several <- sum(grepl(";", rownames(E)))
if (several) note(several, " of ", nrow(E), " protein groups have several proteins that these peptides cannot tell apart. The first one is used for the name")
out <- data.frame(
    SampleID = rep(colnames(E), each = nrow(E)), ProteinGroup = rownames(E), UniProt = first, Assay = label, Panel = "mass spectrometry",
    Log2Intensity = as.vector(E), LOD = as.vector(limit), Count = as.vector(seen), stringsAsFactors = FALSE
)
out <- arrow::arrow_table(out)
out$metadata <- list(notes = paste(notes, collapse = "\n")) # with [["metadata"]] it would be a column
arrow::write_parquet(out, args[["output"]])
message(paste(notes, collapse = "\n"))
