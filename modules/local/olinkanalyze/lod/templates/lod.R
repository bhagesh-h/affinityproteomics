#!/usr/bin/env Rscript
#
# Calculates the limit of detection (LOD) with olink_lod() of the vendor package
# OlinkAnalyze, from the negative controls and from a fixed LOD file, as far as each
# is possible. The function is called as published. Which LOD is used is decided in
# the next step; a source that cannot be used is reported with the reason.
#
# The LOD is written for every row: for assays with few counts it differs between
# samples of one plate.
#

suppressPackageStartupMessages(library(OlinkAnalyze))
arrow::set_cpu_count(as.integer("${task.cpus}"))

lod_file <- "${lod_file}"
data <- as.data.frame(arrow::read_parquet("${npx}"))
names_map <- c(
    SampleID = "sample_uid", SampleType = "sample_type", WellID = "well_id", PlateID = "plate_id",
    DataAnalysisRefID = "data_analysis_ref_id", OlinkID = "feature_id", UniProt = "uniprot", Assay = "assay",
    AssayType = "assay_type", Panel = "panel", Block = "block", Count = "count", ExtNPX = "ext_npx", NPX = "value",
    PCNormalizedNPX = "pc_npx", Normalization = "normalization", AssayQC = "assay_qc", SampleQC = "sample_qc"
)
olink <- data[, names_map]
names(olink) <- names(names_map)
olink[["row_id"]] <- seq_len(nrow(olink))
olink <- dplyr::as_tibble(olink)

result <- data.frame(row_id = olink[["row_id"]], negative_controls = NA_real_, fixed = NA_real_)
status <- list()
note <- function(source, possible, detail) {
    status[[source]] <<- data.frame(source = source, possible = if (possible) "yes" else "no", detail = gsub("[[:space:]]+", " ", detail))
}
calculate <- function(source, detail, ...) {
    found <- tryCatch(suppressWarnings(suppressMessages(olink_lod(olink, ...))), error = function(e) e)
    if (inherits(found, "error")) return(note(source, FALSE, paste("OlinkAnalyze stopped:", conditionMessage(found))))
    if (nrow(found) != nrow(olink)) return(note(source, FALSE, "some assays have more than one LOD for the same DataAnalysisRefID"))
    lod <- found[["LOD"]][match(result[["row_id"]], found[["row_id"]])]
    if (all(is.na(lod))) return(note(source, FALSE, "no assay of the data has an LOD in this source"))
    result[[source]] <<- lod
    note(source, TRUE, detail)
}

empty <- function(column) all(is.na(data[[column]]))
needed <- c(count = "Count", pc_npx = "PCNormalizedNPX", ext_npx = "ExtNPX", data_analysis_ref_id = "DataAnalysisRefID")
absent <- needed[vapply(names(needed), empty, logical(1))]
passed <- length(unique(data[["sample_uid"]][data[["sample_type"]] == "NEGATIVE_CONTROL" & data[["sample_qc"]] %in% "PASS"]))
if (length(absent) > 0) {
    reason <- paste("the export has no values in", paste(absent, collapse = ", "))
    note("negative_controls", FALSE, reason)
} else if (passed < 10) {
    note("negative_controls", FALSE, paste(passed, "negative controls passed quality control, at least 10 are needed"))
} else {
    calculate("negative_controls", paste("calculated from", passed, "negative controls"), lod_method = "NCLOD")
}

if (lod_file == "") {
    note("fixed", FALSE, "no fixed LOD file was given (column 'lod_file' of the samplesheet)")
} else {
    wanted <- c("OlinkID", "DataAnalysisRefID", "LODNPX", "LODCount", "LODMethod", "Panel")
    header <- names(utils::read.table(lod_file, sep = ";", header = TRUE, nrows = 1))
    if (!all(wanted %in% header)) {
        note("fixed", FALSE, paste0(basename(lod_file), " is not a fixed LOD file of the vendor: it needs the columns ", paste(wanted, collapse = ", "), ", separated by semicolons"))
    } else if (length(absent) > 0) {
        note("fixed", FALSE, reason)
    } else {
        calculate("fixed", paste("read from", basename(lod_file)), lod_method = "FixedLOD", lod_file_path = lod_file)
    }
}

arrow::write_parquet(result, "${prefix}.parquet", compression = "zstd")
write.table(do.call(rbind, status), "${prefix}.tsv", sep = "\\t", quote = FALSE, row.names = FALSE)

writeLines(c(
    '"${task.process}":',
    paste0("    R: ", getRversion()),
    paste0("    OlinkAnalyze: ", packageVersion("OlinkAnalyze")),
    paste0("    arrow: ", packageVersion("arrow"))
), "versions.yml")
