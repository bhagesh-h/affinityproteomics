#!/usr/bin/env Rscript
#
# Counts what clean_npx() of the vendor package OlinkAnalyze would keep with its default
# settings. The result is only a comparison: the pipeline does not use the cleaned values.
#

suppressPackageStartupMessages(library(OlinkAnalyze))
arrow::set_cpu_count(as.integer("${task.cpus}"))

# Canonical columns under the names that OlinkAnalyze expects
data <- as.data.frame(arrow::read_parquet("${npx}"))
names_map <- c(
    SampleID = "sample_uid", SampleType = "sample_type", WellID = "well_id", PlateID = "plate_id",
    DataAnalysisRefID = "data_analysis_ref_id", OlinkID = "feature_id", UniProt = "uniprot", Assay = "assay",
    AssayType = "assay_type", Panel = "panel", Block = "block", Count = "count", NPX = "value",
    Normalization = "normalization", AssayQC = "assay_qc", SampleQC = "sample_qc", Panel_Version = "panel_version"
)
# Columns without any value are left out, as in the original export
filled <- names_map[vapply(names_map, function(column) any(!is.na(data[[column]])), logical(1))]
# OlinkAnalyze takes both columns for the panel version and accepts only one
if (all(c("DataAnalysisRefID", "Panel_Version") %in% names(filled))) filled <- filled[names(filled) != "Panel_Version"]
olink <- data[, filled]
names(olink) <- names(filled)
if (!any(c("DataAnalysisRefID", "Panel_Version") %in% names(olink))) olink[["DataAnalysisRefID"]] <- "NA"
for (qc in c("SampleQC", "AssayQC")) olink[[qc]][olink[[qc]] == "NOT_AVAILABLE"] <- "NA"

# sample_uid is unique for each measurement, the count is for the sample IDs of the export
ids <- unique(data[, c("sample_uid", "sample_id")])
result <- tryCatch(suppressWarnings(suppressMessages(clean_npx(dplyr::as_tibble(olink)))), error = function(e) e)
if (inherits(result, "error")) {
    message <- gsub("\\033\\\\[[0-9;]*m", "", conditionMessage(result))
    kept <- data.frame(samples = NA, assays = NA, values = NA, detail = paste("clean_npx() stopped:", gsub("[[:space:]]+", " ", message)))
} else {
    samples <- unique(ids[["sample_id"]][match(as.character(result[["SampleID"]]), ids[["sample_uid"]])])
    kept <- data.frame(samples = length(samples), assays = length(unique(result[["OlinkID"]])), values = sum(!is.na(result[["NPX"]])), detail = "default settings")
}
write.table(kept, "${prefix}_cleannpx.tsv", sep = "\\t", quote = FALSE, row.names = FALSE, na = "")

writeLines(c(
    '"${task.process}":',
    paste0("    R: ", getRversion()),
    paste0("    OlinkAnalyze: ", packageVersion("OlinkAnalyze")),
    paste0("    arrow: ", packageVersion("arrow"))
), "versions.yml")
