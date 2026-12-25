#!/usr/bin/env Rscript
#
# Runs check_npx() of the vendor package OlinkAnalyze on the canonical table and
# writes its findings as one table. The function is called as published; findings
# do not stop the run, they go to the input checks.
#

suppressPackageStartupMessages(library(OlinkAnalyze))
arrow::set_cpu_count(as.integer("${task.cpus}"))

# Canonical columns under the names that OlinkAnalyze expects
data <- as.data.frame(arrow::read_parquet("${npx}"))
names_map <- c(
    SampleID = "sample_id", SampleType = "sample_type", WellID = "well_id", PlateID = "plate_id",
    DataAnalysisRefID = "data_analysis_ref_id", OlinkID = "feature_id", UniProt = "uniprot", Assay = "assay",
    AssayType = "assay_type", Panel = "panel", Block = "block", Count = "count", NPX = "value",
    Normalization = "normalization", AssayQC = "assay_qc", SampleQC = "sample_qc", LOD = "lod_imported",
    Panel_Version = "panel_version"
)
# Columns without any value are left out, as in the original export
filled <- names_map[vapply(names_map, function(column) any(!is.na(data[[column]])), logical(1))]
# OlinkAnalyze takes both columns for the panel version and accepts only one
if (all(c("DataAnalysisRefID", "Panel_Version") %in% names(filled))) filled <- filled[names(filled) != "Panel_Version"]
olink <- data[, filled]
names(olink) <- names(filled)
# check_npx() stops at a missing column before it checks anything else. Columns that
# the file does not have are given as text "NA"; the input checks report them
if (!any(c("DataAnalysisRefID", "Panel_Version") %in% names(olink))) olink[["DataAnalysisRefID"]] <- "NA"
for (qc in c("SampleQC", "AssayQC")) olink[[qc]][olink[[qc]] == "NOT_AVAILABLE"] <- "NA"
olink[["SampleID"]] <- data[["sample_uid"]]

shown <- function(x) {
    x <- sort(unique(as.character(x)))
    text <- paste(head(x, 5), collapse = ", ")
    if (length(x) > 5) text <- paste0(text, " and ", length(x) - 5, " more")
    gsub("[\\t\\r\\n]+", " ", text)
}
# Findings that OlinkAnalyze itself treats as information are not problems
information <- c("assay_qc", "non_unique_uniprot")
olink <- dplyr::as_tibble(olink)
result <- tryCatch(suppressWarnings(suppressMessages(check_npx(olink))), error = function(e) e)
if (inherits(result, "error")) {
    message <- gsub("\\033\\\\[[0-9;]*m", "", conditionMessage(result))
    findings <- data.frame(check = "check_npx", status = "problem", count = 1L, examples = paste("stopped:", gsub("[[:space:]]+", " ", message)))
} else {
    findings <- do.call(rbind, lapply(setdiff(names(result), "col_names"), function(check) {
        found <- result[[check]]
        count <- if (is.data.frame(found)) nrow(found) else length(found)
        examples <- if (count == 0) "" else if (is.data.frame(found)) shown(do.call(paste, c(found, sep = " "))) else shown(found)
        status <- if (count == 0) "ok" else if (check %in% information) "information" else "problem"
        data.frame(check = check, status = status, count = count, examples = examples)
    }))
}
write.table(findings, "${prefix}_olinkanalyze.tsv", sep = "\\t", quote = FALSE, row.names = FALSE)

writeLines(c(
    '"${task.process}":',
    paste0("    R: ", getRversion()),
    paste0("    OlinkAnalyze: ", packageVersion("OlinkAnalyze")),
    paste0("    arrow: ", packageVersion("arrow"))
), "versions.yml")
