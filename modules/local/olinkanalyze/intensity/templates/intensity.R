#!/usr/bin/env Rscript
#
# Shift of every assay on every plate for intensity normalisation, calculated by
# olink_normalization() of the vendor package (reference median normalisation, where the
# reference is the median of the assay over all plates). The values are changed later, by
# npx_normalise.py, after it has checked that the shifts can be trusted.
#

suppressPackageStartupMessages(library(OlinkAnalyze))
arrow::set_cpu_count(as.integer("${task.cpus}"))

data <- as.data.frame(arrow::read_parquet("${npx}"))
data <- data[data[["sample_type"]] == "SAMPLE" & data[["assay_type"]] == "assay" & !is.na(data[["plate_id"]]), ]
# As the vendor describes it: samples with a warning do not count for the medians
counts <- data[["use"]] & !(data[["sample_qc"]] %in% c("WARN", "FAIL"))
olink <- dplyr::tibble(
    SampleID = data[["sample_uid"]], PlateID = data[["plate_id"]], OlinkID = data[["feature_id"]],
    UniProt = data[["uniprot"]], Assay = data[["assay"]], Panel = data[["panel"]], Block = data[["block"]],
    NPX = ifelse(counts, data[["value"]], NA_real_), Normalization = data[["normalization"]],
    SampleQC = "PASS", AssayQC = "PASS", DataAnalysisRefID = "NA"
)
# An assay without any value on a plate gets no shift
key <- paste(olink[["OlinkID"]], olink[["PlateID"]], sep = "\\r")
olink <- olink[key %in% key[!is.na(olink[["NPX"]])], ]

medians <- tapply(olink[["NPX"]], olink[["OlinkID"]], median, na.rm = TRUE)
reference <- dplyr::tibble(OlinkID = names(medians), Reference_NPX = as.numeric(medians))
shifts <- lapply(sort(unique(olink[["PlateID"]])), function(plate) {
    one <- olink[olink[["PlateID"]] == plate, ]
    normalised <- suppressMessages(olink_normalization(
        df1 = one, overlapping_samples_df1 = unique(one[["SampleID"]]), df1_project_nr = "plate",
        reference_medians = reference[reference[["OlinkID"]] %in% one[["OlinkID"]], ]
    ))
    shift <- unique(as.data.frame(normalised)[, c("OlinkID", "Adj_factor")])
    data.frame(feature_id = shift[["OlinkID"]], plate_id = rep(plate, nrow(shift)), shift = shift[["Adj_factor"]])
})
shifts <- do.call(rbind, c(list(data.frame(feature_id = character(), plate_id = character(), shift = numeric())), shifts))
shifts <- shifts[order(shifts[["feature_id"]], shifts[["plate_id"]], method = "radix"), ]
arrow::write_parquet(shifts, "${prefix}_shifts.parquet")

writeLines(c(
    '"${task.process}":',
    paste0("    R: ", getRversion()),
    paste0("    OlinkAnalyze: ", packageVersion("OlinkAnalyze")),
    paste0("    arrow: ", packageVersion("arrow"))
), "versions.yml")
