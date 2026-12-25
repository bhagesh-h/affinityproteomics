#!/usr/bin/env Rscript
#
# Shift of every assay that makes a dataset comparable with the reference.
#   same product:       olink_normalization() of the vendor package with bridge samples
#   different products: the assays are matched with the tables of the vendor package. The shift
#                       is the median difference of the bridge samples, as in its median centring
#

suppressPackageStartupMessages(library(OlinkAnalyze))
arrow::set_cpu_count(as.integer("${task.cpus}"))

plan <- read.delim("${plan}", colClasses = "character")
bridges <- read.delim("${bridges}", colClasses = "character")
columns <- c("dataset", "sample_id", "feature_id", "uniprot", "assay", "panel", "block", "value", "use", "normalization")
data <- do.call(rbind, lapply(strsplit("${npx}", " ")[[1]], function(path) as.data.frame(arrow::read_parquet(path, col_select = dplyr::all_of(columns)))))
data <- data[data[["use"]], ]

vendor_table <- function(first, second) {
    group <- function(product) if (product %in% c("explore384", "explore1536", "explore3072")) "E3072" else c(explore_ht = "HT", reveal = "Reveal")[[product]]
    kinds <- c(group(first), group(second))
    name <- if (setequal(kinds, c("HT", "E3072"))) "eHT_e3072_mapping" else if (setequal(kinds, c("Reveal", "E3072"))) "reveal_e3072_mapping" else "reveal_eht_mapping"
    table <- as.data.frame(getFromNamespace(name, "OlinkAnalyze"))
    unique(data.frame(reference_feature_id = table[[paste0("OlinkID_", kinds[1])]], feature_id = table[[paste0("OlinkID_", kinds[2])]]))
}
as_olink <- function(rows, ids, project) {
    rows <- rows[rows[["sample_id"]] %in% names(ids), ]
    dplyr::tibble(
        SampleID = unname(ids[rows[["sample_id"]]]), PlateID = project, OlinkID = rows[["feature_id"]], UniProt = rows[["uniprot"]],
        Assay = rows[["assay"]], Panel = rows[["panel"]], NPX = rows[["value"]], Normalization = "Plate control",
        SampleQC = "PASS", AssayQC = "PASS", DataAnalysisRefID = "NA",
        # olink_normalization() stops with an error if there is no column that it does not know
        source_table = project
    )
}

products <- jsonlite::fromJSON('${products}')
products <- setNames(products[["product"]], products[["id"]])
result <- lapply(which(plan[["connected"]] == "yes"), function(i) {
    name <- plan[["dataset"]][i]
    reference <- plan[["reference"]][i]
    pairs <- bridges[bridges[["dataset"]] == name, ]
    label <- paste0("bridge", seq_len(nrow(pairs)))
    first <- as_olink(data[data[["dataset"]] == reference, ], setNames(label, pairs[["sample_id_reference"]]), "reference")
    second <- as_olink(data[data[["dataset"]] == name, ], setNames(label, pairs[["sample_id"]]), "other")
    if (plan[["kind"]][i] == "same product") {
        shared <- intersect(first[["OlinkID"]], second[["OlinkID"]])
        joined <- suppressMessages(suppressWarnings(olink_normalization(
            df1 = first[first[["OlinkID"]] %in% shared, ], df2 = second[second[["OlinkID"]] %in% shared, ],
            overlapping_samples_df1 = label, df1_project_nr = "reference", df2_project_nr = "other", reference_project = "reference"
        )))
        joined <- as.data.frame(joined)
        shift <- unique(joined[joined[["Project"]] == "other", c("OlinkID", "Adj_factor")])
        return(data.frame(dataset = name, feature_id = shift[["OlinkID"]], reference_feature_id = shift[["OlinkID"]], shift = shift[["Adj_factor"]], method = "bridge normalisation"))
    }
    map <- vendor_table(products[[reference]], products[[name]])
    map <- map[map[["reference_feature_id"]] %in% first[["OlinkID"]] & map[["feature_id"]] %in% second[["OlinkID"]], ]
    wide <- function(x) tapply(x[["NPX"]], list(x[["OlinkID"]], factor(x[["SampleID"]], label)), mean)
    difference <- wide(first)[map[["reference_feature_id"]], , drop = FALSE] - wide(second)[map[["feature_id"]], , drop = FALSE]
    data.frame(dataset = name, map[, c("feature_id", "reference_feature_id")], shift = apply(difference, 1, median, na.rm = TRUE), method = "median centring", row.names = NULL)
})
empty <- data.frame(dataset = character(), feature_id = character(), reference_feature_id = character(), shift = numeric(), method = character())
result <- do.call(rbind, c(list(empty), result))
result <- result[order(result[["dataset"]], result[["feature_id"]], result[["reference_feature_id"]], method = "radix"), ]
arrow::write_parquet(result[!is.na(result[["shift"]]), ], "${prefix}_bridge_shifts.parquet")

writeLines(c(
    '"${task.process}":',
    paste0("    R: ", getRversion()),
    paste0("    OlinkAnalyze: ", packageVersion("OlinkAnalyze")),
    paste0("    arrow: ", packageVersion("arrow"))
), "versions.yml")
