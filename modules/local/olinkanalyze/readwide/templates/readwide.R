#!/usr/bin/env Rscript
#
# Changes a wide vendor export (Target 48, Target 96, Flex, Focus) into the long
# format with OlinkAnalyze. Only the layout changes, no value is altered.
#

suppressPackageStartupMessages(library(OlinkAnalyze))
arrow::set_cpu_count(as.integer("${task.cpus}"))

file <- "${npx_file}"
long <- tryCatch(
    as.data.frame(read_npx(file, long_format = FALSE)),
    error = function(e) {
        message("ERROR: ", basename(file), " is a wide export that OlinkAnalyze cannot read: ", conditionMessage(e),
                "\\nExport the project in the long format, which contains the same values.")
        quit(status = 1)
    }
)
arrow::write_parquet(long, "${prefix}.parquet", compression = "zstd")

writeLines(c(
    '"${task.process}":',
    paste0("    R: ", getRversion()),
    paste0("    OlinkAnalyze: ", packageVersion("OlinkAnalyze")),
    paste0("    arrow: ", packageVersion("arrow"))
), "versions.yml")
