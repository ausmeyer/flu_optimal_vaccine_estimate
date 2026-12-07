#!/usr/bin/env Rscript

source("R/publication_spec.R")

if ("--restore" %in% commandArgs(trailingOnly = TRUE)) {
  paths <- names(publication_source_md5)
  if (!file.exists(publication_input_archive)) {
    stop("Missing publication input archive: ", publication_input_archive, call. = FALSE)
  }
  extracted <- utils::unzip(publication_input_archive, files = paths)
  if (length(extracted) != length(paths)) {
    stop("Incomplete publication input archive: ", publication_input_archive, call. = FALSE)
  }
}
check_publication_sources()
message("Verified publication inputs with ", publication_ilinet_date, " ILINet counts.")
