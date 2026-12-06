suppressPackageStartupMessages({
  library(data.table)
  library(jsonlite)
})

# The analysis root is taken from the environment variable WBIT_ANALYSIS_ROOT
# when it is set; otherwise the default path below is used.
analysis_root <- function() {
  root <- Sys.getenv("WBIT_ANALYSIS_ROOT", unset = "")
  if (!nzchar(root)) root <- "<analysis root>"
  normalizePath(root, winslash = "/", mustWork = TRUE)
}

input_root <- function() {
  normalizePath("<data root>", winslash = "/", mustWork = TRUE)
}

load_config <- function() {
  fromJSON(file.path(analysis_root(), "config", "analysis_config.json"),
           simplifyVector = FALSE)
}

ensure_dirs <- function(...) {
  paths <- unlist(list(...), use.names = FALSE)
  for (p in paths) {
    if (!dir.exists(p)) dir.create(p, recursive = TRUE, showWarnings = FALSE)
  }
  invisible(paths)
}

timestamp_utc <- function() {
  format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
}

log_line <- function(..., log_file = NULL) {
  msg <- paste0("[", timestamp_utc(), "] ", paste(..., collapse = ""))
  cat(msg, "\n")
  flush.console()
  if (!is.null(log_file)) cat(msg, "\n", file = log_file, append = TRUE)
  invisible(msg)
}

panel_dictionary <- function(cfg, panel) {
  analytes <- unlist(cfg$panels[[panel]]$analytes, use.names = FALSE)
  data.table(
    panel = panel,
    analyte_id = sprintf("a%02d", seq_along(analytes)),
    analyte = analytes,
    panel_order = seq_along(analytes)
  )
}

normalise_location <- function(x, site) {
  x <- trimws(as.character(x))
  x[is.na(x) | x == ""] <- "Unknown"
  if (site == "Ilsan") {
    fifelse(x == "외래", "Outpatient",
            fifelse(x == "Unknown", "Unknown", "Inpatient"))
  } else {
    fifelse(x == "입원", "Inpatient",
            fifelse(x == "외래", "Outpatient", "Unknown"))
  }
}

as_utc_posix <- function(x) {
  if (inherits(x, "Date")) return(as.POSIXct(x, tz = "UTC"))
  as.POSIXct(x, tz = "UTC")
}

sql_string <- function(x) {
  paste0("'", gsub("'", "''", x, fixed = TRUE), "'")
}

parse_site_panel_args <- function(cfg, args = commandArgs(trailingOnly = TRUE)) {
  valid_sites <- names(cfg$sites)
  valid_panels <- names(cfg$panels)
  if (length(args) == 0L) {
    return(CJ(site = valid_sites, panel = valid_panels, unique = TRUE))
  }
  if (length(args) != 2L || !args[1] %in% valid_sites || !args[2] %in% valid_panels) {
    stop("Usage: Rscript script.R [Ilsan|Samsung] [CBC|LFT|TFT]")
  }
  data.table(site = args[1], panel = args[2])
}

