#' @title Batch Band-Overlap Validation Driver
#' @description Reads all GEM classification (or synthetic count) files from an
#'   input directory, and for each file writes the band-annotated linear scatter
#'   (Task 1) and the multiplet species-count density plots (Task 2: all
#'   multiplets, each symmetric band pair, and each individual band) to an
#'   output directory, along with a per-band multiplet count summary.
#' @details Depends on utils.R, viz_utils.R, and band_analysis.R. Edit the
#'   CONFIG block below (or pass input/output dirs as the first two Rscript
#'   arguments), then run. Nothing executes until run_band_analysis() is called
#'   at the bottom.
#' @author Amy Olex
#' @version 1.0

suppressPackageStartupMessages({
  library("dplyr")
  library("ggplot2")
  library("reshape2")
  library("gridExtra")
  library("grid")
  library("scales")
})

## ===========================================================================
## CONFIG  -- edit these, or pass input_dir / output_dir as Rscript args 1 & 2
## ===========================================================================
synthetic <- FALSE

code_dir   <- "R"                              # where the package .R files live
output_dir <- "/Users/alolex/Desktop/CCTR_Local_Waystation_noBackups/Harrell/MultipletR Manuscript/band_analysis_output_v2/"           # results are written here
file_pattern <- "*gem_classification.csv"  # regex to select input files
# Column / label mapping passed to prep_gem_counts().
# NOTE: the package example data uses host_col = "mm10", not "GRCm39".
graft_col   <- "GRCh38"      # human / graft read-count column
host_col    <- "mm10"      # mouse / host read-count column  (e.g. "mm10")

if(synthetic){
  input_dir <- "/Users/alolex/Desktop/CCTR_Local_Waystation_noBackups/Harrell/MultipletR Manuscript/synthetic_v3"
  call_col <- "truth"
  graft_label <- "human"      # value in call_col identifying graft
  host_label  <- "mouse"      # value in call_col identifying host   (e.g. "mm10")
  mult_label  <- "multiplet"   # value in call_col identifying multiplet
  suffix      <- "10X"         # -> AssignedSpecies_10X
  assigned_col <- "truth"
} else {
  input_dir  <- "/Users/alolex/Desktop/CCTR_Local_Waystation_noBackups/Harrell/MultipletR Manuscript/GEM_data/"                   # folder of GEM classification files
  call_col    <- "call"        # classification column
  graft_label <- "GRCh38"      # value in call_col identifying graft
  host_label  <- "mm10"      # value in call_col identifying host   (e.g. "mm10")
  mult_label  <- "Multiplet"   # value in call_col identifying multiplet
  suffix      <- "10X"         # -> AssignedSpecies_10X
  assigned_col <- paste0("AssignedSpecies_", suffix)
}




# File reading
read_sep    <- ","
read_header <- TRUE
read_rownames <- 1

# Band cut points (fractions of host/mouse reads)
band_cuts   <- c(.05, .10, .20, .30, .70, .80, .90, .95)

# Plot options
which_panels     <- c("all", "symmetric", "individual")  # Task 2 subsets
include_excluded <- FALSE   # include <5% / >95% bands in Task 2 panels
min_cells        <- 5      # skip a band's density if fewer multiplets than this
per_sample_subdir <- TRUE   # write each sample's plots into its own subfolder
plot_device <- "png"
plot_w      <- 7
plot_h      <- 5
plot_dpi    <- 300

# Allow Rscript overrides:  Rscript run_band_analysis.R <input_dir> <output_dir>
.args <- commandArgs(trailingOnly = TRUE)
if (length(.args) >= 1) input_dir  <- .args[[1]]
if (length(.args) >= 2) output_dir <- .args[[2]]

## ===========================================================================
## Source package functions
## ===========================================================================
source(file.path(code_dir, "utils.R"))
source(file.path(code_dir, "viz_utils.R"))
#source(file.path(code_dir, "band_analysis.R"))
# method_semilog_linear.R is not required for this analysis.


#' @title Sanitize a string for use in a file name
#' @param x A character vector.
#' @return A character vector safe for file names (non-alphanumerics collapsed
#'   to single underscores, "%" rendered as "pct", leading/trailing "_" removed).
safe_name <- function(x){
  x <- gsub("%", "pct", x)
  x <- gsub("[^A-Za-z0-9]+", "_", x)
  x <- gsub("^_|_$", "", x)
  x
}


#' @title Per-band multiplet count summary for one sample
#' @param gem_df A banded, prepped data frame.
#' @param sample_name Character label for the sample.
#' @param assigned_species_col Species-assignment column. Default "AssignedSpecies_10X".
#' @param multiplet_label Multiplet label. Default "Multiplet".
#' @return A long data frame with one row per band (percentBand and symBand),
#'   giving total cells and multiplet counts.
band_count_summary <- function(gem_df, sample_name,
                               assigned_species_col = paste0("AssignedSpecies_", suffix),
                               multiplet_label = "Multiplet"){
  is_mult <- !is.na(gem_df[[assigned_species_col]]) &
    gem_df[[assigned_species_col]] == multiplet_label
  
  out <- list()
  for (bc in c("percentBand", "symBand")) {
    if (!bc %in% names(gem_df) || all(is.na(gem_df[[bc]]))) next
    lv      <- levels(gem_df[[bc]])
    n_cells <- as.integer(table(factor(gem_df[[bc]], levels = lv)))
    n_mult  <- as.integer(table(factor(gem_df[[bc]][is_mult], levels = lv)))
    out[[bc]] <- data.frame(
      sample       = sample_name,
      band_type    = bc,
      band         = lv,
      n_cells      = n_cells,
      n_multiplets = n_mult,
      stringsAsFactors = FALSE
    )
  }
  do.call(rbind, out)
}


#' @title Run the batch band-overlap validation
#' @description Processes every matching file in \code{input_dir} and writes
#'   plots and summaries to \code{output_dir}. Returns the combined across-sample
#'   band count summary (invisibly) and also writes it to disk.
#' @param input_dir Folder containing GEM classification / synthetic count files.
#' @param output_dir Folder to write results into (created if needed).
#' @param file_pattern Regex selecting input files within \code{input_dir}.
#' @return (Invisibly) a data frame: the combined band count summary across all
#'   processed samples.
#' @export
run_band_analysis <- function(input_dir, output_dir, file_pattern, colormapping = NA){
  
  if (!dir.exists(input_dir)) stop(paste0("input_dir does not exist: ", input_dir))
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
  
  files <- list.files(input_dir, pattern = file_pattern, full.names = TRUE)
  if (length(files) == 0) {
    stop(paste0("No files matching '", file_pattern, "' found in ", input_dir))
  }
  message(paste("Found", length(files), "file(s) to process."))
  
  all_summaries <- list()
  
  for (f in files) {
    sample_name <- sub("\\.[^.]*$", "", basename(f))   # strip extension
    message(paste0("\n=== Processing: ", sample_name, " ==="))
    
    res <- tryCatch({
      
      # --- read + prep + band ------------------------------------------------
      raw <- read.delim(f, header = read_header, row.names = read_rownames,
                        sep = read_sep)
      gem_df <- prep_gem_counts(raw,
                                graft_col = graft_col, host_col = host_col,
                                call_col = call_col,
                                graft_label = graft_label, host_label = host_label,
                                multiplet_label = mult_label, suffix = suffix)
      gem_df <- assign_percent_bands(gem_df, cuts = band_cuts)
      
      # --- output location ---------------------------------------------------
      sdir <- if (per_sample_subdir) file.path(output_dir, safe_name(sample_name)) else output_dir
      dir.create(sdir, showWarnings = FALSE, recursive = TRUE)
      prefix <- safe_name(sample_name)
      
      # --- Task 1: linear scatter with band lines ----------------------------
      p_scatter <- linear_percent_scatter_bands(
        gem_df,
        cuts = band_cuts,
        color = assigned_col,
        colormapping = colormapping,
        title = paste0(sample_name, " - linear percent scatter (bands)"),
        Yaxislab = "Percent Mouse (Host)"
      )
      ggsave(file.path(sdir, paste0(prefix, "_linear_scatter_bands.", plot_device)),
             p_scatter, width = plot_w, height = plot_h, dpi = plot_dpi)
      
      # --- Task 2: multiplet density per band --------------------------------
      plots <- multiplet_band_density_panel(
        gem_df,
        which = which_panels,
        include_excluded = include_excluded,
        min_cells = min_cells,
        assigned_species_col = assigned_col,
        multiplet_label = mult_label,
        graft_col = graft_col, host_col = host_col
      )
      
      for (nm in names(plots)) {
        p <- plots[[nm]]
        if (is.null(p)) next
        fn <- file.path(sdir, paste0(prefix, "_density_", safe_name(nm), ".", plot_device))
        ggsave(fn, p, width = plot_w, height = plot_h, dpi = plot_dpi)
      }
      
      # --- per-sample band count summary -------------------------------------
      smry <- band_count_summary(gem_df, sample_name,
                                 assigned_species_col = assigned_col,
                                 multiplet_label = mult_label)
      write.csv(smry, file.path(sdir, paste0(prefix, "_band_counts.csv")),
                row.names = FALSE)
      
      message(paste0("  wrote scatter + ", length(plots),
                     " density plot(s) + band counts to ", sdir))
      smry
    },
    error = function(e){
      warning(paste0("SKIPPED '", sample_name, "': ", conditionMessage(e)))
      NULL
    })
    
    if (!is.null(res)) all_summaries[[sample_name]] <- res
  }
  
  # --- combined across-sample summary --------------------------------------
  combined <- if (length(all_summaries)) do.call(rbind, all_summaries) else NULL
  if (!is.null(combined)) {
    write.csv(combined, file.path(output_dir, "band_counts_all_samples.csv"),
              row.names = FALSE)
    message(paste0("\nCombined summary written to ",
                   file.path(output_dir, "band_counts_all_samples.csv")))
  } else {
    message("\nNo samples processed successfully.")
  }
  
  invisible(combined)
}


## ===========================================================================
## RUN
## ===========================================================================
#colormapping <- c("human" = alpha("royalblue", 0.5), "mouse" = alpha("forestgreen", 0.3), "multiplet" = alpha("gold", 1))
#run_band_analysis(input_dir, output_dir, file_pattern, colormapping)

run_band_analysis(input_dir, output_dir, file_pattern, colormapping = NA)

