#' @title Prepare GEM Counts for Analysis and Plotting
#' @description This function takes a data frame of read counts from a GEM Classification file and adds additional columns for analysis and plotting.
#' It allows for dynamic column names and classification labels, generalized for PDX (Graft vs Host).
#'
#' @param gem_df A data frame containing read counts.
#' @param graft_col Character. The name of the column containing Graft read counts. Default is "GRCh38".
#' @param host_col Character. The name of the column containing Host read counts. Default is "GRCm39".
#' @param call_col Character. The name of the column containing the classification call. Default is "call".
#' @param graft_label Character. The value in `call_col` that identifies a Graft cell. Default is "GRCh38".
#' @param host_label Character. The value in `call_col` that identifies a Host cell. Default is "GRCm39".
#' @param multiplet_label Character. The value in `call_col` that identifies a Multiplet. Default is "Multiplet".
#' @param suffix Character. The suffix to append to the "AssignedSpecies_" column name. Default is "10X".
#'
#' @return A data frame with the following additional columns:
#' \itemize{
#'   \item \code{GraftDiff}: Difference between graft and host read counts.
#'   \item \code{HostDiff}: Difference between host and graft read counts.
#'   \item \code{percentHost}: Proportion of reads that map to host.
#'   \item \code{totalReads}: Total number of reads (sum of graft and host counts).
#'   \item \code{totalReadsLog}: Logarithm of the total number of reads.
#'   \item \code{AssignedSpecies_<suffix>}: Normalized classification ("Graft", "Host", "Multiplet", or NA).
#' }
#' @examples
#' \dontrun{
#' # Example with default names
#' gem_df <- data.frame(barcode = c("bc1", "bc2"), GRCh38 = c(100, 10), GRCm39 = c(10, 200), call = c("GRCh38", "GRCm39"))
#' result <- prep_gem_counts(gem_df)
#'
#' # Example with custom names
#' gem_df_custom <- data.frame(barcode = c("bc1"), g_reads = c(100), h_reads = c(50), assign = c("Graft"))
#' result <- prep_gem_counts(gem_df_custom, graft_col="g_reads", host_col="h_reads", call_col="assign", graft_label="Graft")
#' }
#' @export
prep_gem_counts <- function(gem_df, 
                            graft_col = "GRCh38", 
                            host_col = "GRCm39", 
                            call_col = "call",
                            graft_label = "GRCh38", 
                            host_label = "GRCm39", 
                            multiplet_label = "Multiplet",
                            suffix = "10X"){
  
  # Ensure the specified columns exist in the dataframe
  required_cols <- c(graft_col, host_col, call_col)
  missing_cols <- required_cols[!required_cols %in% names(gem_df)]
  if (length(missing_cols) > 0) {
    stop(paste("The following required columns are missing from gem_df:", paste(missing_cols, collapse = ", ")))
  }
  
  # Extract vectors for calculation to make formula cleaner
  g_counts <- gem_df[[graft_col]]
  h_counts <- gem_df[[host_col]]
  calls <- gem_df[[call_col]]
  
  # Perform Calculations
  gem_df$GraftDiff <- g_counts - h_counts
  gem_df$HostDiff <- h_counts - g_counts
  
  # Calculate total reads
  gem_df$totalReads <- g_counts + h_counts
  
  # Calculate percentage (handle potential division by zero if totalReads is 0)
  gem_df$percentHost <- ifelse(gem_df$totalReads > 0, h_counts / gem_df$totalReads, 0)
  
  # Log transform (log(0) is -Inf, usually acceptable in R, or add pseudocount if needed)
  gem_df$totalReadsLog <- log(gem_df$totalReads)
  
  # Assign standardized species labels based on dynamic input values
  assign_col_name <- paste0("AssignedSpecies_", suffix)
  gem_df[[assign_col_name]] <- ifelse(calls == graft_label, "Graft",
                                      ifelse(calls == host_label, "Host",
                                             ifelse(calls == multiplet_label, "Multiplet", NA)))
  
  return(gem_df)
}





#' @title Calculate Classification Metrics
#' @description This function calculates precision, recall, F1-score, and other classification metrics for each class and macro values.
#'
#' @param df A data frame containing the data to be processed.
#' @param gold_standard_col A string specifying the name of the gold standard column.
#' @param test_col A string specifying the name of the test column.
#'
#' @return A list containing precision, recall, F1-score, accuracy, kappa, and macro metrics.
#' @examples
#' \dontrun{
#' df <- data.frame(AssignedSpecies1 = sample(c("Human", "Mouse", "Multiplet"), 100, replace = TRUE),
#'                  AssignedSpecies2 = sample(c("Human", "Mouse", "Multiplet"), 100, replace = TRUE))
#' metrics <- calculate_metrics(df, "AssignedSpecies1", "AssignedSpecies2")
#' print(metrics)
#' }
#' @author Microsoft Copilot prompted by Amy Olex
#' @date 2025-02-05
#' @version 1.0
#' @keywords classification, metrics, precision, recall, F1, accuracy, kappa
#' @export
calculate_metrics <- function(df, gold_standard_col, test_col) {
  # Extract the gold standard and test columns
  gold_standard <- df[[gold_standard_col]]
  test <- df[[test_col]]

  # Create a confusion matrix
  cm <- confusionMatrix(as.factor(test), as.factor(gold_standard))

  # Calculate metrics for each class
  class_metrics <- data.frame(
    Class = rownames(cm$byClass),
    Precision = cm$byClass[, "Pos Pred Value"],
    Recall = cm$byClass[, "Sensitivity"],
    F1 = cm$byClass[, "F1"]
  )

  # Calculate macro metrics
  macro_precision <- mean(class_metrics$Precision, na.rm = TRUE)
  macro_recall <- mean(class_metrics$Recall, na.rm = TRUE)
  macro_f1 <- mean(class_metrics$F1, na.rm = TRUE)
  accuracy <- cm$overall["Accuracy"]
  kappa <- cm$overall["Kappa"]

  # Return metrics as a list
  return(list(
    class_metrics = class_metrics,
    macro_precision = macro_precision,
    macro_recall = macro_recall,
    macro_f1 = macro_f1,
    accuracy = accuracy,
    kappa = kappa
  ))
}



#' @title Evaluate Classification
#' @description This function evaluates classification performance by calculating metrics for each test column against a gold standard column.
#'
#' @param df A data frame containing the data to be processed.
#' @param gold_standard_col A string specifying the name of the gold standard column.
#'
#' @return A data frame containing precision, recall, F1-score, accuracy, kappa, and macro metrics for each test column.
#' @examples
#' \dontrun{
#' df <- data.frame(AssignedSpecies1 = sample(c("Human", "Mouse", "Multiplet"), 100, replace = TRUE),
#'                  AssignedSpecies2 = sample(c("Human", "Mouse", "Multiplet"), 100, replace = TRUE),
#'                  AssignedSpecies3 = sample(c("Human", "Mouse", "Multiplet"), 100, replace = TRUE))
#' metrics_df <- evaluate_classification(df, "AssignedSpecies1")
#' print(metrics_df)
#' }
#' @author Microsoft Copilot prompted by Amy Olex
#' @date 2025-02-05
#' @version 1.0
#' @keywords classification, evaluation, metrics, precision, recall, F1, accuracy, kappa
#' @export
evaluate_classification <- function(df, gold_standard_col) {
  # Extract columns with "AssignedSpecies" as the first part of the name
  assigned_species_cols <- grep("^AssignedSpecies", names(df), value = TRUE)

  # Check if the gold standard column is in the extracted columns
  if (!(gold_standard_col %in% assigned_species_cols)) {
    stop("Specified gold standard column is not in the extracted 'AssignedSpecies' columns.")
  }

  # Initialize a list to store results
  results <- list()

  # Loop through the test columns
  for (test_col in assigned_species_cols) {
    if (test_col != gold_standard_col) {
      metrics <- calculate_metrics(df, gold_standard_col, test_col)
      metrics$test_col <- test_col
      results[[test_col]] <- metrics
    }
  }

  # Convert results to a dataframe
  results_df <- do.call(rbind, lapply(results, function(x) {
    data.frame(
      Test_Column = x$test_col,
      Class = x$class_metrics$Class,
      Precision = x$class_metrics$Precision,
      Recall = x$class_metrics$Recall,
      F1 = x$class_metrics$F1,
      Macro_Precision = x$macro_precision,
      Macro_Recall = x$macro_recall,
      Macro_F1 = x$macro_f1,
      Accuracy = x$accuracy,
      Kappa = x$kappa
    )
  }))

  return(results_df)
}






#' @title Intersect and Subset Classification Data
#' @description Finds the intersection of barcodes between two data frames based on their row names and subsets them to include only shared cells.
#' @param df1 First data frame (barcodes must be in row.names).
#' @param df2 Second data frame (barcodes must be in row.names).
#' @return A list containing the two subsetted data frames (named df1 and df2).
#' @examples
#' \dontrun{
#' # Ensure data is read with row.names, e.g., read.csv(..., row.names = 1)
#' data1 <- read.csv("xenocell_classification_sampleA.csv", row.names = 1)
#' data2 <- read.csv("other_classification_sampleA.csv", row.names = 1)
#' result <- intersect_and_subset(data1, data2)
#' data1_clean <- result$df1
#' data2_clean <- result$df2
#' }
#' @export
intersect_and_subset <- function(df1, df2) {
  
  # Find common barcodes using row names
  common_barcodes <- intersect(rownames(df1), rownames(df2))
  
  # Report the intersection size
  message(paste("Found", length(common_barcodes), "common barcodes between the two datasets."))
  
  if (length(common_barcodes) == 0) {
    warning("No common barcodes found. Returning empty data frames.")
  }
  
  # Subset both data frames to keep only common barcodes
  # We subset by the character vector of row names directly
  df1_subset <- df1[common_barcodes, , drop = FALSE]
  df2_subset <- df2[common_barcodes, , drop = FALSE]
  
  # Return a list containing both processed data frames
  return(list(df1 = df1_subset, df2 = df2_subset))
}









#' @title Load and Prepare a List of GEM / Synthetic Count Files
#' @description Reads a list of GEM classification files (or synthetic count
#'   files formatted the same way), runs \code{prep_gem_counts()} and
#'   \code{assign_percent_bands()} on each, and returns either a named list of
#'   per-sample data frames or a single combined data frame.
#' @param file_list Character vector of file paths.
#' @param sample_names Optional character vector of sample labels (same length
#'   as \code{file_list}). Default is NA, which uses the file basenames.
#' @param sep Field separator passed to \code{read.delim()}. Default ",".
#' @param header Logical, passed to \code{read.delim()}. Default TRUE.
#' @param row_names Column index for barcodes, passed as \code{row.names} to
#'   \code{read.delim()}. Default 1 (matches the package example data).
#' @param combine Logical. If TRUE, row-bind all samples into one data frame
#'   with a \code{sample} column; if FALSE (default), return a named list.
#' @param cuts Band cut points (fractions) passed to \code{assign_percent_bands()}.
#' @param ... Additional arguments passed to \code{prep_gem_counts()} (e.g.
#'   \code{graft_col}, \code{host_col}, \code{call_col}, \code{graft_label},
#'   \code{host_label}, \code{suffix}).
#' @return A named list of prepared, banded data frames, or a single combined
#'   data frame if \code{combine = TRUE}.
#' @details NOTE: pooling multiple samples into one data frame (combine = TRUE)
#'   mixes their RNA-content distributions. For the overlap validation, running
#'   the plots per sample (the default list) is usually what you want; the
#'   combined option is for an aggregate view only.
#' @examples
#' \dontrun{
#' files <- c("example_data/VCU-BC-043_StandardMouse_gem_classification.csv",
#'            "example_data/VCU-PC-081_4220_LowMouse_gem_classification.csv")
#' gem_list <- load_and_prep_gems(files, graft_col = "GRCh38", host_col = "mm10",
#'                                graft_label = "GRCh38", host_label = "mm10")
#' }
#' @export
load_and_prep_gems <- function(file_list,
                               sample_names = NA,
                               sep = ",",
                               header = TRUE,
                               row_names = 1,
                               combine = FALSE,
                               cuts = c(.05, .10, .20, .30, .70, .80, .90, .95),
                               ...){
  
  if (all(is.na(sample_names))) {
    sample_names <- basename(as.character(file_list))
  }
  if (length(sample_names) != length(file_list)) {
    stop("sample_names must be the same length as file_list.")
  }
  
  prepped <- Map(function(f, nm){
    raw <- read.delim(f, header = header, row.names = row_names, sep = sep)
    df  <- prep_gem_counts(raw, ...)
    df  <- assign_percent_bands(df, cuts = cuts)
    df$sample <- nm
    df
  }, file_list, sample_names)
  
  names(prepped) <- sample_names
  
  if (combine) {
    return(do.call(rbind, prepped))
  }
  return(prepped)
}


#' @title Assign Percent-Host (Percent-Mouse) Bands
#' @description Adds a \code{percentBand} column (individual bands) and a
#'   \code{symBand} column (symmetric band pairs) to a data frame already
#'   processed by \code{prep_gem_counts()}.
#' @param gem_df A data frame processed by \code{prep_gem_counts()} (must
#'   contain the \code{percent_col}).
#' @param percent_col Character. Column holding the host/mouse proportion
#'   (0-1 scale). Default "percentHost".
#' @param cuts Numeric vector of cut points as fractions (0-1), in increasing
#'   order. Default \code{c(.05, .10, .20, .30, .70, .80, .90, .95)}, yielding
#'   the bins used in the manuscript. Boundaries are left-closed, so a value
#'   exactly equal to a cut falls into the upper band.
#' @return \code{gem_df} with two added columns:
#'   \itemize{
#'     \item \code{percentBand}: ordered factor with levels
#'       "0-5","5-10","10-20","20-30","30-70","70-80","80-90","90-95","95-100".
#'     \item \code{symBand}: factor collapsing symmetric pairs
#'       ("excluded (<5% / >95%)", "5-10% / 90-95%", "10-20% / 80-90%",
#'        "20-30% / 70-80%", "30-70% (center/safe)").
#'   }
#' @details The default cuts assume the symmetric bin scheme from the paper. If
#'   you pass a different \code{cuts} vector the band labels are generated from
#'   it automatically, but the symmetric mapping is only defined for the default
#'   8-cut scheme; with custom cuts \code{symBand} is returned as NA with a
#'   warning.
#' @examples
#' \dontrun{
#' gem_df <- prep_gem_counts(raw, graft_col = "GRCh38", host_col = "mm10")
#' gem_df <- assign_percent_bands(gem_df)
#' table(gem_df$percentBand)
#' }
#' @export
assign_percent_bands <- function(gem_df,
                                 percent_col = "percentHost",
                                 cuts = c(.05, .10, .20, .30, .70, .80, .90, .95)){
  
  if (!percent_col %in% names(gem_df)) {
    stop(paste0("Column '", percent_col,
                "' not found. Run prep_gem_counts() first."))
  }
  if (is.unsorted(cuts) || any(cuts <= 0) || any(cuts >= 1)) {
    stop("cuts must be increasing fractions strictly between 0 and 1.")
  }
  
  p <- gem_df[[percent_col]]
  
  # Build individual-band labels from the cut points (as percentages).
  edges <- c(0, cuts, 1) * 100
  labs  <- paste0(edges[-length(edges)], "-", edges[-1])   # e.g. "0-5","5-10",...
  idx   <- findInterval(p, cuts)                            # 0..length(cuts)
  gem_df$percentBand <- factor(labs[idx + 1], levels = labs, ordered = TRUE)
  
  # Symmetric pairing (defined for the default 8-cut scheme only).
  default_cuts <- c(.05, .10, .20, .30, .70, .80, .90, .95)
  if (isTRUE(all.equal(cuts, default_cuts))) {
    sym_map <- c(
      "0-5"    = "excluded (<5% / >95%)",
      "95-100" = "excluded (<5% / >95%)",
      "5-10"   = "5-10% / 90-95%",
      "90-95"  = "5-10% / 90-95%",
      "10-20"  = "10-20% / 80-90%",
      "80-90"  = "10-20% / 80-90%",
      "20-30"  = "20-30% / 70-80%",
      "70-80"  = "20-30% / 70-80%",
      "30-70"  = "30-70% (center/safe)"
    )
    sym_levels <- c("excluded (<5% / >95%)", "5-10% / 90-95%",
                    "10-20% / 80-90%", "20-30% / 70-80%",
                    "30-70% (center/safe)")
    gem_df$symBand <- factor(sym_map[as.character(gem_df$percentBand)],
                             levels = sym_levels)
  } else {
    warning("Symmetric band mapping is only defined for the default cut scheme; symBand set to NA.")
    gem_df$symBand <- NA
  }
  
  return(gem_df)
}


#' @title Linear Percent Scatter with Band Boundary Lines
#' @description Draws the existing linear percent scatter plot and overlays
#'   horizontal band boundary lines at the given percent-host (percent-mouse)
#'   cut points. Cells are NOT recolored; the underlying point coloring from
#'   \code{linear_percent_scatter()} is preserved.
#' @param gem_df A data frame processed by \code{prep_gem_counts()}.
#' @param cuts Numeric vector of band cut points as fractions (0-1). Default
#'   \code{c(.05, .10, .20, .30, .70, .80, .90, .95)}.
#' @param exclusion_cuts Numeric vector of cut points to draw as the hard
#'   "indistinguishable from single-species" boundaries (styled distinctly).
#'   Default \code{c(.05, .95)}.
#' @param interior_col Color for interior band lines. Default "grey60".
#' @param exclusion_col Color for the exclusion boundary lines. Default "firebrick".
#' @param label_bands Logical. If TRUE (default), annotate each cut with its
#'   percentage on the right edge of the plot.
#' @param ... Additional arguments passed through to
#'   \code{linear_percent_scatter()} (e.g. \code{title}, \code{Yaxislab},
#'   \code{colormapping}, \code{umi_cutoff}). \code{species_cutoff} is forced to
#'   NA so it does not add competing horizontal lines.
#' @return A ggplot object.
#' @details Uses \code{size} for line widths to match the existing package
#'   plotting style/ggplot2 version.
#' @examples
#' \dontrun{
#' p <- linear_percent_scatter_bands(gem_df, Yaxislab = "Percent Mouse")
#' print(p)
#' }
#' @importFrom ggplot2 geom_hline annotate
#' @importFrom scales alpha
#' @export
linear_percent_scatter_bands <- function(gem_df,
                                         cuts = c(.05, .10, .20, .30, .70, .80, .90, .95),
                                         exclusion_cuts = c(.05, .95),
                                         interior_col = "grey60",
                                         exclusion_col = "firebrick",
                                         label_bands = TRUE,
                                         ...){
  
  dots <- list(...)
  dots$species_cutoff <- NA   # prevent the base function's own hlines
  
  p <- do.call(linear_percent_scatter, c(list(gem_df), dots))
  
  for (cc in cuts) {
    is_excl <- cc %in% exclusion_cuts
    p <- p + geom_hline(yintercept = cc,
                        linetype = if (is_excl) "solid" else "dashed",
                        color    = if (is_excl) exclusion_col else interior_col,
                        size     = if (is_excl) 0.8 else 0.5)
  }
  
  if (label_bands) {
    xr <- max(gem_df$totalReads, na.rm = TRUE)
    p <- p + annotate("text", x = xr, y = cuts,
                      label = paste0(round(cuts * 100), "%"),
                      hjust = 1, vjust = -0.3, size = 3, color = "grey30")
  }
  
  return(p)
}


#' @title Multiplet Species Density for a Band
#' @description Subsets multiplet-called cells to a single band (or a set of
#'   band labels, e.g. a symmetric pair) and draws the species read-count
#'   density plot via \code{species_density_plot()}. "all" uses every multiplet.
#' @param gem_df A data frame processed by \code{prep_gem_counts()} and
#'   \code{assign_percent_bands()}.
#' @param bands Either "all" (default) or one or more band labels found in
#'   \code{band_col} (a length > 1 vector selects a symmetric pair).
#' @param band_col Character. The band column to match \code{bands} against,
#'   "percentBand" (default) or "symBand".
#' @param multiplet_label Character. Label identifying multiplets in
#'   \code{assigned_species_col}. Default "Multiplet".
#' @param assigned_species_col Character. Default "AssignedSpecies_10X".
#' @param graft_col,host_col Species read-count columns. Defaults "GRCh38" / "GRCm39".
#' @param min_cells Integer. If fewer than this many multiplets fall in the
#'   band, the plot is skipped (returns NULL with a warning) to avoid
#'   degenerate densities. Default 20.
#' @param title Optional plot title. Default NULL derives it from \code{bands}.
#' @param ... Additional arguments passed to \code{species_density_plot()}.
#' @return A ggplot object, or NULL if the band is too small.
#' @examples
#' \dontrun{
#' multiplet_band_density(gem_df, bands = "all")
#' multiplet_band_density(gem_df, bands = c("5-10", "90-95"))                 # symmetric pair
#' multiplet_band_density(gem_df, bands = "5-10% / 90-95%", band_col = "symBand")
#' }
#' @export
multiplet_band_density <- function(gem_df,
                                   bands = "all",
                                   band_col = "percentBand",
                                   multiplet_label = "Multiplet",
                                   assigned_species_col = "AssignedSpecies_10X",
                                   graft_col = "GRCh38",
                                   host_col = "GRCm39",
                                   min_cells = 20,
                                   title = NULL,
                                   ...){
  
  if (!assigned_species_col %in% names(gem_df)) {
    stop(paste0("Column '", assigned_species_col, "' not found."))
  }
  
  mult <- gem_df[!is.na(gem_df[[assigned_species_col]]) &
                   gem_df[[assigned_species_col]] == multiplet_label, , drop = FALSE]
  
  if (identical(bands, "all")) {
    sub <- mult
    ttl <- if (is.null(title)) "All Multiplets" else title
  } else {
    if (!band_col %in% names(mult)) {
      stop(paste0("Column '", band_col,
                  "' not found. Run assign_percent_bands() first."))
    }
    sub <- mult[as.character(mult[[band_col]]) %in% as.character(bands), , drop = FALSE]
    ttl <- if (is.null(title)) paste(bands, collapse = " + ") else title
  }
  
  if (nrow(sub) < min_cells) {
    warning(paste0("Band '", ttl, "' has only ", nrow(sub),
                   " multiplets (< min_cells = ", min_cells, "); skipping."))
    return(NULL)
  }
  
  ttl <- paste0(ttl, " (N = ", nrow(sub), ")")
  
  species_density_plot(sub,
                       assigned_species     = multiplet_label,
                       assigned_species_col = assigned_species_col,
                       graft_col            = graft_col,
                       host_col             = host_col,
                       title                = ttl,
                       ...)
}
