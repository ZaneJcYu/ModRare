#### ModRare ####

# --- Internal Helper Functions ---

reorder_cols <- function(df) {
  if (!"idx" %in% names(df)) df$idx <- seq_len(nrow(df))
  df <- df[, c("idx", setdiff(names(df), "idx")), drop = FALSE]
  if ("mod" %in% names(df)) df <- df[, c(setdiff(names(df), "mod"), "mod"), drop = FALSE]
  df
}

infer_mod_list <- function(df) {
  cand <- setdiff(names(df), c("idx", "mod", "canonical"))
  cand[vapply(df[cand], is.numeric, logical(1))]
}

ensure_canonical <- function(df, mod_list = NULL) {
  if (!"canonical" %in% names(df)) {
    if (is.null(mod_list)) mod_list <- infer_mod_list(df)
    if (length(mod_list) == 0) {
      stop("canonical missing and no numeric modification columns found to compute it.")
    }
    df$canonical <- pmax(1 - rowSums(df[, mod_list, drop = FALSE], na.rm = TRUE), 0)
  }
  df
}

normalize_probs <- function(df) {
  keep_meta <- intersect(c("idx", "mod"), names(df))
  prob_cols <- setdiff(names(df), keep_meta)
  prob_cols <- prob_cols[vapply(df[prob_cols], is.numeric, logical(1))]
  if (length(prob_cols) == 0) return(df)

  rs <- rowSums(df[, prob_cols, drop = FALSE], na.rm = TRUE)
  rs[rs == 0] <- 1
  df[, prob_cols] <- df[, prob_cols, drop = FALSE] / rs
  df
}

extend_predictions <- function(pred_df, original_df) {
  # Ensure idx exists in the original data; if not, create it to match protocol logic
  if (!"idx" %in% names(original_df)) {
    original_df$idx <- seq_len(nrow(original_df))
  }

  # Merge using the unique index
  # We use all.x = TRUE to keep all predictions even if original_df was filtered
  extended_df <- merge(
    pred_df,
    original_df,
    by = "idx",
    all.x = TRUE,
    suffixes = c(".pred", ".raw")
  )

  # Reorder to put prediction results at the front for readability
  meta_cols <- c("idx", "pred", "pred_prob", "pred_source")
  other_cols <- setdiff(names(extended_df), meta_cols)

  extended_df[, c(meta_cols, other_cols)]
}

# --- Exported Functions ---

#' Fit beta distributions by subsampling
#'
#' Repeatedly subsamples x and fits a Beta(shape1, shape2) via MLE. Used to stabilize cutoff estimation.
#'
#' @param x Numeric vector in `[0,1]`.
#' @param size Subsample size per iteration.
#' @param sample_times Number of subsampling iterations.
#' @param eps Clamp away from 0/1 for numerical stability.
#' @return A data.frame with columns `alphas` and `betas`.
#' @importFrom fitdistrplus fitdist
#' @export
#' @examples
#' sb <- sample_beta(runif(1000), size=200, sample_times=20)
sample_beta <- function(x, size = 2000, sample_times = 100, eps = 1e-6) {
  if (!requireNamespace("fitdistrplus", quietly = TRUE)) {
    stop("Package 'fitdistrplus' is required. Install via install.packages('fitdistrplus').")
  }

  x <- x[is.finite(x)]
  if (length(x) < 10) stop("Not enough finite values in x to fit beta.")
  x <- pmin(pmax(x, eps), 1 - eps)

  size <- min(size, length(x))
  if (size < 10) stop("`size` too small after adjustment.")

  alphas <- numeric(sample_times)
  betas  <- numeric(sample_times)

  for (i in seq_len(sample_times)) {
    s <- sample(x, size = size, replace = FALSE)
    fit <- fitdistrplus::fitdist(s, "beta", method = "mle")
    alphas[i] <- as.numeric(fit$estimate[["shape1"]])
    betas[i]  <- as.numeric(fit$estimate[["shape2"]])
  }

  data.frame(alphas = alphas, betas = betas)
}

#' Compute beta-mean cutoff used by enrichment protocol
#'
#' Computes the mean of Beta(shape1, shape2) means across subsampling fits; used as a cutoff.
#'
#' @param x Numeric vector in `[0,1]`.
#' @param size Subsample size per iteration.
#' @param sample_times Number of subsampling iterations.
#' @param eps Clamp away from 0/1 for numerical stability.
#' @return A single numeric cutoff.
#' @export
#' @examples
#' cut <- beta_cutoff(runif(1000))
beta_cutoff <- function(x, size = 2000, sample_times = 100, eps = 1e-6) {
  sb <- sample_beta(x, size = size, sample_times = sample_times, eps = eps)
  means <- sb$alphas / (sb$alphas + sb$betas)
  mean(means, na.rm = TRUE)
}

#' Infer enrichment list until remaining probabilities are comparable
#'
#' Greedily selects dominant columns by mean probability until the top two means are within `ratio_stop`.
#'
#' @param df Data frame with probability columns.
#' @param mod_list Optional modification column names; inferred if NULL.
#' @param ratio_stop Stop when top1/top2 <= ratio_stop.
#' @param min_remaining Stop when this many probability columns remain.
#' @param eps_small Small epsilon to avoid division by zero.
#' @return Character vector of column names (canonical first if present).
#' @export
infer_enrich_list_until_comparable <- function(
    df,
    mod_list = NULL,
    ratio_stop = 2,        # stop if top1/top2 <= ratio_stop
    min_remaining = 2,     # stop if only this many prob columns left
    eps_small = 1e-12
) {
  if (is.null(mod_list)) mod_list <- infer_mod_list(df)

  prob_cols <- unique(c("canonical", mod_list))
  prob_cols <- prob_cols[prob_cols %in% names(df)]
  prob_cols <- prob_cols[vapply(prob_cols, function(nm) is.numeric(df[[nm]]), logical(1))]
  if (length(prob_cols) <= 1) return(intersect("canonical", prob_cols))

  enrich <- character(0)

  repeat {
    current <- setdiff(prob_cols, enrich)
    if (length(current) <= min_remaining) break

    means <- vapply(current, function(nm) mean(df[[nm]], na.rm = TRUE), numeric(1))
    ord <- order(means, decreasing = TRUE)
    current <- current[ord]
    means <- means[ord]

    if (length(current) < 2) break
    ratio <- (means[1] + eps_small) / (means[2] + eps_small)

    if (ratio <= ratio_stop) break
    enrich <- c(enrich, current[1])
  }

  # ensure canonical first if present
  if ("canonical" %in% prob_cols) enrich <- c("canonical", setdiff(enrich, "canonical"))
  enrich[!duplicated(enrich)]
}

#' Build an enrichment protocol from a reference data frame
#'
#' Learns sequential beta-mean cutoffs on a reference dataset and stores them as a protocol object.
#'
#' @param df_ref Reference data frame.
#' @param mod_list Optional modification columns; inferred if NULL.
#' @param enrich_list Optional enrichment column order; inferred if NULL.
#' @param sample_beta_size Subsample size used in beta fitting.
#' @param sample_beta_times Number of subsampling iterations per step.
#' @param ratio_stop Used when inferring enrich_list.
#' @param min_remaining Used when inferring enrich_list.
#' @param eps Clamp epsilon for beta fitting.
#' @param verbose Print progress.
#' @return A list protocol with fields `enrich_list` and `cutoffs`.
#' @export
build_enrichment_protocol <- function(
    df_ref,
    mod_list = NULL,
    enrich_list = NULL,
    sample_beta_size = 2000,
    sample_beta_times = 100,
    ratio_stop = 2,
    min_remaining = 2,
    eps = 1e-6,
    verbose = FALSE
) {
  stopifnot(is.data.frame(df_ref))

  df <- reorder_cols(df_ref)

  # infer/screen mod_list
  if (is.null(mod_list)) {
    mod_list_use <- infer_mod_list(df)
  } else {
    mod_list_use <- mod_list[mod_list %in% names(df)]
    mod_list_use <- mod_list_use[vapply(mod_list_use, function(nm) is.numeric(df[[nm]]), logical(1))]
  }

  df <- ensure_canonical(df, mod_list_use)
  df <- reorder_cols(df)

  # infer/screen enrich_list
  if (is.null(enrich_list)) {
    enrich_use <- infer_enrich_list_until_comparable(
      df, mod_list = mod_list_use, ratio_stop = ratio_stop, min_remaining = min_remaining
    )
  } else {
    enrich_use <- enrich_list[enrich_list %in% names(df)]
    enrich_use <- enrich_use[vapply(enrich_use, function(nm) is.numeric(df[[nm]]), logical(1))]
  }

  if (verbose) message("Protocol enrich_list: ", paste(enrich_use, collapse = ", "))

  # sequentially fit cutoffs and "advance" df as the protocol would
  work <- df
  cutoffs <- numeric(0)

  for (col_name in enrich_use) {
    if (!col_name %in% names(work)) next

    cutoff <- beta_cutoff(
      work[[col_name]],
      size = sample_beta_size,
      sample_times = sample_beta_times,
      eps = eps
    )
    cutoffs[col_name] <- cutoff

    if (verbose) message(sprintf("Fit step %-10s cutoff=%.6f (rows=%d)", col_name, cutoff, nrow(work)))

    # peel off confident (> cutoff), keep the rest for next step
    confident <- work[[col_name]] > cutoff
    work <- work[!confident, , drop = FALSE]

    # drop that column & renormalize remaining probs
    work[[col_name]] <- NULL
    work <- normalize_probs(work)
    work <- reorder_cols(work)

    if (nrow(work) == 0) break
  }

  protocol <- list(
    version = 1L,
    created_at = as.character(Sys.time()),
    enrich_list = names(cutoffs),  # actual applied steps
    cutoffs = cutoffs,            # named numeric vector
    ratio_stop = ratio_stop,
    min_remaining = min_remaining,
    eps = eps,
    note = "Apply: peel rows with pr > cutoff per step; residual rows labeled by argmax."
  )

  protocol
}

#' Apply an enrichment protocol and return per-row predictions
#'
#' Applies each cutoff step to peel confident rows, then assigns residual rows by argmax over remaining probabilities.
#'
#' @param df Data frame to predict.
#' @param protocol Protocol object from build_enrichment_protocol().
#' @param mod_list Optional modification columns for canonical construction; inferred if NULL.
#' @param label_map Optional named character vector mapping column names to user-friendly labels.
#' @param return_residual If TRUE, returns list(pred=..., residual_df=...).
#' @param verbose Print progress.
#' @return A data.frame of predictions (or list if return_residual=TRUE).
#' @export
apply_enrichment_protocol <- function(
    df,
    protocol,
    mod_list = NULL,
    label_map = NULL,          # named: c("a"="m6A", "17596"="inosine", ...)
    return_residual = FALSE,
    verbose = FALSE
) {
  stopifnot(is.data.frame(df))
  stopifnot(is.list(protocol), !is.null(protocol$enrich_list), !is.null(protocol$cutoffs))

  map_label <- function(x) {
    if (is.null(label_map)) return(x)
    if (!is.null(names(label_map)) && x %in% names(label_map)) unname(label_map[[x]]) else x
  }

  df0 <- reorder_cols(df)

  # infer/screen mod_list for canonical construction if needed
  if (is.null(mod_list)) {
    mod_list_use <- infer_mod_list(df0)
  } else {
    mod_list_use <- mod_list[mod_list %in% names(df0)]
    mod_list_use <- mod_list_use[vapply(mod_list_use, function(nm) is.numeric(df0[[nm]]), logical(1))]
  }

  df0 <- ensure_canonical(df0, mod_list_use)
  df0 <- reorder_cols(df0)

  all_idx <- df0$idx

  pred <- rep(NA_character_, length(all_idx))
  pred_prob <- rep(NA_real_, length(all_idx))
  pred_source <- rep(NA_character_, length(all_idx))

  work <- df0

  # ---- sequential peel-off ----
  for (col_name in protocol$enrich_list) {
    if (!col_name %in% names(work)) {
      if (verbose) message("Skip step (missing col): ", col_name)
      next
    }
    cutoff <- protocol$cutoffs[[col_name]]
    if (is.na(cutoff)) next

    confident <- work[[col_name]] > cutoff  # peeled out => label = col_name
    n_conf <- sum(confident, na.rm = TRUE)

    if (n_conf > 0) {
      idx_conf <- work$idx[confident]
      pos <- match(idx_conf, all_idx)

      # fill only if still NA
      to_fill <- !is.na(pos) & is.na(pred[pos])
      pos <- pos[to_fill]

      pred[pos] <- map_label(col_name)
      pred_prob[pos] <- work[[col_name]][confident][to_fill]
      pred_source[pos] <- paste0("peeled_", col_name)
    }

    if (verbose) {
      message(sprintf("Apply %-10s cutoff=%.6f | peeled=%d | remain=%d",
                      col_name, cutoff, n_conf, sum(!confident, na.rm = TRUE)))
    }

    # keep not-confident rows
    work <- work[!confident, , drop = FALSE]

    # drop column and renormalize
    work[[col_name]] <- NULL
    work <- normalize_probs(work)
    work <- reorder_cols(work)

    if (nrow(work) == 0) break
  }

  # ---- residual argmax for remaining rows ----
  if (nrow(work) > 0) {
    keep_meta <- intersect(c("idx", "mod"), names(work))
    prob_cols <- setdiff(names(work), keep_meta)
    prob_cols <- prob_cols[vapply(work[prob_cols], is.numeric, logical(1))]

    if (length(prob_cols) > 0) {
      mat <- as.matrix(work[, prob_cols, drop = FALSE])
      mat[!is.finite(mat)] <- -Inf

      mi <- max.col(mat, ties.method = "first")
      chosen_col <- prob_cols[mi]
      chosen_pr <- mat[cbind(seq_len(nrow(mat)), mi)]

      pos <- match(work$idx, all_idx)
      to_fill <- !is.na(pos) & is.na(pred[pos])
      pos <- pos[to_fill]

      pred[pos] <- map_label(chosen_col[to_fill])
      pred_prob[pos] <- chosen_pr[to_fill]
      pred_source[pos] <- "residual_argmax"
    }
  }

  out <- data.frame(
    idx = all_idx,
    pred = pred,
    pred_prob = pred_prob,
    pred_source = pred_source,
    stringsAsFactors = FALSE
  )

  # keep true_mod if present (constructed df)
  if ("mod" %in% names(df0)) out$true_mod <- df0$mod

  if (return_residual) return(list(pred = out, residual_df = work))
  out
}

#' Plot bimodal distributions with threshold
#'
#' Visualizes two distributions as overlaid histograms with a threshold line.
#'
#' @param x1 Vector 1 (typically background, shown in red)
#' @param x2 Vector 2 (typically signal, shown in grey)
#' @param thresh Calculated threshold value to display
#' @param title Optional title for the plot
#' @return No return value, called for side effects.
#' @importFrom graphics hist abline text
#' @importFrom grDevices adjustcolor
#' @export
plot_threshold_diagnostic <- function(x1, x2, thresh, title = "Bimodal Threshold Selection") {
  # Calculate histograms without plotting to get range/max density
  h1 <- hist(x1, breaks = 30, plot = FALSE)
  h2 <- hist(x2, breaks = 30, plot = FALSE)

  # Set up plot limits
  x_lims <- range(c(x1, x2), na.rm = TRUE)
  # Ensure the density y-axis accommodates both distributions
  d1_max <- max(stats::density(x1)$y)
  d2_max <- max(stats::density(x2)$y)
  y_max <- max(d1_max, d2_max) * 1.1

  # Plot first histogram
  plot(h1,
       col = adjustcolor("firebrick1", alpha.f = 0.5),
       border = "firebrick4",
       xlim = x_lims,
       ylim = c(0, y_max),
       main = title,
       xlab = "Value",
       ylab = "Density",
       freq = FALSE)

  # Overlay second histogram
  plot(h2,
       col = adjustcolor("grey70", alpha.f = 0.5),
       border = "grey30",
       add = TRUE,
       freq = FALSE)

  # Add threshold line and label
  abline(v = thresh, col = "royalblue", lwd = 3, lty = 2)

  # Add a background box for the label to make it readable
  legend_text <- paste("Threshold:", round(thresh, 4))
  text(thresh, y_max * 0.95, labels = legend_text,
       pos = 4, col = "royalblue", font = 2)
}

#' Run the Enrichment Pipeline
#'
#' @param input_df Input dataframe
#' @param sample_beta_size Subsample size per iteration
#' @param sample_beta_times Number of subsampling iterations
#' @param threshold_method Method to find threshold ('fpr' or 'bimodal')
#' @param fpr False positive rate
#' @return A list of thresholds
#' @importFrom stats quantile
#' @export
run_pipeline <- function(input_df, sample_beta_size = 200, sample_beta_times = 50, threshold_method = "fpr", fpr = 0.05) {

  # Validate threshold method
  if (!threshold_method %in% c("fpr", "bimodal")) {
    stop("Invalid threshold_method. Please choose either 'fpr' or 'bimodal'.")
  }

  message("Building enrichment protocol...")
  enrichment_protocol <- build_enrichment_protocol(input_df,
                                                   sample_beta_size = sample_beta_size,
                                                   sample_beta_times = sample_beta_times)

  message("Applying enrichment protocol...")
  results <- apply_enrichment_protocol(input_df, enrichment_protocol, verbose = TRUE)

  message("Extending predictions...")
  extended_results <- extend_predictions(results, input_df)

  # Automatically identify all unique predicted labels in the dataset
  predicted_labels <- unique(extended_results$pred)
  message(sprintf("Found %d unique prediction labels: %s",
              length(predicted_labels),
              paste(predicted_labels, collapse = ", ")))

  # Initialize a list to store the thresholds
  thresholds <- list()

  # Loop through each recognized label to calculate thresholds and plot
  for (label in predicted_labels) {
    # Skip NA labels if any exist
    if (is.na(label)) next

    # Check if a column matching the label name exists in the dataframe
    if (label %in% colnames(extended_results)) {
      message(sprintf("\n--- Processing label: %s ---", label))

      # Extract matched and unmatched subsets for the current label
      matched_df <- extended_results[extended_results$pred == label, ]
      unmatched_df <- extended_results[extended_results$pred != label, ]

      # Dynamically extract the specific score column for this label
      scores_matched <- matched_df[[label]]
      scores_unmatched <- unmatched_df[[label]]

      # Calculate threshold based on user-selected method
      if (threshold_method == "fpr") {
        # Calculate the threshold that allows 'fpr' proportion of false positives.
        # This assumes that a HIGHER score indicates a match.
        # For an FPR of 0.05, we find the 95th percentile of the unmatched scores.
        current_threshold <- quantile(scores_unmatched, probs = 1 - fpr, na.rm = TRUE)
        # Remove names from the quantile output for cleaner printing
        names(current_threshold) <- NULL
      } else if (threshold_method == "bimodal") {
        current_threshold <- find_bimodal_threshold(scores_unmatched, scores_matched)
      }

      thresholds[[label]] <- current_threshold

      # Print and plot
      message(sprintf("Calculated Threshold for '%s' (Method: %s): %f", label, threshold_method, current_threshold))
      plot_threshold_diagnostic(scores_unmatched, scores_matched, current_threshold)

    } else {
      warning(sprintf("Score column for label '%s' not found in extended_results. Skipping.", label))
    }
  }

  message("Pipeline complete!")
  return(thresholds)
}

#' Find Bimodal Threshold
#'
#' Computes the intersection of two density estimates or their midpoint.
#'
#' @param x1 First numeric vector
#' @param x2 Second numeric vector
#' @param method Character string, either "intersect" or "midpoint"
#' @return A numeric threshold
#' @export
find_bimodal_threshold <- function(x1, x2, method = "intersect") {
  # Filter for finite values
  x1 <- x1[is.finite(x1)]
  x2 <- x2[is.finite(x2)]

  if (length(x1) == 0 || length(x2) == 0) {
    stop("Input vectors must contain finite numeric values.")
  }

  if (method == "midpoint") {
    return((mean(x1) + mean(x2)) / 2)
  }

  # 1. Estimate densities on a shared range for direct comparison
  all_range <- range(c(x1, x2), na.rm = TRUE)
  d1 <- stats::density(x1, from = all_range[1], to = all_range[2], n = 1024)
  d2 <- stats::density(x2, from = all_range[1], to = all_range[2], n = 1024)

  # 2. Find the intersection point
  # diff_dens > 0 means d1 is higher; diff_dens < 0 means d2 is higher
  diff_dens <- d1$y - d2$y

  # Identify indices where the sign changes
  sign_changes <- which(diff(sign(diff_dens)) != 0)

  if (length(sign_changes) == 0) {
    warning("No intersection found between densities. Falling back to midpoint.")
    return((mean(x1) + mean(x2)) / 2)
  }

  # 3. Select the best intersection
  # We look for an intersection that lies between the two means
  m1 <- mean(x1)
  m2 <- mean(x2)
  mid <- (m1 + m2) / 2

  # Pick the intersection index closest to the midpoint of the means
  best_idx <- sign_changes[which.min(abs(d1$x[sign_changes] - mid))]
  threshold <- d1$x[best_idx]

  return(threshold)
}


#' Read modkit TSV probabilities into a wide data frame
#'
#' Reads a modkit per-read TSV and reshapes it into a wide data frame with one column per mod_code plus `canonical`.
#'
#' @param path Path to a modkit TSV.
#' @param select Character vector of columns to read; defaults to c('mod_code','mod_qual').
#' @param label Optional label to attach as `mod` (useful for ONT-standard reference data).
#' @return A data.frame with probability columns and `canonical`, plus optional `mod`.
#' @importFrom data.table fread
#' @export
#' @examples
#' # create a tiny modkit-like TSV and read it
#' tmp <- tempfile(fileext = ".tsv")
#' x <- data.frame(
#'   mod_code = c("a", "17596", "69426", "a", "17596", "69426"),
#'   mod_qual = c(0.10, 0.05, 0.02, 0.20, 0.01, 0.03),
#'   stringsAsFactors = FALSE
#' )
#' data.table::fwrite(x, tmp, sep = "\t")
#' df <- read_tsv(tmp, label = "sampleA")
#' head(df)

read_tsv <- function(path,
                             select = c("mod_code", "mod_qual"),
                             label = NULL) {
  if (!requireNamespace("data.table", quietly = TRUE)) {
    stop("Please install data.table: install.packages('data.table')")
  }

  dt <- data.table::fread(
    file = path,
    sep = "\t",
    select = select,        # only read needed cols -> faster + less RAM
    showProgress = FALSE
  )

  # basic checks
  if (!all(c("mod_code", "mod_qual") %in% names(dt))) {
    stop("Missing required columns: `mod_code`, `mod_qual`.")
  }

  # unique mod codes
  mod_codes <- unique(dt$mod_code)
  K <- length(mod_codes)

  prs <- dt$mod_qual
  if (length(prs) %% K != 0) {
    stop(sprintf(
      "Length of mod_qual (%d) not divisible by #unique mod_code (%d).",
      length(prs), K
    ))
  }

  n <- length(prs) / K
  mat <- matrix(prs, ncol = K, byrow = TRUE)

  df_ <- as.data.frame(mat)
  colnames(df_) <- as.character(mod_codes)

  df_$canonical <- pmax(1 - rowSums(df_), 0)

  # If the label is given, the data is the ONT standard data
  # If the label is not given, the data is the biological data
  if (!is.null(label)) df_$mod <- label
  df_
}
