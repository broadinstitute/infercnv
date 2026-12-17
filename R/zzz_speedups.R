# Faster versions of inferCNV internals, ported from broadinstitute/infercnv
# PR #713 (Elliot Xie, "Speed up run() with HMM = TRUE"; written with AutoZyme)
# onto allele_integration.
#
# Each function below replaces the function of the same name defined earlier
# in the package (this file is collated last). The earlier definitions are
# kept and are still used as fallbacks: for sparse (dgCMatrix) matrices, which
# this branch keeps sparse until reference subtraction; for matrices with NA;
# and for plot = TRUE. C++ kernels are in src/infercnv.cpp.
#
# Not taken from the PR, because they change results or behaviour:
#   - the shortened rjags sampler (3 chains, 20 iterations); this branch runs
#     its own native Gibbs sampler by default (run_gibb_sampling is unchanged);
#   - skipping the ward.D2 ordering of cells within groups when
#     partition_method = "none";
#   - removing the gc() calls in run().
# Adapted to this branch: the h-spike sd fit keeps the whole-cell 'resample'
# model, and the Viterbi decoder returns which.max(delta) (the neutral state
# for both i3 and i6) when a segment has a single gene.

.upstream_smooth_by_chromosome           <- smooth_by_chromosome
.upstream_smooth_window                  <- .smooth_window
.upstream_normalize_counts_by_seq_depth  <- normalize_counts_by_seq_depth
.upstream_log2xplus1                     <- log2xplus1
.upstream_center_cell_expr               <- center_cell_expr_across_chromosome
.upstream_require_above_min_cells_ref    <- require_above_min_cells_ref
.upstream_subtract_ref_expr_from_obs     <- subtract_ref_expr_from_obs
.upstream_get_hspike_trend_fit           <- get_hspike_cnv_mean_sd_trend_by_num_cells_fit
.upstream_hspike_sd_at                   <- .hspike_sd_at

.LN2     <- log(2)
.INV_LN2 <- 1 / log(2)

.as_dense <- function(x) if (is.matrix(x)) x else as.matrix(x)

# TRUE for a dense, NA-free double/integer matrix: the input the C++ kernels take.
.dense_ok <- function(x) is.matrix(x) && is.numeric(x) && !anyNA(x)

# ---------------------------------------------------------------------------
# Smoothing
# ---------------------------------------------------------------------------

.smooth_edge_W_cache <- new.env(parent = emptyenv())

.build_smooth_edge_W <- function(window_length) {
    key <- as.character(window_length)
    cached <- .smooth_edge_W_cache[[key]]
    if (!is.null(cached)) return(cached)
    tail_length <- (window_length - 1L) / 2
    numer_c <- c(seq_len(tail_length), tail_length + 1L, seq.int(tail_length, 1L))
    denom_c <- ((window_length - 1L) / 2)^2 + window_length
    W_left  <- matrix(0, tail_length, 2L * tail_length)
    W_right <- matrix(0, tail_length, 2L * tail_length)
    for (k in seq_len(tail_length)) {
        d_left  <- k - 1L
        d_right <- tail_length
        r_left  <- tail_length - d_left
        den <- denom_c - (r_left * (r_left + 1L)) / 2
        nr  <- numer_c[(tail_length + 1L - d_left):(tail_length + 1L + d_right)]
        W_left[k, seq_len(k + d_right)] <- nr / den
        cols <- (2L * tail_length - (k + d_right) + 1L):(2L * tail_length)
        W_right[k, cols] <- rev(nr) / den
    }
    res <- list(W_left  = methods::as(W_left,  "sparseMatrix"),
                W_right = methods::as(W_right, "sparseMatrix"))
    .smooth_edge_W_cache[[key]] <- res
    res
}

.smooth_window <- function(data, window_length) {
    if (window_length < 2) {
        flog.warn("window length < 2, returning original unmodified data")
        return(data)
    }
    if (anyNA(data) || window_length %% 2 != 1) {
        return(.upstream_smooth_window(data, window_length))
    }
    data <- .as_dense(data)

    obs_count   <- nrow(data)
    tail_length <- (window_length - 1L) / 2

    if (window_length == 101L && obs_count > window_length) {
        result <- fast_smooth_window_cpp(data, window_length)
        dimnames(result) <- dimnames(data)
        return(result)
    }

    if (obs_count >= window_length) {
        w  <- tail_length + 1L
        w2 <- (w - 1L) %/% 2L
        pad <- 2L * w2 + 2L
        cc <- matrix(0, obs_count + pad, ncol(data))
        cc[(pad + 1L):(obs_count + pad), ] <-
            matrixStats::colCumsums(matrixStats::colCumsums(data))
        result <- matrix(NA_real_, obs_count, ncol(data))
        out_rows <- (2L * w2 + 1L):(obs_count - 2L * w2)
        result[out_rows, ] <- (
              cc[out_rows + 2L * w2 + pad,      , drop = FALSE]
            - 2 * cc[out_rows - 1L + pad,       , drop = FALSE]
            + cc[out_rows - 2L * w2 - 2L + pad, , drop = FALSE]
        ) / (w * w)
        dimnames(result) <- dimnames(data)
    } else {
        result <- data
    }

    if (obs_count > window_length) {
        cache <- .build_smooth_edge_W(window_length)
        block_cols <- 2L * tail_length
        result[seq_len(tail_length), ] <- as.matrix(
            cache$W_left %*% data[seq_len(block_cols), , drop = FALSE])
        right_block <- as.matrix(cache$W_right %*%
            data[(obs_count - block_cols + 1L):obs_count, , drop = FALSE])
        result[(obs_count - tail_length + 1L):obs_count, ] <-
            right_block[seq.int(tail_length, 1L), , drop = FALSE]
    } else {
        numerator_counts_vector <- c(seq_len(tail_length), tail_length + 1L,
                                     seq.int(tail_length, 1L))
        iteration_range <- ceiling(obs_count / 2)
        denom_c <- ((window_length - 1L) / 2)^2 + window_length
        W_left  <- matrix(0, iteration_range, obs_count)
        W_right <- matrix(0, iteration_range, obs_count)
        for (tail_end in seq_len(iteration_range)) {
            d_left  <- tail_end - 1L
            d_right <- min(obs_count - tail_end, tail_length)
            r_left  <- tail_length - d_left
            r_right <- tail_length - d_right
            denominator <- denom_c - ((r_left * (r_left + 1L)) / 2) -
                ((r_right * (r_right + 1L)) / 2)
            nr <- numerator_counts_vector[(tail_length + 1L - d_left):
                                          (tail_length + 1L + d_right)]
            W_left[tail_end, seq_len(tail_end + d_right)] <- nr / denominator
            W_right[tail_end, (obs_count - tail_end + 1L - d_right):obs_count] <-
                rev(nr) / denominator
        }
        result[seq_len(iteration_range), ] <- W_left %*% data
        right_block <- W_right %*% data
        result[(obs_count - iteration_range + 1L):obs_count, ] <-
            right_block[seq.int(iteration_range, 1L), , drop = FALSE]
    }
    result
}

smooth_by_chromosome <- function(infercnv_obj, window_length, smooth_ends = TRUE) {
    if (anyNA(infercnv_obj@expr.data)) {
        return(.upstream_smooth_by_chromosome(infercnv_obj, window_length, smooth_ends))
    }
    expr <- .as_dense(infercnv_obj@expr.data)
    gene_chr <- infercnv_obj@gene_order[[C_CHR]]
    chr_idx_list <- split(seq_along(gene_chr), gene_chr)
    contiguous <- all(vapply(chr_idx_list, function(idx) {
        length(idx) <= 1L || all(diff(idx) == 1L)
    }, logical(1)))

    if (window_length == 101L && contiguous) {
        starts <- vapply(chr_idx_list, function(idx) idx[1L], integer(1))
        lens <- lengths(chr_idx_list, use.names = FALSE)
        expr <- fast_smooth_long_chromosomes_cpp(expr, starts, lens, window_length)
    } else {
        expr <- expr * 1
        for (idx in chr_idx_list) {
            if (length(idx) > 1L) {
                expr[idx, ] <- .smooth_window(expr[idx, , drop = FALSE], window_length)
            }
        }
    }
    infercnv_obj@expr.data <- expr
    if (!is.null(infercnv_obj@.hspike)) {
        flog.info("-mirroring for hspike")
        infercnv_obj@.hspike <- smooth_by_chromosome(infercnv_obj@.hspike,
                                                     window_length, smooth_ends)
    }
    infercnv_obj
}

# ---------------------------------------------------------------------------
# Element-wise transforms (dense input only; sparse input keeps the upstream
# code, which leaves the matrix sparse)
# ---------------------------------------------------------------------------

normalize_counts_by_seq_depth <- function(infercnv_obj, normalize_factor = NA) {
    data <- infercnv_obj@expr.data
    if (!.dense_ok(data)) {
        return(.upstream_normalize_counts_by_seq_depth(infercnv_obj, normalize_factor))
    }
    flog.info("normalizing counts matrix by depth")
    cs <- colSums(data)
    if (is.na(normalize_factor)) {
        normalize_factor <- stats::median(cs)
        flog.info(sprintf("Computed total sum normalization factor as median libsize: %f", normalize_factor))
    } else {
        flog.info(sprintf("Using specified normalization factor: %f", normalize_factor))
    }
    if (is.na(normalize_factor)) stop("Error, normalize factor not estimated")
    out <- fast_scale_columns_cpp(data, normalize_factor / cs)
    dimnames(out) <- dimnames(data)
    infercnv_obj@expr.data <- out
    infercnv_obj
}

log2xplus1 <- function(infercnv_obj) {
    if (!.dense_ok(infercnv_obj@expr.data)) {
        return(.upstream_log2xplus1(infercnv_obj))
    }
    flog.info("transforming log2xplus1()")
    expr <- infercnv_obj@expr.data
    out <- fast_log1p_scale_cpp(expr, .INV_LN2)
    dimnames(out) <- dimnames(expr)
    infercnv_obj@expr.data <- out
    if (!is.null(infercnv_obj@.hspike)) {
        flog.info("-mirroring for hspike")
        infercnv_obj@.hspike <- log2xplus1(infercnv_obj@.hspike)
    }
    infercnv_obj
}

invert_log2 <- function(infercnv_obj) {
    flog.info("invert_log2(), computing 2^x")
    expr <- .as_dense(infercnv_obj@expr.data)
    out <- fast_invert_log2_cpp(expr, .LN2)
    dimnames(out) <- dimnames(expr)
    infercnv_obj@expr.data <- out
    if (!is.null(infercnv_obj@.hspike)) {
        flog.info("-mirroring for hspike")
        infercnv_obj@.hspike <- invert_log2(infercnv_obj@.hspike)
    }
    infercnv_obj
}

center_cell_expr_across_chromosome <- function(infercnv_obj, method = "mean") {
    if (!.dense_ok(infercnv_obj@expr.data)) {
        return(.upstream_center_cell_expr(infercnv_obj, method))
    }
    flog.info("::center_smooth across chromosomes per cell")
    expr <- infercnv_obj@expr.data
    centers <- if (identical(method, "median")) {
        matrixStats::colMedians(expr)
    } else {
        colMeans(expr)
    }
    out <- fast_center_columns_cpp(expr, centers)
    dimnames(out) <- dimnames(expr)
    infercnv_obj@expr.data <- out
    if (!is.null(infercnv_obj@.hspike)) {
        flog.info("-mirroring for hspike")
        infercnv_obj@.hspike <- center_cell_expr_across_chromosome(
            infercnv_obj@.hspike, method)
    }
    infercnv_obj
}

apply_max_threshold_bounds <- function(infercnv_obj, threshold) {
    flog.info(paste("::process_data:setting max centered expr, threshold set to: +/-: ",
                    threshold))
    expr <- .as_dense(infercnv_obj@expr.data)
    infercnv_obj@expr.data <- pmin(pmax(expr, -threshold), threshold)
    if (!is.null(infercnv_obj@.hspike)) {
        flog.info("-mirroring for hspike")
        infercnv_obj@.hspike <- apply_max_threshold_bounds(infercnv_obj@.hspike, threshold)
    }
    infercnv_obj
}

require_above_min_cells_ref <- function(infercnv_obj, min_cells_per_gene) {
    expr <- infercnv_obj@expr.data
    if (is.matrix(expr)) {
        nz <- rowSums(expr > 0, na.rm = TRUE)
    } else if (methods::is(expr, "sparseMatrix")) {
        nz <- Matrix::rowSums(expr > 0, na.rm = TRUE)
    } else {
        return(.upstream_require_above_min_cells_ref(infercnv_obj, min_cells_per_gene))
    }
    genes_passed <- which(nz >= min_cells_per_gene)
    num_genes_total <- nrow(expr)
    num_removed <- num_genes_total - length(genes_passed)
    if (num_removed > 0L) {
        flog.info(sprintf("Removed %d genes having fewer than %d min cells per gene = %g %% genes removed here",
                          num_removed, min_cells_per_gene,
                          num_removed / num_genes_total * 100))
        if (num_removed == num_genes_total) {
            flog.warn("::All genes removed! Must revisit your data..., cannot continue here.")
            stop(998)
        }
        infercnv_obj <- remove_genes(infercnv_obj, -1L * genes_passed)
    } else {
        flog.info("no genes removed due to min cells/gene filter")
    }
    infercnv_obj
}

subtract_ref_expr_from_obs <- function(infercnv_obj, inv_log = FALSE, use_bounds = TRUE) {
    if (inv_log || anyNA(infercnv_obj@expr.data)) {
        return(.upstream_subtract_ref_expr_from_obs(infercnv_obj, inv_log = inv_log,
                                                     use_bounds = use_bounds))
    }
    flog.info(sprintf("::subtract_ref_expr_from_obs:Start inv_log=%s, use_bounds=%s",
                      inv_log, use_bounds))
    if (has_reference_cells(infercnv_obj)) {
        ref_groups <- infercnv_obj@reference_grouped_cell_indices
        flog.info("subtracting mean(normal) per gene per cell across all data")
    } else {
        ref_groups <- list(proxyNormal = unlist(
            infercnv_obj@observation_grouped_cell_indices))
        flog.info("-no reference cells specified... using mean of all cells as proxy")
    }
    expr <- .as_dense(infercnv_obj@expr.data)
    out <- fast_subtract_ref_bounds_cpp(expr, lapply(ref_groups, as.integer),
                                        use_bounds, NA_real_, FALSE)
    dimnames(out) <- dimnames(expr)
    infercnv_obj@expr.data <- out
    if (!is.null(infercnv_obj@.hspike)) {
        flog.info("-mirroring for hspike")
        infercnv_obj@.hspike <- subtract_ref_expr_from_obs(
            infercnv_obj@.hspike, inv_log = inv_log, use_bounds = use_bounds)
    }
    infercnv_obj
}

# ---------------------------------------------------------------------------
# Hidden-spike simulation (same RNG draws, in the same order, as upstream)
# ---------------------------------------------------------------------------

.get_simulated_cell_matrix_using_meanvar_trend_helper <- function(
        gene_means, mean_var_table, num_cells, dropout_logistic_params = NULL) {
    logm <- log(mean_var_table$m + 1)
    logv <- log(mean_var_table$v + 1)
    mean_var_spline <- smooth.spline(logv ~ logm)

    sim_cell_matrix <- matrix(0, nrow = length(gene_means), ncol = num_cells,
                              dimnames = list(names(gene_means),
                                              paste0("sim_cell_", seq_len(num_cells))))
    positive_idx <- which(gene_means > 0)
    if (length(positive_idx) > 0L) {
        pos_means <- gene_means[positive_idx]
        pred_log_var <- predict(mean_var_spline, log(pos_means + 1))$y
        pos_sd <- sqrt(pmax(exp(pred_log_var) - 1, 0))
        # rnorm(1, m, s) returns m without drawing when s == 0 or m is
        # infinite, so only the other genes consume draws (cell by cell).
        draws_needed <- pos_sd > 0 & is.finite(pos_means)
        fixed <- !draws_needed
        if (any(fixed)) {
            sim_cell_matrix[positive_idx[fixed], ] <- round(pmax(pos_means[fixed], 0))
        }
        if (any(draws_needed)) {
            z <- matrix(stats::rnorm(sum(draws_needed) * num_cells), ncol = num_cells)
            sim_cell_matrix[positive_idx[draws_needed], ] <-
                round(pmax(pos_means[draws_needed] + pos_sd[draws_needed] * z, 0))
        }
    }
    if (!is.null(dropout_logistic_params)) {
        sim_cell_matrix <- .apply_dropout(sim_cell_matrix, dropout_logistic_params)
    }
    sim_cell_matrix
}

.apply_dropout <- function(counts.matrix, dropout_logistic_params) {
    ntotal <- ncol(counts.matrix)
    dropout_prob <- predict(dropout_logistic_params$spline,
                            log(rowMeans(counts.matrix)))$y
    nzeros <- rowSums(counts.matrix == 0)
    padj <- pmax(((dropout_prob * ntotal) - nzeros) / (ntotal - nzeros), 0)
    out <- fast_apply_dropout_cpp(counts.matrix, padj)
    dimnames(out) <- dimnames(counts.matrix)
    out
}

# Per-level sd trend over n = 1..100 h-spike cells, computed exactly as the
# upstream loop, with the same draws (one sample() call of n * 100 values per
# n instead of 100 calls of n). The whole-cell
# 'resample' h-spike and plot = TRUE keep the upstream code.
get_hspike_cnv_mean_sd_trend_by_num_cells_fit <- function(hspike_obj, plot = FALSE) {
    if (isTRUE(plot) ||
        all(grepl("^hs[0-9]+_cnv:", unique(as.character(hspike_obj@gene_order$chr))))) {
        return(.upstream_get_hspike_trend_fit(hspike_obj, plot))
    }
    gene_expr_by_cnv <- .get_gene_expr_by_cnv(hspike_obj)
    cnv_level_to_mean_sd <- lapply(gene_expr_by_cnv, function(expr_vals) {
        vapply(seq_len(100), function(ncells) {
            # As upstream: replicate(100, sample(size = ncells)) is an
            # ncells x 100 matrix whose rowMeans are taken (a vector of 100,
            # whose mean is one value with sd NA, when ncells == 1).
            vals <- sample(expr_vals, size = ncells * 100L, replace = TRUE)
            means <- if (ncells == 1L) mean(vals) else {
                dim(vals) <- c(ncells, 100L)
                rowMeans(vals)
            }
            sd(means)
        }, numeric(1))
    })
    lapply(cnv_level_to_mean_sd, function(sd_vals) {
        num_cells <- seq_along(sd_vals)
        lm(log(sd_vals) ~ log(num_cells))
    })
}

# exp(b0 + b1 * log(n)) for the log-log lm fit, without predict.lm's overhead.
.hspike_sd_at <- function(fit, num_cells) {
    if (inherits(fit, "lm") && length(fit$coefficients) == 2L) {
        coefs <- fit$coefficients
        return(exp(coefs[[1]] + coefs[[2]] * log(num_cells)))
    }
    .upstream_hspike_sd_at(fit, num_cells)
}

# ---------------------------------------------------------------------------
# HMM
# ---------------------------------------------------------------------------

Viterbi.dthmm.adj <- function(object, ...) {
    if (length(object$x) < 2) {
        return(which.max(object$delta))
    }
    fast_viterbi_adj_cpp(object$x, object$Pi, object$delta,
                         object$pm$mean, object$pm$sd)
}

.get_state_consensus <- function(cell_group_matrix) {
    fast_state_consensus_cpp(cell_group_matrix)
}

.define_cnv_gene_regions <- function(state_consensus, gene_order, cnv_region_counter) {
    regions <- list()
    gene_names <- rownames(gene_order)
    for (chr in unique(gene_order$chr)) {
        gene_idx <- which(gene_order$chr == chr)
        if (length(gene_idx) < 2L) next
        chr_states <- state_consensus[gene_idx]
        n <- length(chr_states)
        run_start <- c(1L, which(chr_states[-1L] != chr_states[-n]) + 1L)
        run_end <- c(run_start[-1L] - 1L, n)
        for (run_i in seq_along(run_start)) {
            cnv_region_counter <- cnv_region_counter + 1L
            pos <- run_start[run_i]:run_end[run_i]
            idx <- gene_idx[pos]
            # chr_states keeps its names, so the row names are the gene names
            # when state_consensus is named, as upstream's rbind gives.
            regions[[sprintf("%s-region_%d", chr, cnv_region_counter)]] <- data.frame(
                state = chr_states[pos],
                gene  = unname(gene_names[idx]),
                chr   = unname(gene_order$chr[idx]),
                start = unname(gene_order$start[idx]),
                end   = unname(gene_order$stop[idx]))
        }
    }
    regions
}

# ---------------------------------------------------------------------------
# Bayesian network post-processing (the sampler itself is unchanged)
# ---------------------------------------------------------------------------

cell_prob <- function(combined_samples, obj) {
    epsilons <- combined_samples[, grepl("epsilon", colnames(combined_samples)),
                                 drop = FALSE]
    nstates <- if (identical(getArgs(obj)$HMM_type, "i6")) 6L else 3L
    out <- fast_cell_prob_cpp(epsilons, nstates)
    rownames(out) <- as.character(seq_len(nstates))
    colnames(out) <- colnames(epsilons)
    out
}

cnv_prob <- function(combined_samples) {
    combined_samples[, grepl("theta", colnames(combined_samples)), drop = FALSE]
}
