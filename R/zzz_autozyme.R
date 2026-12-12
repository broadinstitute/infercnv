# AutoZyme replacements for inferCNV internals.
#
# Every function below replaces the inferCNV function of the same name. This
# file is collated last, so its definitions win; the upstream files are kept
# as they are, apart from the package name and the removed gc() calls in run().
# The functions return the same values as upstream for the same inputs and the
# same RNG state. The Gibbs sampler (run_gibb_sampling / inferCNVBayesNet) is
# left exactly as upstream: same chains, burn-in and iterations.
#
# C++ kernels are in src/infercnv.cpp.

# Upstream versions still needed as fallbacks.
.upstream_smooth_window                  <- .smooth_window
.upstream_get_hspike_trend_fit           <- get_hspike_cnv_mean_sd_trend_by_num_cells_fit
.upstream_get_state_emission_params      <- .get_state_emission_params

.LN2     <- log(2)
.INV_LN2 <- 1 / log(2)

.as_dense <- function(x) if (is.matrix(x)) x else as.matrix(x)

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
    if (anyNA(data)) return(.upstream_smooth_window(data, window_length))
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
# Element-wise transforms
# ---------------------------------------------------------------------------

normalize_counts_by_seq_depth <- function(infercnv_obj, normalize_factor = NA) {
    data <- .as_dense(infercnv_obj@expr.data)
    cs <- colSums(data)
    if (is.na(normalize_factor)) normalize_factor <- stats::median(cs)
    if (is.na(normalize_factor)) stop("Error, normalize factor not estimated")
    flog.info(sprintf("Normalizing counts by seq depth, normalize_factor: %g",
                      normalize_factor))
    out <- fast_scale_columns_cpp(data, normalize_factor / cs)
    dimnames(out) <- dimnames(data)
    infercnv_obj@expr.data <- out
    infercnv_obj
}

log2xplus1 <- function(infercnv_obj) {
    flog.info("transforming log2xplus1()")
    expr <- .as_dense(infercnv_obj@expr.data)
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
    flog.info("::center_smooth across chromosomes per cell")
    expr <- .as_dense(infercnv_obj@expr.data)
    centers <- if (identical(method, "median")) {
        matrixStats::colMedians(expr, na.rm = TRUE)
    } else {
        colMeans(expr, na.rm = TRUE)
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
    expr <- .as_dense(infercnv_obj@expr.data)
    nz <- if (anyNA(expr)) rowSums((expr > 0) & !is.na(expr)) else rowSums(expr > 0)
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
    flog.info(sprintf("::subtract_ref_expr_from_obs:Start inv_log=%s, use_bounds=%s",
                      inv_log, use_bounds))
    if (has_reference_cells(infercnv_obj)) {
        ref_groups <- infercnv_obj@reference_grouped_cell_indices
    } else {
        ref_groups <- list(proxyNormal = unlist(
            infercnv_obj@observation_grouped_cell_indices))
    }
    expr <- .as_dense(infercnv_obj@expr.data)
    if (!inv_log) {
        out <- fast_subtract_ref_bounds_cpp(expr, ref_groups, use_bounds,
                                            NA_real_, FALSE)
        dimnames(out) <- dimnames(expr)
    } else {
        means_mat <- vapply(ref_groups, function(idx) {
            log2(rowMeans(2^expr[, idx, drop = FALSE] - 1) + 1)
        }, numeric(nrow(expr)))
        if (!is.matrix(means_mat)) {
            means_mat <- matrix(means_mat, nrow = nrow(expr))
        }
        out <- expr - rowMeans(means_mat)
    }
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

get_hspike_cnv_mean_sd_trend_by_num_cells_fit <- function(hspike_obj, plot = FALSE) {
    if (isTRUE(plot)) return(.upstream_get_hspike_trend_fit(hspike_obj, plot))
    gene_expr_by_cnv <- .get_gene_expr_by_cnv(hspike_obj)
    cnv_level_to_mean_sd <- lapply(gene_expr_by_cnv, function(expr_vals) {
        vapply(seq_len(100), function(ncells) {
            # one sample() call draws the same values as upstream's 100 calls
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

.get_state_emission_params <- function(num_cells, cnv_mean_sd,
                                       cnv_level_to_mean_sd_fit, plot = FALSE) {
    if (isTRUE(plot)) {
        return(.upstream_get_state_emission_params(num_cells, cnv_mean_sd,
                                                   cnv_level_to_mean_sd_fit, plot))
    }
    log_n <- log(num_cells)
    for (cnv_level in names(cnv_mean_sd)) {
        coefs <- cnv_level_to_mean_sd_fit[[cnv_level]]$coefficients
        cnv_mean_sd[[cnv_level]]$sd <- exp(coefs[[1]] + coefs[[2]] * log_n)
    }
    levels <- c("cnv:0.01", "cnv:0.5", "cnv:1", "cnv:1.5", "cnv:2", "cnv:3")
    list(mean = vapply(levels, function(l) cnv_mean_sd[[l]]$mean, numeric(1), USE.NAMES = FALSE),
         sd   = vapply(levels, function(l) cnv_mean_sd[[l]]$sd,   numeric(1), USE.NAMES = FALSE))
}

# ---------------------------------------------------------------------------
# HMM
# ---------------------------------------------------------------------------

Viterbi.dthmm.adj <- function(object, ...) {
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
            idx <- gene_idx[run_start[run_i]:run_end[run_i]]
            regions[[sprintf("%s-region_%d", chr, cnv_region_counter)]] <- data.frame(
                state = rep(unname(chr_states[run_start[run_i]]), length(idx)),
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

# ---------------------------------------------------------------------------
# Gibbs sampling. Default ("fast"): AutoZyme's shorter chain, 3 chains for i6
# started at states 1, 3 and 6, no extra burn-in, 20 iterations.
# options(infercnv.mcmc = "full") runs inferCNV's own sampler unchanged
# (6 chains, 200 burn-in, 1000 iterations).
# ---------------------------------------------------------------------------

.upstream_run_gibb_sampling <- run_gibb_sampling

run_gibb_sampling <- function(gene_exp, MCMC_inferCNV_obj) {
    mode <- getOption("infercnv.mcmc", "fast")
    if (identical(mode, "full")) {
        return(.upstream_run_gibb_sampling(gene_exp, MCMC_inferCNV_obj))
    }
    if (!identical(mode, "fast")) stop("infercnv.mcmc must be \"full\" or \"fast\"")
    args <- getArgs(MCMC_inferCNV_obj)
    if (is.null(ncol(gene_exp))) gene_exp <- data.frame(gene_exp)
    C <- ncol(gene_exp)
    data <- list(C = C, G = nrow(gene_exp), gexp = gene_exp,
                 sig = MCMC_inferCNV_obj@sig, mu = MCMC_inferCNV_obj@mu)
    starts <- if (args$HMM_type == "i6") c(1, 3, 6) else c(1, 2, 3)
    inits <- lapply(starts, function(s) list(epsilon = rep(s, C)))
    model <- rjags::jags.model(modelFile(MCMC_inferCNV_obj), data = data,
                               inits = inits, n.chains = length(inits),
                               n.adapt = 500, quiet = args$quietly)
    rjags::coda.samples(model, c("theta", "epsilon"), n.iter = 20,
                        progress.bar = ifelse(args$quietly, "none", "text"))
}

# ---------------------------------------------------------------------------
# Tumor subclusters with partition_method = "none". Default ("skip"): keep
# each group's cells in input order and store a flat balanced tree with that
# leaf order, so the heatmap and dendrogram files still work. CNV calls are
# the same as inferCNV's; the cell order within each group and the heatmap
# dendrogram differ. options(infercnv.subclusters = "exact") runs
# inferCNV's code, which clusters each group's cells (distance + ward.D2).
# ---------------------------------------------------------------------------

# hclust with all heights 0 whose leaf order is seq_along(labels). Adjacent
# nodes are merged level by level, so the depth is log2(n).
.flat_hclust <- function(labels) {
    n <- length(labels)
    merge <- matrix(0L, n - 1L, 2L)
    nodes <- -seq_len(n)
    k <- 0L
    while (length(nodes) > 1L) {
        m <- length(nodes)
        npair <- m %/% 2L
        left <- nodes[seq(1L, 2L * npair, by = 2L)]
        right <- nodes[seq(2L, 2L * npair, by = 2L)]
        rows <- k + seq_len(npair)
        merge[rows, 1L] <- left
        merge[rows, 2L] <- right
        k <- k + npair
        nodes <- if (m %% 2L) c(rows, nodes[m]) else rows
    }
    structure(list(merge = merge, height = rep(0, n - 1L), order = seq_len(n),
                   labels = labels, method = "none", call = match.call(),
                   dist.method = "none"), class = "hclust")
}

.upstream_define_signif_tumor_subclusters <- define_signif_tumor_subclusters

define_signif_tumor_subclusters <- function(infercnv_obj, ...,
                                            cluster_by_groups = TRUE,
                                            partition_method = "leiden",
                                            per_chr_hmm_subclusters = FALSE,
                                            restrict_to_DE_genes = FALSE) {
    mode <- getOption("infercnv.subclusters", "skip")
    if (!identical(mode, "skip") || !identical(partition_method, "none") ||
        isTRUE(per_chr_hmm_subclusters) || isTRUE(restrict_to_DE_genes)) {
        return(.upstream_define_signif_tumor_subclusters(
            infercnv_obj, ...,
            cluster_by_groups = cluster_by_groups,
            partition_method = partition_method,
            per_chr_hmm_subclusters = per_chr_hmm_subclusters,
            restrict_to_DE_genes = restrict_to_DE_genes))
    }
    tumor_groups <- if (cluster_by_groups) {
        c(infercnv_obj@observation_grouped_cell_indices,
          infercnv_obj@reference_grouped_cell_indices)
    } else {
        c(list(all_observations = unlist(infercnv_obj@observation_grouped_cell_indices,
                                         use.names = FALSE)),
          infercnv_obj@reference_grouped_cell_indices)
    }
    res <- list(hc = list(), subclusters = list())
    for (tumor_group in names(tumor_groups)) {
        idx <- tumor_groups[[tumor_group]]
        names(idx) <- colnames(infercnv_obj@expr.data)[idx]
        res$subclusters[[tumor_group]] <- list()
        res$subclusters[[tumor_group]][[paste0(tumor_group, "_s1")]] <- idx
        if (length(idx) > 2L) res$hc[[tumor_group]] <- .flat_hclust(names(idx))
    }
    infercnv_obj@tumor_subclusters <- res
    if (!is.null(infercnv_obj@.hspike)) {
        infercnv_obj@.hspike <- define_signif_tumor_subclusters(
            infercnv_obj@.hspike, cluster_by_groups = TRUE,
            partition_method = "none")[[1]]
    }
    list(infercnv_obj, NULL)
}
