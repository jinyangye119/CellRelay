#' Permutation test for linear CellRelay motifs
#'
#' Performs two empirical tests for LRLR relays. The cell-label permutation
#' shuffles cell-type labels, recomputes cell-type means and recalculates relay
#' activity. The role-specificity permutation keeps observed cell-type means but
#' randomly reassigns sender, bridge and receiver roles.
#'
#' @param result_table Data frame with `cellA`, `cellB`, `cellC`, `L1`, `R1`,
#'   `L2` and `R2` columns.
#' @param seurat_obj Seurat object.
#' @param assay Seurat assay.
#' @param slot Seurat slot.
#' @param cell_type_label Metadata column containing cell types.
#' @param n_perm Number of permutations.
#' @param workers Number of parallel workers.
#' @param seed Random seed.
#' @param mu,k,w LRLR score parameters.
#'
#' @return A data.table with observed activity, empirical p value and
#'   role-specificity p value.
#' @export
LRLR_permute_fast <- function(
    result_table,
    seurat_obj,
    assay = "RNA",
    slot  = "data",
    cell_type_label = "Cell.type",
    n_perm = 100,
    workers = max(1, parallel::detectCores() - 1),
    seed = 1,
    mu = 0.5,
    k = 0.5,
    w = 1
) {
  set.seed(seed)

  dt <- data.table::as.data.table(result_table)[, .(cellA, cellB, cellC, L1, L2, R1, R2)]
  dt <- unique(dt)
  dt[, motif_key := make_motif_key(dt)]

  unique_keys <- unique(dt$motif_key)
  obs_scores <- stats::setNames(numeric(length(unique_keys)), unique_keys)
  ge_hits <- stats::setNames(integer(length(unique_keys)), unique_keys)

  Xfull <- Seurat::GetAssayData(seurat_obj, assay = assay, slot = slot)
  if (!inherits(Xfull, "dgCMatrix")) Xfull <- Matrix::Matrix(as.matrix(Xfull), sparse = TRUE)

  labels0 <- as.character(seurat_obj@meta.data[[cell_type_label]])
  if (length(labels0) != ncol(Xfull)) stop("cell_type_label length != number of cells.", call. = FALSE)
  levels_ct <- sort(unique(labels0))

  lig_genes <- unique(c(dt$L1, dt$L2))
  complexes_all <- unique(c(dt$R1, dt$R2))
  rec_genes <- unique(unlist(strsplit(complexes_all, "\\+")))
  genes_need <- intersect(unique(c(lig_genes, rec_genes)), rownames(Xfull))
  if (!length(genes_need)) stop("None of the motif genes were found in the Seurat object.", call. = FALSE)

  X <- Xfull[genes_need, , drop = FALSE]
  X_linear <- expm1(X)

  inc <- build_complex_incidence(complexes_all, genes_need)
  M <- inc$M
  complexes_ok <- inc$complexes
  lens_ok <- inc$lens

  R1_idx <- match(dt$R1, complexes_ok)
  R2_idx <- match(dt$R2, complexes_ok)
  L1_idx <- match(dt$L1, genes_need)
  L2_idx <- match(dt$L2, genes_need)
  A_idx <- match(dt$cellA, levels_ct)
  B_idx <- match(dt$cellB, levels_ct)
  C_idx <- match(dt$cellC, levels_ct)

  ok_row <- !is.na(L1_idx) & !is.na(L2_idx) &
    !is.na(R1_idx) & !is.na(R2_idx) &
    !is.na(A_idx) & !is.na(B_idx) & !is.na(C_idx)
  if (!any(ok_row)) stop("No motif rows are evaluable.", call. = FALSE)

  dt_ok <- dt[ok_row]
  L1_idx <- L1_idx[ok_row]; L2_idx <- L2_idx[ok_row]
  R1_idx <- R1_idx[ok_row]; R2_idx <- R2_idx[ok_row]
  A_idx <- A_idx[ok_row]; B_idx <- B_idx[ok_row]; C_idx <- C_idx[ok_row]

  idx_L1A <- cbind(L1_idx, A_idx)
  idx_L2B <- cbind(L2_idx, B_idx)
  idx_R1B <- cbind(R1_idx, B_idx)
  idx_R2C <- cbind(R2_idx, C_idx)

  compute_lrlr_scores <- function(mean_gk, comp_means) {
    L1R1 <- mean_gk[idx_L1A] * comp_means[idx_R1B]
    L2R2 <- mean_gk[idx_L2B] * comp_means[idx_R2C]
    scores <- LRLRscore_perm(L1R1, L2R2, mu = mu, k = k, w = w)
    by_key <- tapply(scores, dt_ok$motif_key, max, na.rm = TRUE)
    by_key[is.na(by_key)] <- 0
    by_key
  }

  mean_linear_obs <- agg_means_from_labels(X_linear, labels0, levels_ct)
  mean_gk_obs <- log1p(mean_linear_obs)
  comp_expr <- as.matrix(crossprod(M, mean_gk_obs))
  comp_means_obs <- sweep(comp_expr, 1, lens_ok, "/")

  obs_scores_computed <- compute_lrlr_scores(mean_gk_obs, comp_means_obs)
  obs_scores[names(obs_scores_computed)] <- obs_scores_computed

  one_perm_scores <- function(labs_perm) {
    mean_linear <- agg_means_from_labels(X_linear, labs_perm, levels_ct)
    mean_gk <- log1p(mean_linear)
    comp_expr <- as.matrix(crossprod(M, mean_gk))
    comp_means <- sweep(comp_expr, 1, lens_ok, "/")
    compute_lrlr_scores(mean_gk, comp_means)
  }

  old_plan <- future::plan()
  on.exit(future::plan(old_plan), add = TRUE)
  future::plan(future::multisession, workers = workers)

  batch_size <- 10L
  n_batches <- ceiling(n_perm / batch_size)
  message(sprintf("[LRLR permutation] %d permutations, %d batches", n_perm, n_batches))
  for (bb in seq_len(n_batches)) {
    this_n <- min(batch_size, n_perm - (bb - 1L) * batch_size)
    if (this_n <= 0) break
    permlist_batch <- future.apply::future_lapply(seq_len(this_n), function(b) {
      labs_b <- sample(labels0, length(labels0), replace = FALSE)
      one_perm_scores(labs_b)
    }, future.seed = TRUE)
    for (scores_b in permlist_batch) {
      common <- intersect(names(scores_b), names(obs_scores))
      if (length(common)) {
        ge_hits[common] <- ge_hits[common] + as.integer(scores_b[common] >= obs_scores[common])
      }
    }
    rm(permlist_batch)
    gc(verbose = FALSE)
  }

  ge_hits_spec <- stats::setNames(integer(length(unique_keys)), unique_keys)
  spec_list <- future.apply::future_lapply(seq_len(n_perm), function(pp) {
    A_perm <- sample(levels_ct, length(A_idx), replace = TRUE)
    B_perm <- sample(levels_ct, length(B_idx), replace = TRUE)
    C_perm <- sample(levels_ct, length(C_idx), replace = TRUE)

    A_perm_idx <- match(A_perm, levels_ct)
    B_perm_idx <- match(B_perm, levels_ct)
    C_perm_idx <- match(C_perm, levels_ct)

    L1_expr <- mean_gk_obs[cbind(L1_idx, A_perm_idx)]
    L2_expr <- mean_gk_obs[cbind(L2_idx, B_perm_idx)]
    R1_expr <- comp_means_obs[cbind(R1_idx, B_perm_idx)]
    R2_expr <- comp_means_obs[cbind(R2_idx, C_perm_idx)]

    perm_scores <- LRLRscore_perm(L1_expr * R1_expr, L2_expr * R2_expr, mu = mu, k = k, w = w)
    perm_by_key <- tapply(perm_scores, dt_ok$motif_key, max, na.rm = TRUE)
    perm_by_key[is.na(perm_by_key)] <- 0
    perm_by_key
  }, future.seed = TRUE)

  for (ps in spec_list) {
    common <- intersect(names(ps), names(obs_scores))
    if (length(common)) {
      ge_hits_spec[common] <- ge_hits_spec[common] + as.integer(ps[common] >= obs_scores[common])
    }
  }

  p_df <- data.table::data.table(
    motif_key = names(obs_scores),
    obs_score = as.numeric(obs_scores),
    ge_hits = as.integer(ge_hits),
    n_perm = as.integer(n_perm),
    p_emp = (1 + ge_hits) / (1 + n_perm),
    p_specificity = (1 + ge_hits_spec) / (1 + n_perm)
  )
  p_df[, padj := stats::p.adjust(p_emp, method = "BH")]
  p_df[, padj_specificity := stats::p.adjust(p_specificity, method = "BH")]

  out_rows <- dt[, .(cellA, cellB, cellC, L1, R1, L2, R2, motif_key)]
  out_rows <- out_rows[p_df, on = "motif_key"]
  data.table::setorder(out_rows, p_emp, -obs_score, cellA, cellB, cellC, L1, L2, R1, R2)
  out_rows
}
