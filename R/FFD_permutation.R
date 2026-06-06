#' Permutation test for feed-forward relay candidates
#'
#' Tests whether a direct CellA-CellC ligand-receptor signal strengthens a
#' standard CellA-CellB-CellC relay more than expected under randomized
#' cell-role assignments.
#'
#' @param result_table LRLR table containing `L3R3`, or expanded table with
#'   `L3` and `R3` columns.
#' @param seurat_obj Seurat object.
#' @param assay Seurat assay.
#' @param slot Seurat slot.
#' @param cell_type_label Metadata column containing cell types.
#' @param n_perm Number of role permutations.
#' @param mu,k,w,beta Score parameters.
#' @param seed Random seed.
#'
#' @return A data.table with `obs_score`, `obs_score_FFD` and `p_triplet`.
#' @export
LRLR_permute_FFD_fast <- function(result_table,
                                  seurat_obj,
                                  assay = "RNA",
                                  slot = "data",
                                  cell_type_label = "Cell.type",
                                  n_perm = 100,
                                  mu = 0.5,
                                  k = 0.5,
                                  w = 1,
                                  beta = 0.5,
                                  seed = 1) {
  set.seed(seed)
  DT <- data.table::as.data.table(result_table)

  if (!all(c("L3", "R3") %in% names(DT))) {
    if (!"L3R3" %in% names(DT)) stop("result_table must contain L3/R3 or L3R3.", call. = FALSE)
    DT <- DT[!is.na(L3R3) & nzchar(as.character(L3R3))]
    DT <- DT[, .(
      L3R3 = unlist(strsplit(as.character(L3R3), ",", fixed = TRUE), use.names = FALSE)
    ), by = .(cellA, cellB, cellC, L1, R1, L2, R2)]
    DT[, c("L3", "R3") := data.table::tstrsplit(L3R3, "_", fixed = TRUE, keep = 1:2)]
  }
  DT <- unique(DT[, .(cellA, cellB, cellC, L1, R1, L2, R2, L3, R3)])
  if (!nrow(DT)) return(DT)

  Xfull <- Seurat::GetAssayData(seurat_obj, assay = assay, slot = slot)
  if (!inherits(Xfull, "dgCMatrix")) Xfull <- Matrix::Matrix(as.matrix(Xfull), sparse = TRUE)
  labels0 <- as.character(seurat_obj@meta.data[[cell_type_label]])
  levels_ct <- sort(unique(labels0))

  lig_genes <- unique(c(DT$L1, DT$L2, DT$L3))
  complexes_all <- unique(c(DT$R1, DT$R2, DT$R3))
  rec_genes <- unique(unlist(strsplit(complexes_all, "\\+")))
  genes_need <- intersect(unique(c(lig_genes, rec_genes)), rownames(Xfull))
  if (!length(genes_need)) stop("None of the motif genes were found in the Seurat object.", call. = FALSE)

  X <- Xfull[genes_need, , drop = FALSE]
  mean_gk_obs <- log1p(agg_means_from_labels(expm1(X), labels0, levels_ct))

  inc <- build_complex_incidence(complexes_all, genes_need)
  M <- inc$M
  complexes_ok <- inc$complexes
  lens_ok <- inc$lens
  comp_expr <- as.matrix(crossprod(M, mean_gk_obs))
  comp_means_obs <- sweep(comp_expr, 1, lens_ok, "/")

  L1_idx <- match(DT$L1, genes_need)
  L2_idx <- match(DT$L2, genes_need)
  L3_idx <- match(DT$L3, genes_need)
  R1_idx <- match(DT$R1, complexes_ok)
  R2_idx <- match(DT$R2, complexes_ok)
  R3_idx <- match(DT$R3, complexes_ok)
  A_idx <- match(DT$cellA, levels_ct)
  B_idx <- match(DT$cellB, levels_ct)
  C_idx <- match(DT$cellC, levels_ct)

  valid <- !is.na(L1_idx) & !is.na(L2_idx) & !is.na(L3_idx) &
    !is.na(R1_idx) & !is.na(R2_idx) & !is.na(R3_idx) &
    !is.na(A_idx) & !is.na(B_idx) & !is.na(C_idx)
  DT <- DT[valid]
  L1_idx <- L1_idx[valid]; L2_idx <- L2_idx[valid]; L3_idx <- L3_idx[valid]
  R1_idx <- R1_idx[valid]; R2_idx <- R2_idx[valid]; R3_idx <- R3_idx[valid]
  A_idx <- A_idx[valid]; B_idx <- B_idx[valid]; C_idx <- C_idx[valid]

  if (!nrow(DT)) return(DT)

  score_for_roles <- function(A, B, C) {
    L1A <- mean_gk_obs[cbind(L1_idx, A)]
    L2B <- mean_gk_obs[cbind(L2_idx, B)]
    L3A <- mean_gk_obs[cbind(L3_idx, A)]
    R1B <- comp_means_obs[cbind(R1_idx, B)]
    R2C <- comp_means_obs[cbind(R2_idx, C)]
    R3C <- comp_means_obs[cbind(R3_idx, C)]

    L1R1 <- L1A * R1B
    L2R2 <- L2B * R2C
    L3R3 <- L3A * R3C
    data.frame(
      obs_score = LRLRscore_perm(L1R1, L2R2, mu = mu, k = k, w = w),
      obs_score_FFD = LRLRscore_perm_FFD(L1R1, L2R2, L3R3, mu = mu, k = k, beta = beta, w = w)
    )
  }

  obs <- score_for_roles(A_idx, B_idx, C_idx)
  ge_hits <- integer(nrow(DT))
  for (pp in seq_len(n_perm)) {
    A_p <- sample(seq_along(levels_ct), nrow(DT), replace = TRUE)
    B_p <- sample(seq_along(levels_ct), nrow(DT), replace = TRUE)
    C_p <- sample(seq_along(levels_ct), nrow(DT), replace = TRUE)
    perm <- score_for_roles(A_p, B_p, C_p)
    ge_hits <- ge_hits + as.integer(perm$obs_score_FFD >= obs$obs_score_FFD)
  }

  DT[, `:=`(
    obs_score = obs$obs_score,
    obs_score_FFD = obs$obs_score_FFD,
    ge_hits_triplet = ge_hits,
    n_perm = n_perm,
    p_triplet = (1 + ge_hits) / (1 + n_perm)
  )]
  DT[, FFD_group := dplyr::case_when(
    L3 == L1 & R3 == R2 ~ "FFD-Shared both",
    L3 == L1 ~ "FFD-Shared L",
    R3 == R2 ~ "FFD-Shared R",
    TRUE ~ "FFD-direct"
  )]
  data.table::setorder(DT, p_triplet, -obs_score_FFD)
  DT
}
