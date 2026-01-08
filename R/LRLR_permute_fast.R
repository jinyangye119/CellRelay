LRLR_permute_fast <- function(
  result_table,          # data.frame/data.table with cellA,cellB,cellC,L1,L2,R1,R2
  seurat_obj,
  assay = "RNA",
  slot  = "data",
  cell_type_label = "Cell.type",
  exp_cut = 0,
  pct_cut = 0.1,
  n_perm = 100,
  workers = max(1, parallel::detectCores() - 1),
  seed = 1
) {
  set.seed(seed)

  # ---- input prep ----
  dt <- as.data.table(result_table)[, .(cellA, cellB, cellC, L1, L2, R1, R2)]
  dt <- unique(dt)
  dt[, motif_key := make_motif_key(dt)]

  # observed counts = how many rows per motif_key in the input table
  obs_counts <- dt[, .N, by = motif_key]
  obs_n <- setNames(as.integer(obs_counts$N), obs_counts$motif_key)
  ge_hits <- integer(length(obs_n)); names(ge_hits) <- names(obs_n)

  # ---- expression matrix ----
  Xfull <- Seurat::GetAssayData(seurat_obj, assay = assay, slot = slot)
  if (!inherits(Xfull, "dgCMatrix")) Xfull <- as(as.matrix(Xfull), "dgCMatrix")

  labels0 <- as.character(seurat_obj@meta.data[[cell_type_label]])
  if (length(labels0) != ncol(Xfull)) stop("cell_type_label length != ncol(X)")

  # fixed cell-type levels (important so columns align across permutations)
  levels_ct <- sort(unique(labels0))
  K <- length(levels_ct)

  # ---- gene universe required ----
  # ligands are single genes
  lig_genes <- unique(c(dt$L1, dt$L2))

  # receptor complexes: collect genes inside complexes
  complexes_all <- unique(c(dt$R1, dt$R2))
  comp_parts <- strsplit(complexes_all, "\\+")
  rec_genes <- unique(unlist(comp_parts))

  genes_need <- unique(c(lig_genes, rec_genes))
  genes_need <- intersect(genes_need, rownames(Xfull))
  if (!length(genes_need)) stop("None of motif genes found in Seurat matrix.")

  X <- Xfull[genes_need, , drop = FALSE]  # sparse genes_need x cells

  # ---- receptor complex incidence ----
  inc <- build_complex_incidence(complexes_all, genes_need)
  M   <- inc$M
  complexes_ok <- inc$complexes
  lens_ok      <- inc$lens

  # map motif receptor strings to complex indices (NA if missing genes)
  R1_idx <- match(dt$R1, complexes_ok)
  R2_idx <- match(dt$R2, complexes_ok)

  # map ligands to gene indices
  L1_idx <- match(dt$L1, genes_need)
  L2_idx <- match(dt$L2, genes_need)

  # map cell types to indices in levels_ct
  A_idx <- match(dt$cellA, levels_ct)
  B_idx <- match(dt$cellB, levels_ct)
  C_idx <- match(dt$cellC, levels_ct)

  # rows that are evaluable (all indices present)
  ok_row <- !is.na(L1_idx) & !is.na(L2_idx) &
            !is.na(R1_idx) & !is.na(R2_idx) &
            !is.na(A_idx)  & !is.na(B_idx)  & !is.na(C_idx)

  if (!any(ok_row)) stop("No motif rows are evaluable (missing genes or cell types).")

  dt_ok <- dt[ok_row]
  L1_idx <- L1_idx[ok_row]; L2_idx <- L2_idx[ok_row]
  R1_idx <- R1_idx[ok_row]; R2_idx <- R2_idx[ok_row]
  A_idx  <- A_idx[ok_row];  B_idx  <- B_idx[ok_row];  C_idx <- C_idx[ok_row]

  # Precompute cbind indices (fast vectorized extraction)
  idx_L1A <- cbind(L1_idx, A_idx)
  idx_L2B <- cbind(L2_idx, B_idx)

  # function: one permutation -> named integer vector of motif_key counts
  one_perm_counts <- function(labs_perm) {
    # 1) pseudo-bulk mean per permuted label (genes_need x K)
    mean_gk <- agg_means_from_labels(X, labs_perm, levels_ct)

    ct_sizes <- tabulate(match(labs_perm, levels_ct), nbins = K)

    # 2) gene expressed boolean
    # ---- 2a) expression cutoff (mean expression) ----
    expr_bool <- mean_gk > exp_cut        # genes × K logical

    # ---- 2b) pct expression cutoff ----
    # counts of cells expressing each gene per permuted cell type
    expr_counts <- X > exp_cut            # genes × cells logical (sparse)
    pct_counts  <- expr_counts %*%
      sparseMatrix(
        i = seq_along(labs_perm),
        j = match(labs_perm, levels_ct),
        x = 1,
        dims = c(length(labs_perm), K)
      )

    pct_mat <- sweep(pct_counts, 2, ct_sizes, "/")

    pct_bool <- pct_mat >= pct_cut        # genes × K logical

    # ---- 2c) combine ----
    expr_ok <- expr_bool & pct_bool

    # 3) complex expressed boolean using one sparse multiply:
    # counts = t(M) %*% expr_ok  => complexes x K counts of expressed components
    # complex TRUE if counts == lens
    comp_counts <- as.matrix(crossprod(M, expr_ok))    # complexes x K
    comp_bool <- comp_counts == lens_ok                  # complexes x K (logical)

    # 4) vectorized motif evaluation (no loops over rows)
    L1_ok <- expr_ok[idx_L1A]
    L2_ok <- expr_ok[idx_L2B]

    R1_ok <- comp_bool[cbind(R1_idx, B_idx)]
    R2_ok <- comp_bool[cbind(R2_idx, C_idx)]

    present <- L1_ok & L2_ok & R1_ok & R2_ok
    if (!any(present)) return(integer(0))

    tab <- table(dt_ok$motif_key[present])
    setNames(as.integer(tab), names(tab))
  }

  # ---- run permutations in parallel (loop only over permutations) ----
  old_plan <- future::plan()
  on.exit(future::plan(old_plan), add = TRUE)
  future::plan(multisession, workers = workers)

  batch_size <- 10L
  n_batches  <- ceiling(n_perm / batch_size)

  message(sprintf(
    "[LRLR permutation] %d permutations, %d per batch → %d batches",
    n_perm, batch_size, n_batches
  ))


  for (bb in seq_len(n_batches)) {

    this_n <- min(batch_size, n_perm - (bb - 1L) * batch_size)
    if (this_n <= 0) break

    message(sprintf(
      "[LRLR permutation] Running batch %d / %d (%d perms)",
      bb, n_batches, this_n
    ))

    # run a small batch
    permlist_batch <- future.apply::future_lapply(seq_len(this_n), function(b) {
      labs_b <- sample(labels0, length(labels0), replace = FALSE)
      one_perm_counts(labs_b)
    }, future.seed = TRUE)

    # update ge_hits immediately
    for (tab_b in permlist_batch) {
      if (!length(tab_b)) next
      common <- intersect(names(tab_b), names(obs_n))
      if (!length(common)) next
      ge_hits[common] <- ge_hits[common] + as.integer(tab_b[common] >= obs_n[common])
    }

    # explicitly drop batch to free memory
    rm(permlist_batch)
    gc(verbose = FALSE)
  }

  p_df <- data.table(
    motif_key = names(obs_n),
    obs_n     = as.integer(obs_n),
    ge_hits   = as.integer(ge_hits),
    n_perm    = as.integer(n_perm),
    p_emp     = (1 + ge_hits) / (1 + n_perm)
  )
  p_df[, padj := p.adjust(p_emp, method = "BH")]

  # Return per-row results (merge p-values back)
  out_rows <- dt[, .(cellA, cellB, cellC, L1, R1, L2, R2, motif_key)]
  out_rows <- out_rows[p_df, on = "motif_key"]
  setorder(out_rows, padj, p_emp, cellA, cellB, cellC, L1, L2, R1, R2)

  out_rows
}
