build_edges <- function(obj,
                        lr_network,
                        Ligand_Ligand,
                        exp_cut = 0,
                        use_pct = T,
                        pct_cut = 0.1,
                        use_deg = T,
                        deg_list = NULL) {

  # 1) Average expression
  all_lr_genes <- unique(c(
    lr_network$ligand,
    unlist(strsplit(lr_network$receptors, "\\+"))
    ))

  avg <- AverageExpression(obj, group.by = "Cell.type")$RNA
  sample <- as.data.frame(avg)
  sample <- sample[rownames(sample) %in% all_lr_genes, , drop = FALSE]
  if (!nrow(sample)) {
    return(list(
      edges_df = data.table(),
      lig_by_cell = list(),
      rec_by_cell = list(),
      cells = character(0)
    ))
  }
  cells <- colnames(sample)
  genes <- rownames(sample)
  ligands <- intersect(genes, unique(lr_network$ligand))
  all_rec_sets <- unique(lr_network$receptors)
  recset_genes <- split_rec_set(all_rec_sets)

  # 2) set-up pct cut-off
  if (use_pct ==T){
        celltype <- obj@meta.data$Cell.type
        names(celltype) <- colnames(obj)
        pct_by_cluster <- sapply(cells, function(clust) {
          cell <- names(celltype[celltype == clust])
          expr_sub <- obj@assays$RNA@counts[, cell,drop=F]
          rowSums(expr_sub > 0) / ncol(expr_sub)
        })
        colnames(pct_by_cluster) = cells
        pct_list <- lapply(colnames(pct_by_cluster), function(cell) {
            df <- pct_by_cluster[, cell, drop = FALSE]
            df_filtered <- df[df[, 1] > pct_cut, , drop = FALSE]
            rownames(df_filtered)
          })
        names(pct_list) <- colnames(pct_by_cluster)
  }

  # 3) ligands expressed by each cell
  expr_lig <- as.matrix(sample[ligands, , drop = FALSE])
  lig_by_cell <- lapply(cells, function(ci) {
    lg = ligands[expr_lig[, ci] > exp_cut]

    if (use_pct ==T){
      lg_filter = lg[lg%in%pct_list[[ci]]]
    } else {
      lg_filter = lg
    }

    if (use_deg==T && !is.null(deg_list)) {
      lg_filter_2 = lg_filter[lg_filter%in%deg_list]
    } else {
      lg_filter_2 = lg_filter
    }

    lg_filter_2
  })
  names(lig_by_cell) <- cells

  # 4) receptors expressed by each cell
  rec_by_cell <- lapply(cells, function(cl) {
    expressed_sets <- character(0)

    for (si in seq_along(all_rec_sets)) {
      gs <- recset_genes[[si]]
      if (!all(gs %in% rownames(sample))) next

      # Check if all receptor genes expressed in this cell
      if (all(sample[gs, cl] > exp_cut)) {
        expressed_sets <- c(expressed_sets, all_rec_sets[si])
      }
    }

    if (use_pct == TRUE) {
      expressed_sets <- expressed_sets[
        vapply(expressed_sets, function(rs) {
          idx <- match(rs, all_rec_sets)
          if (is.na(idx)) return(FALSE)
          genes <- recset_genes[[idx]]
          all(genes %in% pct_list[[cl]])
        }, logical(1))
      ]
    }

    if (use_deg==T && !is.null(deg_list)) {
      expressed_sets <- expressed_sets[
        sapply(expressed_sets, function(rs) {
          genes <- recset_genes[[which(all_rec_sets == rs)]]
          all(genes %in% deg_list)
        })
      ]
    }

    expressed_sets
  })
  names(rec_by_cell) <- cells

  # 5) ligand → receptor set mapping
  L_to_R <- split(lr_network$receptors, lr_network$ligand)

  # 6) Build edges
  edge_list <- list()
  e <- 0L

  for (A in cells) {
    Ls_A <- lig_by_cell[[A]]
    if (!length(Ls_A)) next

    for (L in Ls_A) {
      Rset_L <- unique(L_to_R[[L]] %||% character(0))
      if (!length(Rset_L)) next

      for (B in cells) {
        R_used <- intersect(Rset_L, rec_by_cell[[B]])
        if (!length(R_used)) next
        e <- e + 1L
        edge_list[[e]] <- data.table(
          from = A,
          to = B,
          ligand = L,
          receptors = list(sort(unique(R_used)))
        )
      }
    }
  }

  edges_df <- if (e) rbindlist(edge_list) else
    data.table(from=character(), to=character(), ligand=character(), receptors=I(list()))

  list(
    edges_df    = edges_df,
    lig_by_cell = lig_by_cell,
    rec_by_cell = rec_by_cell,
    cells       = cells
  )
}
