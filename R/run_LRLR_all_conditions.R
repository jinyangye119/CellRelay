run_LRLR_all_conditions <- function(seurat_sub,
                                    All_lr,
                                    Ligand_Ligand,
                                    All_lr_genes,
                                    exp_cut = 0,
                                    use_pct = T,
                                    pct_cut = 0.1,
                                    use_deg = T,
                                    deg_list = NULL) {
  cond_names <- names(seurat_sub)
  out <- lapply(cond_names, function(nm) {
    build_LRLR_for_condition(
      obj_name = nm,
      obj = seurat_sub[[nm]],
      All_lr = All_lr,
      Ligand_Ligand = Ligand_Ligand,
      All_lr_genes = All_lr_genes,
      exp_cut = exp_cut,
      use_pct = use_pct,
      pct_cut = pct_cut,
      use_deg = use_deg,
      deg_list = deg_list
    )
  })
  names(out) <- cond_names
  return(out)
}
