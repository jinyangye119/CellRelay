build_LRLR_for_condition <- function(obj_name,
                                     obj,
                                     All_lr,
                                     Ligand_Ligand,
                                     All_lr_genes,
                                     use_pct = TRUE,
                                     exp_cut = 0,
                                     pct_cut = 0.1,
                                     use_deg = TRUE,
                                     deg_list = NULL) {
  cat(sprintf("[Condition: %s] Building edges...\n", obj_name)); flush.console()
  comp <- build_edges(obj, All_lr, Ligand_Ligand, All_lr_genes,
                      exp_cut=exp_cut, use_pct=use_pct, pct_cut=pct_cut,
                      use_deg=use_deg, deg_list=deg_list)

  edges_df <- comp$edges_df
  if (!nrow(edges_df)) return(list(name=obj_name, rows=data.table()))

  lig_by_cell <- comp$lig_by_cell
  rec_by_cell <- comp$rec_by_cell
  cells <- comp$cells

  # Precompute fast lookups
  LR_lig_to_rec <- split(All_lr$receptors, All_lr$ligand)
  LR_rec_to_lig <- split(All_lr$ligand, All_lr$receptors)

  # Helper functions
  f_L3R3 <- function(L1, R2, cellA, cellC) {
    if (is.null(L1) | is.null(R2) | is.null(cellA) | is.null(cellC)) return(NA_character_)
    R3 <- intersect(LR_lig_to_rec[[L1]], rec_by_cell[[cellC]])
    L3 <- intersect(LR_rec_to_lig[[R2]], lig_by_cell[[cellA]])
    out <- c(if (length(R3)) paste0(L1, "_", R3) else character(0),
             if (length(L3)) paste0(L3, "_", R2) else character(0))
    if (length(out)) paste(out, collapse=",") else NA_character_
  }

  f_L6R6 <- function(L3R3, cellA,cellC) {
    if (is.null(L3R3) | is.na(L3R3) | is.null(cellA)) return(NA_character_)

    L3_set <- unique(gsub("_.*","",strsplit(L3R3,split = ",")[[1]]))

    targets <- unlist(Ligand_Ligand[L3_set], use.names=FALSE)

    if (length(targets)==0) return(NA_character_)
    valid <- All_lr[All_lr$ligand %in% targets &
                    All_lr$ligand %in% lig_by_cell[[cellC]] &
                    All_lr$receptors %in% rec_by_cell[[cellA]],]
    if (nrow(valid)) paste(paste(valid$ligand, valid$receptors, sep="_"), collapse=",")
    else NA_character_
  }

  # Build LRLR table
  res <- list()
  rr <- 0L
  for (A in cells) {
    Ls_A <- lig_by_cell[[A]]
    Ls_A <- Ls_A[Ls_A %in% names(Ligand_Ligand)]
    if (!length(Ls_A)) next

    for (L1 in Ls_A) {
      AB_all <- edges_df[from==A & ligand==L1, .(cellA=from, cellB=to, L1=ligand, R1=receptors)] %>%
        tidyr::unnest_longer(R1, values_to = "R1")
      if (!nrow(AB_all)) next

      Bs <- unique(AB_all$cellB)
      L2_set <- targets_of(L1, Ligand_Ligand)

      BA_all = edges_df %>%
        dplyr::filter(from%in%Bs&to==A&ligand%in%L2_set) %>%
        tidyr::unnest_longer(receptors, values_to = "receptors") %>%
        dplyr::rename("cellB"="from") %>%
        dplyr::rename("cellA"="to") %>%
        dplyr::mutate("L4R4"=paste(ligand,receptors,sep = "_")) %>%
        dplyr::select(cellB,cellA,L4R4) %>%
        dplyr::group_by(cellB, cellA) %>%
        dplyr::summarise(L4R4 = paste(unique(L4R4), collapse = ","), .groups = "drop") %>%
        dplyr::ungroup()

      BC_all <- edges_df[from %in% Bs & ligand %in% L2_set, .(cellB=from, cellC=to, L2=ligand, R2=receptors)] %>%
        tidyr::unnest_longer(R2, values_to = "R2")

      L5_set <- lapply(L2_set, function(L2){
        targets_of(L2,Ligand_Ligand)
      })
      names(L5_set) <- L2_set
      L5_set_all <- tibble::tibble(
          L2 = names(L5_set),
          L5 = L5_set
        ) %>%
          tidyr::unnest_longer(L5, values_to = "L5") %>%
          dplyr::filter(!is.na(L5), L5 != "")

      Cs <- unique(BC_all$cellC)

      CB_all = edges_df %>%
        dplyr::filter(from%in%Cs&to%in%Bs&ligand%in%L5_set_all$L5) %>%
        tidyr::unnest_longer(receptors, values_to = "receptors") %>%
        dplyr::rename("cellC"="from") %>%
        dplyr::rename("cellB"="to") %>%
        dplyr::mutate("L5R5"=paste(ligand,receptors,sep = "_")) %>%
        dplyr::left_join(L5_set_all,by=c("ligand"="L5")) %>%
        dplyr::select(cellC,cellB,L5R5,L2) %>%
        dplyr::group_by(cellC, cellB,L2) %>%
        dplyr::summarise(L5R5 = paste(unique(L5R5), collapse = ","), .groups = "drop") %>%
        dplyr::ungroup()


      if (!nrow(BC_all)) next

      merged <- dplyr::left_join(AB_all,BC_all, by="cellB") %>%
                      dplyr::left_join(BA_all, by = c("cellB", "cellA")) %>%
                      dplyr::left_join(CB_all, by = c("cellC", "cellB","L2"))

      setDT(merged)

      merged[, L3R3 := mapply(f_L3R3, L1, R2, cellA, cellC, SIMPLIFY=TRUE)]

      merged[, L6R6 := mapply(f_L6R6, L3R3, cellA, cellC, SIMPLIFY=TRUE)]

      rr <- rr + 1L
      res[[rr]] <- merged
    }
  }
  out <- rbindlist(res, use.names=TRUE, fill=TRUE)
  list(name=obj_name, results=out)
}
