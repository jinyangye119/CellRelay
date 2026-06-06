#' Load bundled CellRelay prior databases
#'
#' @param lr_network_file Path to a ligand-receptor table. The table must contain
#'   ligand and receptor columns, or columns that can be standardized by
#'   [prepare_lr_network()].
#' @param ligand_target_file Path to an RData file containing ligand-target prior
#'   information. The first list object is used when an object named
#'   `Ligand_Ligand` is not present.
#'
#' @return A list with `lr_network` and `ligand_ligand`.
#' @export
load_cellrelay_database <- function(
    lr_network_file = system.file("extdata", "lr_network.csv", package = "CellRelay"),
    ligand_target_file = system.file("extdata", "Ligand_Target_database.RData", package = "CellRelay")
) {
  if (!nzchar(lr_network_file) || !file.exists(lr_network_file)) {
    stop("Ligand-receptor database file was not found.", call. = FALSE)
  }
  if (!nzchar(ligand_target_file) || !file.exists(ligand_target_file)) {
    stop("Ligand-target database file was not found.", call. = FALSE)
  }

  lr_network <- prepare_lr_network(utils::read.csv(lr_network_file, stringsAsFactors = FALSE))

  env <- new.env(parent = emptyenv())
  loaded <- load(ligand_target_file, envir = env)
  if ("Ligand_Ligand" %in% loaded) {
    ligand_ligand <- env$Ligand_Ligand
  } else {
    candidates <- loaded[vapply(loaded, function(x) {
      is.list(get(x, envir = env)) || is.data.frame(get(x, envir = env))
    }, logical(1))]
    if (!length(candidates)) {
      stop("No list-like ligand-target object was found in ligand_target_file.", call. = FALSE)
    }
    ligand_ligand <- get(candidates[[1]], envir = env)
  }

  if (is.data.frame(ligand_ligand)) {
    nms <- names(ligand_ligand)
    ligand_col <- intersect(nms, c("ligand", "Ligand", "L1", "source", "from"))[1]
    target_col <- intersect(nms, c("target", "Target", "L2", "downstream", "to"))[1]
    if (is.na(ligand_col) || is.na(target_col)) {
      stop("Ligand-target data.frame must contain ligand and target columns.", call. = FALSE)
    }
    ligand_ligand <- split(as.character(ligand_ligand[[target_col]]),
                           as.character(ligand_ligand[[ligand_col]]))
  }

  ligand_ligand <- lapply(ligand_ligand, function(x) unique(as.character(x)))
  list(lr_network = lr_network, ligand_ligand = ligand_ligand)
}

#' Standardize a ligand-receptor table
#'
#' @param lr_network Data frame containing ligand and receptor columns.
#'
#' @return A data frame with `ligand` and `receptors` columns.
#' @export
prepare_lr_network <- function(lr_network) {
  lr_network <- as.data.frame(lr_network, stringsAsFactors = FALSE)
  nms <- names(lr_network)

  ligand_col <- intersect(nms, c("ligand", "Ligand", "L", "ligand_gene", "Lgene"))[1]
  receptor_col <- intersect(nms, c("receptors", "receptor", "Receptor", "R", "receptor_gene", "Rgene"))[1]
  if (is.na(ligand_col) || is.na(receptor_col)) {
    stop("lr_network must contain ligand and receptor/receptors columns.", call. = FALSE)
  }

  out <- data.frame(
    ligand = as.character(lr_network[[ligand_col]]),
    receptors = as.character(lr_network[[receptor_col]]),
    stringsAsFactors = FALSE
  )
  out$receptors <- gsub("_", "+", out$receptors, fixed = TRUE)
  out <- out[!is.na(out$ligand) & nzchar(out$ligand) &
               !is.na(out$receptors) & nzchar(out$receptors), , drop = FALSE]
  unique(out)
}

#' Calculate average gene expression by cell type
#'
#' @param seurat_obj A Seurat object.
#' @param cell_type_label Metadata column containing cell type labels.
#' @param assay Seurat assay name.
#' @param slot Seurat assay slot.
#' @param genes Optional gene subset.
#' @param average_linear If `TRUE`, average `expm1(slot)` values and return
#'   `log1p` averages, matching Seurat's log-normalized averaging convention.
#'
#' @return A genes by cell-types matrix.
#' @export
calculate_average_expression <- function(seurat_obj,
                                         cell_type_label = "Cell.type",
                                         assay = "RNA",
                                         slot = "data",
                                         genes = NULL,
                                         average_linear = TRUE) {
  if (!cell_type_label %in% colnames(seurat_obj@meta.data)) {
    stop("cell_type_label was not found in seurat_obj@meta.data.", call. = FALSE)
  }
  X <- Seurat::GetAssayData(seurat_obj, assay = assay, slot = slot)
  if (!inherits(X, "dgCMatrix")) X <- Matrix::Matrix(as.matrix(X), sparse = TRUE)
  if (!is.null(genes)) X <- X[intersect(genes, rownames(X)), , drop = FALSE]
  labels <- as.character(seurat_obj@meta.data[[cell_type_label]])
  levels_ct <- sort(unique(labels))
  if (average_linear) {
    return(log1p(agg_means_from_labels(expm1(X), labels, levels_ct)))
  }
  agg_means_from_labels(X, labels, levels_ct)
}

#' Generate a CellRelay LRLR table
#'
#' @return A data.table with CellA, CellB, CellC, L1, R1, L2, R2 and optional
#'   feed-forward or loop columns.
#' @export
generate_lrlr_table <- function(seurat_obj,
                                lr_network,
                                ligand_ligand,
                                condition_name = "sample",
                                exp_cut = 0,
                                use_pct = TRUE,
                                pct_cut = 0.1,
                                use_deg = FALSE,
                                deg_list = NULL) {
  lr_network <- prepare_lr_network(lr_network)
  res <- build_LRLR_for_condition(
    obj_name = condition_name,
    obj = seurat_obj,
    lr_network = lr_network,
    Ligand_Ligand = ligand_ligand,
    exp_cut = exp_cut,
    use_pct = use_pct,
    pct_cut = pct_cut,
    use_deg = use_deg,
    deg_list = deg_list
  )
  out <- res$results
  if (is.null(out)) out <- data.table::data.table()
  out
}

#' Calculate LRLR activity scores from an LRLR table
#'
#' @param lrlr_table LRLR table from [generate_lrlr_table()].
#' @param seurat_obj Optional Seurat object used to calculate average expression.
#' @param avg_expr Optional precomputed genes by cell-types average expression.
#' @param mu,k,w Hill-score parameters.
#'
#' @return The input table with `L1R1_exp`, `L2R2_exp` and `LRLR_activity`.
#' @export
calculate_lrlr_activity <- function(lrlr_table,
                                    seurat_obj = NULL,
                                    avg_expr = NULL,
                                    cell_type_label = "Cell.type",
                                    assay = "RNA",
                                    slot = "data",
                                    mu = 0.5,
                                    k = 0.5,
                                    w = 1) {
  dt <- data.table::as.data.table(lrlr_table)
  if (is.null(avg_expr)) {
    if (is.null(seurat_obj)) stop("Provide seurat_obj or avg_expr.", call. = FALSE)
    genes <- unique(c(dt$L1, dt$L2, unlist(strsplit(c(dt$R1, dt$R2), "\\+"))))
    avg_expr <- calculate_average_expression(seurat_obj, cell_type_label, assay, slot, genes)
  }
  avg_expr <- as.matrix(avg_expr)

  ligand_expr <- function(gene, cell) {
    ok <- gene %in% rownames(avg_expr) & cell %in% colnames(avg_expr)
    out <- rep(0, length(gene))
    out[ok] <- avg_expr[cbind(gene[ok], cell[ok])]
    out
  }
  receptor_expr <- function(receptor, cell) {
    vapply(seq_along(receptor), function(i) {
      genes <- strsplit(receptor[[i]], "\\+")[[1]]
      if (!cell[[i]] %in% colnames(avg_expr) || !all(genes %in% rownames(avg_expr))) return(0)
      vals <- avg_expr[genes, cell[[i]], drop = TRUE]
      mean(vals, na.rm = TRUE)
    }, numeric(1))
  }

  L1 <- ligand_expr(dt$L1, dt$cellA)
  L2 <- ligand_expr(dt$L2, dt$cellB)
  R1 <- receptor_expr(dt$R1, dt$cellB)
  R2 <- receptor_expr(dt$R2, dt$cellC)
  dt[, L1R1_exp := L1 * R1]
  dt[, L2R2_exp := L2 * R2]
  dt[, LRLR_activity := LRLRscore_perm(L1R1_exp, L2R2_exp, mu = mu, k = k, w = w)]
  dt
}

#' Summarize cell relay programs
#'
#' @param lrlr_table LRLR or permutation table.
#' @param score_col Optional activity column to summarize.
#'
#' @return A data.table ranked by motif count and activity.
#' @export
calculate_cell_relay <- function(lrlr_table, score_col = NULL) {
  dt <- data.table::as.data.table(lrlr_table)
  required <- c("cellA", "cellB", "cellC")
  if (!all(required %in% names(dt))) stop("lrlr_table must contain cellA, cellB and cellC.", call. = FALSE)
  if (is.null(score_col)) score_col <- intersect(c("obs_score", "LRLR_activity", "obs_score_FFD"), names(dt))[1]
  out <- dt[, .(n_motifs = .N), by = required]
  if (!is.na(score_col)) {
    score_dt <- dt[, .(
      mean_activity = mean(.SD[[1]], na.rm = TRUE),
      sum_activity = sum(.SD[[1]], na.rm = TRUE)
    ), by = required, .SDcols = score_col]
    out <- merge(out, score_dt, by = required, all.x = TRUE)
    data.table::setorder(out, -n_motifs, -sum_activity)
  } else {
    data.table::setorder(out, -n_motifs)
  }
  out[, relay_name := paste(cellA, cellB, cellC, sep = "->")]
  out
}

#' Summarize LR relay motifs
#'
#' @param lrlr_table LRLR or permutation table.
#' @param score_col Optional activity column to summarize.
#'
#' @return A data.table ranked by motif count and activity.
#' @export
calculate_lr_relay_motifs <- function(lrlr_table, score_col = NULL) {
  dt <- data.table::as.data.table(lrlr_table)
  required <- c("cellA", "cellB", "cellC", "L1", "R1", "L2", "R2")
  if (!all(required %in% names(dt))) stop("lrlr_table is missing LRLR motif columns.", call. = FALSE)
  if (is.null(score_col)) score_col <- intersect(c("obs_score", "LRLR_activity", "obs_score_FFD"), names(dt))[1]
  out <- dt[, .(n = .N), by = required]
  if (!is.na(score_col)) {
    score_dt <- dt[, .(mean_activity = mean(.SD[[1]], na.rm = TRUE)), by = required, .SDcols = score_col]
    out <- merge(out, score_dt, by = required, all.x = TRUE)
    data.table::setorder(out, -mean_activity, -n)
  } else {
    data.table::setorder(out, -n)
  }
  out[, motif_name := paste0(L1, "-", R1, " -> ", L2, "-", R2)]
  out[, cell_relay := paste(cellA, cellB, cellC, sep = "->")]
  out
}

#' Classify feed-forward candidate relays
#'
#' @param lrlr_table LRLR table containing optional `L3R3`.
#'
#' @return A data.table with `FFD_status` and `FFD_type`.
#' @export
classify_ffd_relays <- function(lrlr_table) {
  dt <- data.table::as.data.table(lrlr_table)
  if (!"L3R3" %in% names(dt)) {
    dt[, `:=`(FFD_status = "non-FFD relay", FFD_type = "linear only")]
    return(dt)
  }
  has_ffd <- !is.na(dt$L3R3) & nzchar(as.character(dt$L3R3))
  dt[, FFD_status := ifelse(has_ffd, "FFD relay", "non-FFD relay")]
  dt[, FFD_type := "linear only"]
  if (any(has_ffd)) {
    expanded <- dt[has_ffd, .(
      L3R3 = unlist(strsplit(as.character(L3R3), ",", fixed = TRUE), use.names = FALSE)
    ), by = .(cellA, cellB, cellC, L1, R1, L2, R2)]
    expanded[, c("L3", "R3") := data.table::tstrsplit(L3R3, "_", fixed = TRUE, keep = 1:2)]
    expanded[, FFD_type := dplyr::case_when(
      L3 == L1 & R3 == R2 ~ "shared ligand and receptor",
      L3 == L1 ~ "shared ligand",
      R3 == R2 ~ "shared receptor",
      TRUE ~ "direct AC signal"
    )]
    type_dt <- expanded[, .(FFD_type = paste(sort(unique(FFD_type)), collapse = "; ")),
                        by = .(cellA, cellB, cellC, L1, R1, L2, R2)]
    dt <- merge(dt, type_dt, by = c("cellA", "cellB", "cellC", "L1", "R1", "L2", "R2"),
                all.x = TRUE, suffixes = c("", "_classified"))
    dt[, FFD_type := ifelse(is.na(FFD_type_classified), FFD_type, FFD_type_classified)]
    dt[, FFD_type_classified := NULL]
  }
  dt
}

#' Summarize feed-forward relays
#'
#' @param ffd_table Output from [classify_ffd_relays()] or an FFD permutation.
#'
#' @return A list of summary tables.
#' @export
summarize_ffd_relays <- function(ffd_table) {
  dt <- data.table::as.data.table(ffd_table)
  if (!"FFD_status" %in% names(dt)) dt <- classify_ffd_relays(dt)
  list(
    status = dt[, .(n = .N), by = FFD_status][order(-n)],
    type = dt[, .(n = .N), by = FFD_type][order(-n)],
    cell_relay = dt[FFD_status == "FFD relay", .(n = .N), by = .(cellA, cellB, cellC)][order(-n)]
  )
}

#' Plot top cell relays
#'
#' @param cell_relay_table Output from [calculate_cell_relay()].
#' @param top_n Number of relays to show.
#'
#' @return A ggplot object.
#' @export
plot_cell_relay <- function(cell_relay_table, top_n = 15) {
  dt <- data.table::as.data.table(cell_relay_table)
  dt <- dt[seq_len(min(top_n, nrow(dt)))]
  ggplot2::ggplot(dt, ggplot2::aes(x = stats::reorder(relay_name, n_motifs), y = n_motifs)) +
    ggplot2::geom_col(fill = "#129B72") +
    ggplot2::coord_flip() +
    ggplot2::labs(x = NULL, y = "Number of LRLR motifs") +
    ggplot2::theme_classic()
}

#' Plot top LR relay motifs
#'
#' @param motif_table Output from [calculate_lr_relay_motifs()].
#' @param top_n Number of motifs to show.
#'
#' @return A ggplot object.
#' @export
plot_lr_relay_motifs <- function(motif_table, top_n = 15) {
  dt <- data.table::as.data.table(motif_table)
  value_col <- if ("mean_activity" %in% names(dt)) "mean_activity" else "n"
  dt[, plot_value := .SD[[1]], .SDcols = value_col]
  dt <- dt[seq_len(min(top_n, nrow(dt)))]
  ggplot2::ggplot(dt, ggplot2::aes(x = stats::reorder(motif_name, plot_value), y = plot_value)) +
    ggplot2::geom_col(fill = "#5B4BB2") +
    ggplot2::coord_flip() +
    ggplot2::labs(x = NULL, y = value_col) +
    ggplot2::theme_classic()
}
