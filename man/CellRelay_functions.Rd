\name{CellRelay_functions}
\alias{CellRelay_functions}
\alias{load_cellrelay_database}
\alias{prepare_lr_network}
\alias{calculate_average_expression}
\alias{generate_lrlr_table}
\alias{calculate_lrlr_activity}
\alias{LRLRscore}
\alias{LRLRscore_perm}
\alias{LRLRscore_perm_FFD}
\alias{LRLR_permute_fast}
\alias{LRLR_permute_FFD_fast}
\alias{calculate_cell_relay}
\alias{calculate_lr_relay_motifs}
\alias{classify_ffd_relays}
\alias{summarize_ffd_relays}
\alias{plot_cell_relay}
\alias{plot_lr_relay_motifs}
\alias{run_LRLR_all_conditions}
\title{CellRelay package functions}
\description{
Core functions for identifying multicellular ligand-receptor-ligand-receptor
relay motifs from single-cell and spatial transcriptomic data.
}
\usage{
load_cellrelay_database(lr_network_file, ligand_target_file)
prepare_lr_network(lr_network)
calculate_average_expression(seurat_obj, cell_type_label, assay, slot, genes)
generate_lrlr_table(seurat_obj, lr_network, ligand_ligand, condition_name)
calculate_lrlr_activity(lrlr_table, seurat_obj, avg_expr)
LRLRscore(L1R1, L2R2, L3R3, L4R4, L5R5, L6R6)
LRLRscore_perm(L1R1, L2R2)
LRLRscore_perm_FFD(L1R1, L2R2, L3R3)
LRLR_permute_fast(result_table, seurat_obj)
LRLR_permute_FFD_fast(result_table, seurat_obj)
calculate_cell_relay(lrlr_table)
calculate_lr_relay_motifs(lrlr_table)
classify_ffd_relays(lrlr_table)
summarize_ffd_relays(ffd_table)
plot_cell_relay(cell_relay_table)
plot_lr_relay_motifs(motif_table)
run_LRLR_all_conditions(seurat_sub, lr_network, Ligand_Ligand)
}
\arguments{
\item{seurat_obj}{A Seurat object containing normalized expression and cell metadata.}
\item{cell_type_label}{Metadata column containing cell-type or cluster labels.}
\item{assay}{Seurat assay name.}
\item{slot}{Seurat assay slot.}
\item{genes}{Optional gene subset.}
\item{lr_network}{Ligand-receptor table.}
\item{ligand_ligand}{Named ligand-target list linking upstream ligands to downstream ligands.}
\item{condition_name}{Name assigned to the analyzed sample or condition.}
\item{lrlr_table}{A CellRelay LRLR motif table.}
\item{avg_expr}{Optional precomputed genes by cell-types average expression matrix.}
\item{result_table}{Candidate relay table for permutation testing.}
\item{ffd_table}{Feed-forward relay table.}
\item{cell_relay_table}{Cell relay summary table.}
\item{motif_table}{LR relay motif summary table.}
\item{lr_network_file}{Path to ligand-receptor database file.}
\item{ligand_target_file}{Path to ligand-target database file.}
\item{L1R1, L2R2, L3R3, L4R4, L5R5, L6R6}{Ligand-receptor interaction strengths.}
}
\value{
Data frames, data.tables, matrices, numeric scores or ggplot objects depending
on the function. See the README and vignette for complete examples.
}
\examples{
\dontrun{
db <- load_cellrelay_database()
lrlr <- generate_lrlr_table(obj, db$lr_network, db$ligand_ligand)
perm <- LRLR_permute_fast(lrlr, obj, n_perm = 100)
cell_relays <- calculate_cell_relay(perm)
plot_cell_relay(cell_relays)
}
}
