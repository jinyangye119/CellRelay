make_motif_key <- function(dt) {
  paste(dt$cellA, dt$cellB, dt$cellC, dt$L1, dt$R1, dt$L2, dt$R2, sep = "|")
}
