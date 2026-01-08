targets_of <- function(L, Ligand_Ligand) {
  if (length(L) == 0L || is.null(L)) return(character(0))
  L <- as.character(L[[1L]])
  v <- Ligand_Ligand[[L]]
  if (is.null(v)) character(0) else unique(as.character(v))
}
