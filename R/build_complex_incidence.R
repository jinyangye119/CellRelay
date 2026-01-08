build_complex_incidence <- function(complexes, genes_universe) {
  parts <- strsplit(complexes, "\\+")
  lens  <- lengths(parts)

  # map each gene component to row index in genes_universe
  idx_list <- lapply(parts, function(g) match(g, genes_universe))
  # drop complexes with missing genes (NA)
  ok <- vapply(idx_list, function(ix) all(!is.na(ix)), logical(1))

  complexes_ok <- complexes[ok]
  idx_list_ok  <- idx_list[ok]
  lens_ok      <- lens[ok]

  if (!length(complexes_ok)) {
    return(list(M = sparseMatrix(i=integer(), j=integer(), x=integer(),
                                 dims=c(length(genes_universe), 0)),
                complexes = character(0),
                lens = integer(0)))
  }

  i <- unlist(idx_list_ok)
  j <- rep(seq_along(idx_list_ok), times = lens_ok)
  x <- rep(1L, length(i))

  M <- sparseMatrix(i = i, j = j, x = x,
                    dims = c(length(genes_universe), length(idx_list_ok)),
                    dimnames = list(genes_universe, complexes_ok))

  list(M = M, complexes = complexes_ok, lens = lens_ok)
}
