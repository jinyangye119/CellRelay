agg_means_from_labels <- function(X, labels, levels0) {
  labs <- factor(labels, levels = levels0)
  N <- length(labs)
  K <- length(levels0)
  stopifnot(N == ncol(X))

  P <- sparseMatrix(
    i = seq_len(N),
    j = as.integer(labs),
    x = 1,
    dims = c(N, K),
    dimnames = list(colnames(X), levels0)
  )
  sum_gk <- X %*% P                          # genes x K
  nk <- as.numeric(tabulate(as.integer(labs), nbins = K))
  nk[nk == 0] <- NA_real_
  sweep(as.matrix(sum_gk), 2, nk, "/")       # dense genes x K
}
