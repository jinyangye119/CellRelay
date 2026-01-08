compute_single_LR <- function(lr_string, expr,send,rec) {
  parts <- strsplit(lr_string, "_")[[1]]
  L <- expr[parts[1],send, drop = FALSE]
  R <- expr[parts[2],rec, drop = FALSE]
  L*R
}
