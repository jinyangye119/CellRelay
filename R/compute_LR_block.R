compute_LR_block <- function(LR_vector, expr, sender, receiver,group) {
  # filter empty LR
  LR_vector <- LR_vector[!is.na(LR_vector) & LR_vector != ""]
  if (length(LR_vector) == 0) return(NA_real_)
  send = paste(sender,group,sep = "_")
  rec = paste(receiver,group,sep = "_")

  LR_list <- lapply(
    LR_vector,
    function(x) compute_single_LR(x, expr, send, rec)
  )

  LR_mat <- do.call(cbind, LR_list)
  rowMeans(LR_mat, na.rm = TRUE)
}
