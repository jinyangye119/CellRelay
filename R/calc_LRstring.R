calc_LRstring <- function(LRstring,sender_list,receiver_list,group_list, expr) {
  lr_pairs <- lapply(LRstring, function(x){
    x = strsplit(x, ",")[[1]]
  })

  results <- mapply(
    FUN = compute_LR_block,
    LR_vector = lr_pairs,
    expr = list(expr),
    group = group_list,
    sender = sender_list,
    receiver = receiver_list,
    SIMPLIFY = FALSE
  )

  unlist(results)
}
