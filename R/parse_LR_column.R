parse_LR_column <- function(vec) {
  lapply(vec, function(x) {
    if (is.na(x) || x == "") return(NULL)

    groups <- strsplit(x, ",")[[1]]

    lapply(groups, function(g) {
      if (grepl("\\+", g)) {
        subs <- strsplit(g, "\\+")[[1]]
        pairs <- strsplit(subs, "_")
        return(list(type="gm", pairs=pairs))
      } else {
        parts <- strsplit(g, "_")[[1]]
        return(list(type="single", pairs=list(parts)))
      }
    })
  })
}
