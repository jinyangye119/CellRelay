parse_receptor <- function(vec) {
  lapply(vec, function(r) strsplit(r, "\\+")[[1]])
}
