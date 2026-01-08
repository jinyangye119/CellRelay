get_DEG <- function(seuratobj, idents_1, idents_2, only_pos, min_pct, logfc_threshold, p_val_adj_threshold, test_use) {
  Idents(object = seuratobj) = 'Condition'
  DEG =  list()
  for (j in 1:length(idents_2)) {
    for (i in 1:length(idents_1)) {
      seuratmarkers = FindMarkers(seuratobj, ident.1 = idents_1[i], ident.2 = idents_2[j],
                                  only.pos = only_pos, min.pct = min_pct, logfc.threshold = logfc_threshold, test.use = test_use)
      DEG[[i+(j-1)*length(idents_1)]] = seuratmarkers[which(seuratmarkers[,'p_val_adj'] < p_val_adj_threshold),]
      names(DEG)[i+(j-1)*length(idents_1)] = sprintf("%s_vs_%s", idents_1[i], idents_2[j])
    }
  }

  DEgenes = vector()
  for (i in 1:length(DEG)) {
    DEgenes = union(DEgenes, rownames(DEG[[i]]))
  }

  DEGinfo = list(DEG, DEgenes)
  names(DEGinfo) = c('DEG', 'DEgenes')

  return(DEGinfo)
}
