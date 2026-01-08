LRLRscore <- function(L1R1, L2R2, L3R3, L4R4, L5R5, L6R6,
                      mu = 0.5, k = 0.5,
                      lambda = 0.5,  # loop reward weight
                      beta = 0.5,    # L3R3 reward weight
                      w = 1) {       # relative weight of F2 term

  # ----- Replace NA with 0 -----
  L1R1[is.na(L1R1)] <- 0
  L2R2[is.na(L2R2)] <- 0
  L3R3[is.na(L3R3)] <- 0
  L4R4[is.na(L4R4)] <- 0
  L5R5[is.na(L5R5)] <- 0
  L6R6[is.na(L6R6)] <- 0

  # ---- Base Hill transforms ----
  f1 <- (L1R1^k) / (mu^k + L1R1^k)
  f2 <- (L2R2^k) / (mu^k + L2R2^k)
  f3 <- (L3R3^k) / (mu^k + L3R3^k)

  # ---- Loop rewards ----
  F1 <- f1 * (1 + lambda * (L4R4^k) / (mu^k + L4R4^k))
  F2 <- f2 * (1 + lambda * (L5R5^k) / (mu^k + L5R5^k))
  F3 <- f3 * (1 + lambda * (L6R6^k) / (mu^k + L6R6^k))

  # ---- Final LRLR score ----
  LRLR <- (F1 + w * F2 * F1) * (1 + beta * (F3^k) / (mu^k + F3^k))

  return(LRLR)
}
