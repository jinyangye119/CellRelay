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

#' Score a linear LRLR relay
#'
#' @param L1R1 Upstream ligand-receptor interaction strength.
#' @param L2R2 Downstream ligand-receptor interaction strength.
#' @param mu Half-maximal activity parameter.
#' @param k Hill coefficient.
#' @param w Downstream interaction weight.
#'
#' @return Numeric LRLR activity score.
#' @export
LRLRscore_perm <- function(L1R1, L2R2, mu = 0.5, k = 0.5, w = 1) {
  L1R1[is.na(L1R1)] <- 0
  L2R2[is.na(L2R2)] <- 0

  f1 <- (L1R1^k) / (mu^k + L1R1^k)
  f2 <- (L2R2^k) / (mu^k + L2R2^k)

  f1 + w * f2 * f1
}

#' Score a feed-forward LRLR relay
#'
#' @param L1R1 Upstream ligand-receptor interaction strength.
#' @param L2R2 Downstream ligand-receptor interaction strength.
#' @param L3R3 Direct CellA-CellC ligand-receptor interaction strength.
#' @param mu Half-maximal activity parameter.
#' @param k Hill coefficient.
#' @param beta Direct CellA-CellC feed-forward reward weight.
#' @param w Downstream interaction weight.
#'
#' @return Numeric feed-forward LRLR activity score.
#' @export
LRLRscore_perm_FFD <- function(L1R1, L2R2, L3R3, mu = 0.5, k = 0.5, beta = 0.5, w = 1) {
  L1R1[is.na(L1R1)] <- 0
  L2R2[is.na(L2R2)] <- 0
  L3R3[is.na(L3R3)] <- 0

  f1 <- (L1R1^k) / (mu^k + L1R1^k)
  f2 <- (L2R2^k) / (mu^k + L2R2^k)
  f3 <- (L3R3^k) / (mu^k + L3R3^k)

  (f1 + w * f2 * f1) * (1 + beta * f3)
}
