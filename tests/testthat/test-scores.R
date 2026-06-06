test_that("linear LRLR scores are finite and ordered", {
  score_low <- LRLRscore_perm(0.1, 0.1)
  score_high <- LRLRscore_perm(2, 2)

  expect_true(is.finite(score_low))
  expect_true(is.finite(score_high))
  expect_gt(score_high, score_low)
})

test_that("feed-forward score increases with direct AC signal", {
  base <- LRLRscore_perm_FFD(1, 1, 0)
  ffd <- LRLRscore_perm_FFD(1, 1, 2)

  expect_true(is.finite(ffd))
  expect_gt(ffd, base)
})

test_that("prepare_lr_network standardizes receptor complexes", {
  lr <- data.frame(Ligand = "A", Receptor = "B_C")
  out <- prepare_lr_network(lr)

  expect_equal(names(out), c("ligand", "receptors"))
  expect_equal(out$receptors, "B+C")
})
