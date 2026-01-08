test_that("hello_cellrelay returns a string", {
  expect_type(hello_cellrelay(), "character")
  expect_true(nchar(hello_cellrelay()) > 0)
})
