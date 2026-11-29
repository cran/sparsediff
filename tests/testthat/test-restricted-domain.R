## The restricted-domain atoms are leaf-only since engine 0.7.0 (#132): their
## argument must be a variable. The engine returns NULL for anything else; the
## binding checks first, so the error names the function.

test_that("restricted-domain atoms accept a variable", {
  n <- 3L
  u <- c(0.2, 0.5, 0.8)
  x <- sd_variable(n, 1L, 0L, n)
  expect_equal(evaluate_problem(sd_sum(sd_log(x), -1L), n, u)$gradient, 1 / u)
  expect_equal(evaluate_problem(sd_sum(sd_entr(x), -1L), n, u)$gradient, -log(u) - 1)
  expect_equal(evaluate_problem(sd_sum(sd_tan(x), -1L), n, u)$gradient, 1 / cos(u)^2)
  expect_equal(evaluate_problem(sd_sum(sd_atanh(x), -1L), n, u)$gradient, 1 / (1 - u^2))
})

test_that("restricted-domain atoms refuse a composite argument", {
  x <- sd_variable(3L, 1L, 0L, 3L)
  ex <- sd_exp(x)
  expect_error(sd_log(ex), "sd_log: the argument must be a variable")
  expect_error(sd_entr(ex), "sd_entr: the argument must be a variable")
  expect_error(sd_tan(ex), "sd_tan: the argument must be a variable")
  expect_error(sd_atanh(ex), "sd_atanh: the argument must be a variable")
})
