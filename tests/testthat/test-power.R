## sd_power. Since engine 0.10.0 (#171) the exponents that come from x^2 and
## x^(-1) and their derivatives are computed without pow(); the other exponents
## still use it. Every branch is checked against the closed form.

test_that("sd_power has the right value, gradient and Hessian", {
  n <- 4L
  u <- c(0.4, 1.3, 2.5, 0.9)
  x <- sd_variable(n, 1L, 0L, n)
  for (p in c(2, -1, 1, 3, 0.5, -2.5)) {
    res <- evaluate_problem(sd_sum(sd_power(x, p), -1L), n, u)
    expect_equal(res$value, sum(u^p), info = paste("p =", p))
    expect_equal(res$gradient, p * u^(p - 1), info = paste("p =", p))
    expect_equal(res$hessian, diag(p * (p - 1) * u^(p - 2)), info = paste("p =", p))
  }
})

test_that("sd_power with exponents 2 and -1 at negative arguments", {
  n <- 3L
  u <- c(-0.4, -1.3, 2.5)
  x <- sd_variable(n, 1L, 0L, n)
  res <- evaluate_problem(sd_sum(sd_power(x, 2), -1L), n, u)
  expect_equal(res$value, sum(u^2))
  expect_equal(res$gradient, 2 * u)
  expect_equal(res$hessian, diag(2, n))
  res <- evaluate_problem(sd_sum(sd_power(x, -1), -1L), n, u)
  expect_equal(res$value, sum(1 / u))
  expect_equal(res$gradient, -1 / u^2)
  expect_equal(res$hessian, diag(2 / u^3))
})
