## sd_atan and sd_atan2 (sparsediffpy make_atan / make_atan2, engine 0.7.0),
## checked against closed forms.

test_that("sd_atan has the right value, gradient and Hessian", {
  n <- 4L
  u <- c(-2, -0.3, 0.5, 3)
  x <- sd_variable(n, 1L, 0L, n)
  res <- evaluate_problem(sd_sum(sd_atan(x), -1L), n, u)
  expect_equal(res$value, sum(atan(u)))
  expect_equal(res$gradient, 1 / (1 + u^2))
  expect_equal(res$hessian, diag(-2 * u / (1 + u^2)^2))
})

test_that("sd_atan2 has the right value, Jacobian and Hessian", {
  n <- 3L
  uy <- c(0.4, -1.5, 2)
  ux <- c(1.2, 0.7, -0.9)
  u <- c(uy, ux)
  w <- c(0.5, -2, 1.5)
  r2 <- ux^2 + uy^2

  y <- sd_variable(n, 1L, 0L, 2L * n)
  x <- sd_variable(n, 1L, n, 2L * n)
  a <- sd_atan2(y, x)
  expect_identical(sd_get_expr_dimensions(a), c(n, 1L))

  prob <- init_all(sd_problem(sd_sum(a, -1L), list(a), FALSE))
  snap <- snapshot_problem(prob, u, 2L * n, 1, w)
  expect_equal(snap$value, sum(atan2(uy, ux)))
  expect_equal(snap$constraints, atan2(uy, ux))
  expect_equal(snap$gradient, c(ux / r2, -uy / r2))
  expect_equal(snap$jacobian, cbind(diag(ux / r2), diag(-uy / r2)))

  # second derivatives of atan2(y, x), scaled by the objective weight 1 plus
  # the constraint multiplier of each entry
  s <- 1 + w
  hyy <- -2 * ux * uy / r2^2
  hxy <- (uy^2 - ux^2) / r2^2
  H <- rbind(cbind(diag(s * hyy), diag(s * hxy)),
             cbind(diag(s * hxy), diag(-s * hyy)))
  expect_equal(snap$hessian, H)
})

test_that("sd_atan2 checks its arguments", {
  y <- sd_variable(3L, 1L, 0L, 8L)
  x <- sd_variable(3L, 1L, 3L, 8L)
  z <- sd_variable(2L, 1L, 6L, 8L)
  expect_error(sd_atan2(sd_exp(y), x), "must be variables")
  expect_error(sd_atan2(y, sd_neg(x)), "must be variables")
  expect_error(sd_atan2(y, y), "different variables")
  expect_error(sd_atan2(y, z), "same shape")
})
