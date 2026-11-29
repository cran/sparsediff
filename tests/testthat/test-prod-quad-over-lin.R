## The product atoms and quad_over_lin: closed-form derivatives for the
## arguments the engine supports, and an error at construction for the ones it
## does not. Before these checks a composite argument of a product failed when
## the derivatives were initialized, and a bad denominator of quad_over_lin
## gave wrong derivatives with no error.

test_that("the product atoms differentiate a variable", {
  n <- 4L
  u <- c(0.6, 1.1, 0.8, 1.4)
  x <- sd_variable(n, 1L, 0L, n)
  r <- evaluate_problem(sd_prod(x), n, u)
  expect_equal(r$value, prod(u))
  expect_equal(r$gradient, prod(u) / u)
  H <- prod(u) / outer(u, u)
  diag(H) <- 0
  expect_equal(r$hessian, H)

  ## a 2 x 2 variable, column-major: columns (u1, u2) and (u3, u4)
  X <- sd_variable(2L, 2L, 0L, n)
  r0 <- evaluate_problem(sd_sum(sd_prod_axis_zero(X), -1L), n, u)
  expect_equal(r0$value, u[1L] * u[2L] + u[3L] * u[4L])
  expect_equal(r0$gradient, u[c(2L, 1L, 4L, 3L)])
  r1 <- evaluate_problem(sd_sum(sd_prod_axis_one(X), -1L), n, u)
  expect_equal(r1$value, u[1L] * u[3L] + u[2L] * u[4L])
  expect_equal(r1$gradient, u[c(3L, 4L, 1L, 2L)])
})

test_that("the product atoms refuse a composite argument", {
  ex <- sd_exp(sd_variable(2L, 2L, 0L, 4L))
  expect_error(sd_prod(ex), "sd_prod: the argument must be a variable")
  expect_error(sd_prod_axis_zero(ex), "sd_prod_axis_zero: the argument must be a variable")
  expect_error(sd_prod_axis_one(ex), "sd_prod_axis_one: the argument must be a variable")
})

test_that("sd_quad_over_lin differentiates two variables", {
  n <- 4L
  u <- c(0.6, 1.1, 0.8, 2)
  xv <- u[1:3]
  yv <- u[4L]
  grad <- c(2 * xv / yv, -sum(xv^2) / yv^2)
  H <- matrix(0, n, n)
  H[1:3, 1:3] <- diag(2 / yv, 3L)
  H[1:3, 4L] <- H[4L, 1:3] <- -2 * xv / yv^2
  H[4L, 4L] <- 2 * sum(xv^2) / yv^3

  x <- sd_variable(3L, 1L, 0L, n)
  y <- sd_variable(1L, 1L, 3L, n)
  r <- evaluate_problem(sd_quad_over_lin(x, y), n, u)
  expect_equal(r$value, sum(xv^2) / yv)
  expect_equal(r$gradient, grad)
  expect_equal(r$hessian, H)

  ## the denominator placed before the numerator in the variable vector
  perm <- c(4L, 1:3)
  y2 <- sd_variable(1L, 1L, 0L, n)
  x2 <- sd_variable(3L, 1L, 1L, n)
  r2 <- evaluate_problem(sd_quad_over_lin(x2, y2), n, u[perm])
  expect_equal(r2$gradient, grad[perm])
  expect_equal(r2$hessian, H[perm, perm])
})

test_that("sd_quad_over_lin has the Jacobian for a composite numerator", {
  n <- 4L
  u <- c(0.6, 1.1, 0.8, 2)
  xv <- u[1:3]
  yv <- u[4L]
  x <- sd_variable(3L, 1L, 0L, n)
  y <- sd_variable(1L, 1L, 3L, n)
  prob <- sd_problem(sd_quad_over_lin(sd_exp(x), y), list(), FALSE)
  sd_init_jacobian_coo(prob)
  expect_equal(sd_objective_forward(prob, u), sum(exp(2 * xv)) / yv)
  expect_equal(sd_gradient(prob), c(2 * exp(2 * xv) / yv, -sum(exp(2 * xv)) / yv^2))
})

test_that("sd_quad_over_lin refuses a denominator that is not a scalar variable", {
  x <- sd_variable(3L, 1L, 0L, 4L)
  y <- sd_variable(1L, 1L, 3L, 4L)
  expect_error(sd_quad_over_lin(x, sd_exp(y)), "the denominator must be a scalar variable")
  expect_error(sd_quad_over_lin(y, x), "the denominator must be a scalar variable")
  expect_error(sd_quad_over_lin(y, y), "must be different variables")
})
