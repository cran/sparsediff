## An expression node used by more than one parent (a DAG, not a tree).
##
## Engine 0.6.1 computed wrong Hessians when the two children of sd_add,
## sd_elementwise_mult or sd_matmul shared a nonlinear node: evaluating the side
## that contains the node re-evaluated its Hessian with other weights, which
## leaked into the other side. Fixed in 0.8.0 (#159, #169); since 0.10.0 a shared
## node is evaluated once per pass, at the sum of its weights (#172). The first
## three tests are the engine's own regression tests for those fixes
## (test_wsum_hess_{add,multiply,matmul}_shared_subexpr), with closed forms in
## place of numerical differentiation where there is one.

# Hessian of sum_i w_i f_i(x) for a constraint f, with a linear objective.
weighted_hessian <- function(f, x, n, u, w) {
  prob <- init_all(sd_problem(sd_sum(x, -1L), list(f), FALSE))
  snapshot_problem(prob, u, n, 1, w)
}

test_that("sd_add whose children share a nonlinear node", {
  n <- 3L
  u <- c(0.5, 1, 1.5)
  w <- c(1, 2, 3)
  # log x + exp(log x) = log x + x
  x <- sd_variable(n, 1L, 0L, n)
  lx <- sd_log(x)
  snap <- weighted_hessian(sd_add(lx, sd_exp(lx)), x, n, u, w)
  expect_equal(snap$constraints, log(u) + u)
  expect_equal(snap$jacobian, diag(1 / u + 1))
  expect_equal(snap$hessian, diag(-w / u^2))

  x <- sd_variable(n, 1L, 0L, n)
  lx <- sd_log(x)
  snap <- weighted_hessian(sd_add(sd_exp(lx), lx), x, n, u, w)
  expect_equal(snap$hessian, diag(-w / u^2))
})

test_that("sd_elementwise_mult whose children share a nonlinear node", {
  n <- 3L
  u <- c(0.5, 1, 1.5)
  w <- c(1, 2, 3)
  # log x * exp(log x) = x log x
  x <- sd_variable(n, 1L, 0L, n)
  lx <- sd_log(x)
  snap <- weighted_hessian(sd_elementwise_mult(lx, sd_exp(lx)), x, n, u, w)
  expect_equal(snap$constraints, u * log(u))
  expect_equal(snap$jacobian, diag(log(u) + 1))
  expect_equal(snap$hessian, diag(w / u))

  x <- sd_variable(n, 1L, 0L, n)
  lx <- sd_log(x)
  snap <- weighted_hessian(sd_elementwise_mult(sd_exp(lx), lx), x, n, u, w)
  expect_equal(snap$hessian, diag(w / u))
})

test_that("sd_matmul whose children share a nonlinear node", {
  u <- c(0.5, 1, 1.5, 2)          # X, 2 x 2, column-major
  w <- c(1, 2, 3, 4)              # weights of the entries of Z, column-major
  W <- matrix(w, 2L, 2L)

  # gradient of sum(W * (A(X) %*% B(X))) for the two orders, in closed form
  grad_log_first <- function(v) {  # Z = log(X) %*% X
    X <- matrix(v, 2L, 2L)
    as.vector((W %*% t(X)) / X + t(log(X)) %*% W)
  }
  grad_log_second <- function(v) { # Z = X %*% log(X)
    X <- matrix(v, 2L, 2L)
    as.vector(W %*% t(log(X)) + (t(X) %*% W) / X)
  }
  hessian_of <- function(grad) {
    eps <- 1e-6
    H <- vapply(seq_along(u), function(j) {
      up <- u; up[j] <- up[j] + eps
      um <- u; um[j] <- um[j] - eps
      (grad(up) - grad(um)) / (2 * eps)
    }, numeric(length(u)))
    (H + t(H)) / 2
  }

  X <- sd_variable(2L, 2L, 0L, 4L)
  lX <- sd_log(X)
  snap <- weighted_hessian(sd_matmul(lX, sd_exp(lX)), X, 4L, u, w)
  U <- matrix(u, 2L, 2L)
  expect_equal(snap$constraints, as.vector(log(U) %*% U))
  expect_equal(drop(t(snap$jacobian) %*% w), grad_log_first(u))
  expect_equal(snap$hessian, hessian_of(grad_log_first), tolerance = 1e-7)

  X <- sd_variable(2L, 2L, 0L, 4L)
  lX <- sd_log(X)
  snap <- weighted_hessian(sd_matmul(sd_exp(lX), lX), X, 4L, u, w)
  expect_equal(snap$constraints, as.vector(U %*% log(U)))
  expect_equal(drop(t(snap$jacobian) %*% w), grad_log_second(u))
  expect_equal(snap$hessian, hessian_of(grad_log_second), tolerance = 1e-7)
})

test_that("a shared node feeding the objective and a constraint", {
  n <- 3L
  u <- c(0.2, -0.7, 0.5)
  w <- c(0.5, -1, 2)
  x <- sd_variable(n, 1L, 0L, n)
  z <- sd_exp(x)
  prob <- init_all(sd_problem(sd_sum(sd_power(z, 2), -1L), list(sd_sin(z)), FALSE))
  snap <- snapshot_problem(prob, u, n, 1, w)
  ez <- exp(u)
  expect_equal(snap$value, sum(ez^2))
  expect_equal(snap$constraints, sin(ez))
  expect_equal(snap$jacobian, diag(cos(ez) * ez))
  expect_equal(snap$hessian, diag(4 * ez^2 + w * (cos(ez) * ez - sin(ez) * ez^2)))
})
