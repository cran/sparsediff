## Engine fix #113 (in 0.7.0): a node that depends on a parameter and sits under
## sd_hstack() / sd_vstack() must follow sd_update_params(). In engine 0.6.1 the
## refresh walk visited only the left and right children of a node, and the
## stacks keep their children in an array, so nothing under a stack was told to
## refresh. A modeling layer that re-solved a parametric problem then got the
## previous solution back, reported as optimal.
##
## Each test evaluates at the first parameter value (which fills the caches),
## updates the parameter, evaluates again, and compares with a problem built
## fresh at the second value.

expect_follows_update <- function(build, theta1, theta2, u, n, w) {
  built <- build(theta1)
  prob <- init_all(built$prob)
  sd_register_params(prob, list(built$param))
  before <- snapshot_problem(prob, u, n, 1, w)

  sd_update_params(prob, theta2)
  after <- snapshot_problem(prob, u, n, 1, w)

  fresh <- snapshot_problem(init_all(build(theta2)$prob), u, n, 1, w)
  expect_equal(after, fresh)
  # the two parameter values give different problems, so the check has teeth
  expect_false(isTRUE(all.equal(before$value, fresh$value)))
  expect_false(isTRUE(all.equal(before$jacobian, fresh$jacobian)))
  invisible(after)
}

test_that("a parametric matrix product under sd_vstack follows updates", {
  set.seed(11)
  m <- 2L
  n <- 3L
  P1 <- matrix(stats::rnorm(m * n), m, n)
  P2 <- matrix(stats::rnorm(m * n), m, n)
  u <- stats::rnorm(n)
  w <- stats::rnorm(m + n)

  build <- function(theta) {
    x <- sd_variable(n, 1L, 0L, n)
    P <- sd_parameter(m, n, 0L, n, theta)
    s <- sd_vstack(list(sd_left_matmul_dense(P, x, m, n, numeric(0)), x), n)
    list(prob = sd_problem(sd_sum(sd_power(s, 2), -1L), list(s), FALSE), param = P)
  }
  after <- expect_follows_update(build, as.vector(P1), as.vector(P2), u, n, w)
  expect_equal(after$value, sum((P2 %*% u)^2) + sum(u^2))
  expect_equal(after$jacobian, rbind(P2, diag(n)))
})

test_that("a parametric scalar multiple under sd_hstack follows updates", {
  set.seed(12)
  n <- 3L
  u <- stats::rnorm(n)
  w <- stats::rnorm(2L * n)

  build <- function(theta) {
    x <- sd_variable(n, 1L, 0L, n)
    g <- sd_parameter(1L, 1L, 0L, n, theta)
    h <- sd_hstack(list(sd_scalar_mult(g, x), x), n)
    list(prob = sd_problem(sd_sum(sd_power(h, 2), -1L), list(h), FALSE), param = g)
  }
  after <- expect_follows_update(build, 2, -3, u, n, w)
  expect_equal(after$value, (9 + 1) * sum(u^2))
  expect_equal(after$jacobian, rbind(-3 * diag(n), diag(n)))
})

test_that("a parametric quadratic form under sd_vstack follows updates", {
  set.seed(13)
  n <- 3L
  Q1 <- random_spd(n)
  Q2 <- random_spd(n)
  u <- stats::rnorm(n)
  w <- stats::rnorm(2L)

  build <- function(theta) {
    x <- sd_variable(n, 1L, 0L, n)
    Q <- sd_parameter(n, n, 0L, n, theta)
    s <- sd_vstack(list(sd_quad_form_dense(Q, x, numeric(0)), sd_sum(x, -1L)), n)
    list(prob = sd_problem(sd_sum(s, -1L), list(s), FALSE), param = Q)
  }
  after <- expect_follows_update(build, as.vector(Q1), as.vector(Q2), u, n, w)
  expect_equal(after$value, drop(t(u) %*% Q2 %*% u) + sum(u))
  expect_equal(after$hessian, (1 + w[1L]) * 2 * Q2)
})
