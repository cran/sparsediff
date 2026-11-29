## Evaluate and read as separate steps (sparsediffpy 0.10 problem_jacobian_eval /
## problem_hessian_eval / problem_jacobian_csr / problem_hessian_csr). In
## sparsediffpy the *_csr results are views of the engine's storage; here they
## are copies, so they are read again after each evaluation.

build_csr_problem <- function() {
  n <- 3L
  x <- sd_variable(n, 1L, 0L, n)
  obj <- sd_sum(sd_exp(x), -1L)
  g1 <- sd_power(x, 2)                          # x_i^2
  g2 <- sd_sum(sd_sin(x), -1L)                  # sum sin(x_i)
  sd_problem(obj, list(g1, g2), FALSE)
}

test_that("eval then csr gives the Jacobian and the Hessian", {
  u <- c(0.3, -1.2, 2)
  w <- c(0.5, -1, 2, 0.7)
  prob <- build_csr_problem()
  sd_init_derivatives(prob)
  sd_objective_forward(prob, u)
  sd_constraint_forward(prob, u)

  expect_null(sd_jacobian_eval(prob))
  J <- sd_jacobian_csr(prob)
  expect_named(J, c("data", "indices", "indptr", "shape"))
  expect_identical(J$shape, c(4L, 3L))
  expect_equal(csr_to_dense(J), rbind(diag(2 * u), cos(u)))
  expect_identical(sd_get_jacobian(prob), J)

  expect_null(sd_hessian_eval(prob, 1, w))
  H <- sd_hessian_csr(prob)
  expect_identical(H$shape, c(3L, 3L))
  expect_equal(csr_to_dense(H), diag(exp(u) + 2 * w[1:3] - w[4] * sin(u)))
  expect_identical(sd_get_hessian(prob), H)

  # the two-step form agrees with the one-step form
  expect_identical(sd_jacobian(prob), J)
  expect_identical(sd_hessian(prob, 1, w), H)
})

test_that("csr results are copies: an evaluation does not change them", {
  u1 <- c(0.3, -1.2, 2)
  u2 <- c(-0.5, 0.4, 1)
  w <- c(0.5, -1, 2, 0.7)
  prob <- build_csr_problem()
  sd_init_derivatives(prob)
  sd_objective_forward(prob, u1)
  sd_constraint_forward(prob, u1)
  sd_jacobian_eval(prob)
  sd_hessian_eval(prob, 1, w)
  J1 <- sd_jacobian_csr(prob)
  H1 <- sd_hessian_csr(prob)
  J1_data <- J1$data + 0
  H1_data <- H1$data + 0

  sd_objective_forward(prob, u2)
  sd_constraint_forward(prob, u2)
  sd_jacobian_eval(prob)
  sd_hessian_eval(prob, 1, w)
  expect_identical(J1$data, J1_data)
  expect_identical(H1$data, H1_data)
  expect_equal(csr_to_dense(sd_jacobian_csr(prob)), rbind(diag(2 * u2), cos(u2)))
  expect_equal(csr_to_dense(sd_hessian_csr(prob)),
               diag(exp(u2) + 2 * w[1:3] - w[4] * sin(u2)))
})

test_that("eval and csr refuse to run before initialization", {
  prob <- build_csr_problem()
  expect_error(sd_jacobian_eval(prob), "sd_init_derivatives")
  expect_error(sd_jacobian_csr(prob), "sd_init_derivatives")
  expect_error(sd_hessian_eval(prob, 1, rep(0, 4)), "sd_init_derivatives")
  expect_error(sd_hessian_csr(prob), "sd_init_derivatives")
  sd_init_derivatives(prob)
  expect_error(sd_hessian_eval(prob, 1, rep(0, 3)), "length 3")
})

test_that("an unconstrained problem has an empty Jacobian of the right shape", {
  x <- sd_variable(2L, 1L, 0L, 2L)
  prob <- sd_problem(sd_sum(sd_exp(x), -1L), list(), FALSE)
  expect_null(sd_jacobian_eval(prob))
  J <- sd_jacobian_csr(prob)
  expect_identical(J$shape, c(0L, 2L))
  expect_identical(J$indptr, 0L)
  expect_length(J$data, 0L)
})
