test_that("lifetime_repro_mean and lifetime_repro_var work correctly", {
  x_mean <- lifetime_repro_mean(mat_u, matF = mat_f)
  x_var <- lifetime_repro_var(mat_u, matF = mat_f)

  expect_length(x_mean, 1L)
  expect_length(x_var, 1L)
  expect_gt(x_mean, 0)
  expect_gt(x_var, 0)

  # mean equals column sums of R N
  N <- solve(diag(4) - mat_u)
  expect_equal(x_mean, sum((mat_f %*% N)[, 1]))

  # variance agrees with an independent derivation (reward recursion,
  # Caswell 2011): rho2 = N' (f*f + 2 f * (U' rho1))
  f <- colSums(mat_f)
  rho1 <- t(N) %*% f
  rho2 <- t(N) %*% (f * f + 2 * f * (t(mat_u) %*% rho1))
  expect_equal(
    lifetime_repro_var(mat_u, matF = mat_f, start = NULL),
    as.vector(rho2 - rho1^2)
  )

  # matR / matF / matC handling
  expect_identical(x_mean, lifetime_repro_mean(mat_u, matR = mat_f))
  expect_equal(
    lifetime_repro_mean(mat_u, matF = mat_f, matC = mat_c),
    lifetime_repro_mean(mat_u, matR = mat_f + mat_c)
  )

  # start = NULL returns one value per stage
  all_mean <- lifetime_repro_mean(mat_u, matF = mat_f, start = NULL)
  expect_length(all_mean, 4L)
  expect_equal(all_mean[1], x_mean)

  # named stages
  expect_equal(
    lifetime_repro_var(mat_u_named, matF = mat_f_named, start = "sm"),
    x_var
  )

  # mixdist selecting a single stage equals start
  expect_equal(
    lifetime_repro_var(mat_u, matF = mat_f, mixdist = c(0, 1, 0, 0),
      start = NULL),
    lifetime_repro_var(mat_u, matF = mat_f, start = 2)
  )
  # mixdist adds among-start variance
  md <- c(0.5, 0.5, 0, 0)
  all_var <- lifetime_repro_var(mat_u, matF = mat_f, start = NULL)
  expect_equal(
    lifetime_repro_var(mat_u, matF = mat_f, mixdist = md, start = NULL),
    sum(all_var * md) + sum(all_mean^2 * md) - sum(all_mean * md)^2
  )

  # zero reproduction gives zero mean and variance
  expect_equal(lifetime_repro_mean(mat_u, matF = mat_f_zero), 0)
  expect_equal(lifetime_repro_var(mat_u, matF = mat_f_zero), 0)

  # singular matU
  expect_identical(lifetime_repro_mean(mat_u_singular, matF = mat_f), NA_real_)
  expect_identical(lifetime_repro_var(mat_u_singular, matF = mat_f), NA_real_)
})

test_that("lifetime_repro functions warn and fail gracefully", {
  expect_error(lifetime_repro_mean(mat_u))
  expect_error(lifetime_repro_mean(mat_u_na, matF = mat_f))
  expect_error(lifetime_repro_var(mat_u, matF = mat_f_na))
  expect_error(lifetime_repro_var(mat_u, matF = mat_f, start = 10))
  expect_error(lifetime_repro_var(mat_u, matF = mat_f, mixdist = rep(0.25, 4)))
  expect_error(lifetime_repro_var(mat_u, matF = mat_f, mixdist = c(1, 0),
    start = NULL))
  expect_error(lifetime_repro_mean(mat_u, matF = mat_f[1:3, 1:3]))
  expect_warning(lifetime_repro_mean(mat_u_survissue, matF = mat_f))
})
