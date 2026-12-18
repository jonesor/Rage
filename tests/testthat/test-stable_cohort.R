# Killer whale (Brault & Caswell 1993; Caswell 2001), the stage-only example
# in Steiner et al. (2014)
kw_A <- rbind(
  c(0, 0.0043, 0.1132, 0),
  c(0.9775, 0.9111, 0, 0),
  c(0, 0.0736, 0.9534, 0),
  c(0, 0, 0.0452, 0.9804)
)
kw_U <- kw_A
kw_U[1, ] <- 0
kw_F <- kw_A - kw_U

test_that("stable cohort metrics reproduce the killer whale example", {
  sc <- stable_cohort(kw_U, matF = kw_F)

  # R0 = 2.013 (Caswell 2001; Steiner et al. 2014)
  expect_equal(sc$R0, 2.013, tolerance = 1e-3)
  # single newborn stage: c = (1, 0, 0, 0), d is proportional to the expected
  # number of newborns produced by each stage, and Vs = 0
  expect_equal(unname(sc$c), c(1, 0, 0, 0))
  g <- (kw_F %*% solve(diag(4) - kw_U))[1, ]
  expect_equal(unname(sc$d), g / g[1])
  expect_equal(repro_dispersion(kw_U, matF = kw_F, type = "stage"), 0)

  # Tc and Va agree with brute-force summation of phi_a
  phi <- numeric(3000)
  P <- diag(4)
  for (a in seq_along(phi)) {
    phi[a] <- (kw_F %*% P)[1, 1] / sc$R0
    P <- P %*% kw_U
  }
  ages <- seq_along(phi)
  expect_equal(sum(phi), 1)
  Tc <- gen_time(kw_U, matF = kw_F, method = "stable_cohort")
  expect_equal(Tc, sum(ages * phi))
  expect_equal(
    repro_dispersion(kw_U, matF = kw_F, type = "age"),
    sum(ages^2 * phi) - sum(ages * phi)^2
  )

  # Steiner et al. report Tc = 32.2 with age counted from 0; we count from 1
  expect_equal(Tc - 1, 32.2, tolerance = 1e-3)
  expect_equal(
    Tc - 1,
    gen_time(kw_U, matF = kw_F, method = "cohort", lx_crit = 1e-12,
      xmax = 5000),
    tolerance = 1e-6
  )

  # r = 0.025, and both approximations are close to it
  r <- log(max(Re(eigen(kw_A)$values)))
  expect_equal(r, 0.025, tolerance = 0.01)
  r1 <- growth_approx(kw_U, matF = kw_F, order = 1)
  r2 <- growth_approx(kw_U, matF = kw_F, order = 2)
  expect_lt(abs(r2 - r), abs(r1 - r))
  expect_lt(abs(r2 - r), 5e-4)
})

test_that("growth_approx error is third order in log(R0), with Vs needed", {
  # a life cycle with two newborn stages that differ in their timing, so that
  # stage dispersion is non-zero
  U <- matrix(0, 5, 5)
  U[1, 1] <- 0.3
  U[3, 2] <- 0.9
  U[4, 3] <- 0.9
  U[5, 4] <- 0.9
  U[5, 5] <- 0.5
  F <- matrix(0, 5, 5)
  F[2, 1] <- 0.8
  F[1, 5] <- 1.2
  F <- F / stable_cohort(U, matF = F)$R0

  expect_true(abs(repro_dispersion(U, matF = F, type = "stage")) > 1)

  err <- function(s, with_vs = TRUE) {
    Fs <- F * exp(s)
    r <- log(max(Re(eigen(U + Fs)$values)))
    if (with_vs) {
      growth_approx(U, matF = Fs) - r
    } else {
      sc <- stable_cohort(U, matF = Fs)
      log(sc$R0) / sc$Tc + sc$Va * log(sc$R0)^2 / (2 * sc$Tc^3) - r
    }
  }
  # halving log(R0) divides the error by ~8 with Vs, but only ~4 without
  expect_equal(err(0.1) / err(0.05), 8, tolerance = 0.1)
  expect_equal(err(0.1, FALSE) / err(0.05, FALSE), 4, tolerance = 0.1)
})

test_that("stable cohort functions handle inputs and fail gracefully", {
  expect_equal(
    repro_dispersion(mat_u, matF = mat_f),
    repro_dispersion(mat_u, matR = mat_f)
  )
  expect_equal(
    growth_approx(mat_u, matF = mat_f, matC = mat_c),
    growth_approx(mat_u, matR = mat_f + mat_c)
  )
  expect_length(repro_dispersion(mat_u, matF = mat_f, type = "stage"), 1L)

  expect_identical(repro_dispersion(mat_u_singular, matF = mat_f), NA_real_)
  expect_identical(growth_approx(mat_u_singular, matF = mat_f), NA_real_)
  expect_identical(
    gen_time(mat_u_singular, matF = mat_f, method = "stable_cohort"),
    NA_real_
  )

  expect_error(repro_dispersion(mat_u))
  expect_error(repro_dispersion(mat_u, matF = mat_f, type = "size"))
  expect_error(growth_approx(mat_u, matF = mat_f, order = 3))
  expect_error(growth_approx(mat_u_na, matF = mat_f))
  expect_error(suppressWarnings(growth_approx(mat_u, matF = mat_f_zero)))
})
