test_that("entropy_traj behaves at its limits", {
  # deterministic cycle through three stages: one trajectory, zero entropy
  cyc <- rbind(c(0, 0, 1), c(1, 0, 0), c(0, 1, 0))
  expect_equal(entropy_traj(cyc), 0)
  expect_equal(entropy_traj(cyc * 0.9), 0)

  # equal chance of moving to any stage: maximum entropy
  unif <- matrix(1 / 4, 4, 4)
  expect_equal(entropy_traj(unif), 1)
  expect_equal(entropy_traj(unif, scaled = FALSE), log(4))
  # survival scaling does not change transitions conditional on survival
  expect_equal(entropy_traj(unif * 0.8), 1)
})

test_that("two-stage results match analytical expressions", {
  # Tuljapurkar et al. (2009), Table 4
  p11 <- 0.7
  p22 <- 0.4
  psi <- rbind(c(p11, 1 - p22), c(1 - p11, p22))

  pi1 <- (1 - p22) / (2 - p11 - p22)
  h <- function(p) -(p * log(p) + (1 - p) * log(1 - p))
  H <- pi1 * h(p11) + (1 - pi1) * h(p22)
  expect_equal(entropy_traj(psi, scaled = FALSE), H)
  expect_equal(entropy_traj(psi), H / log(2))

  expect_equal(persistence_time(psi), -1 / log(abs(p11 + p22 - 1)))
  expect_equal(residence_time(psi), 1 / (1 - c(p11, p22)))

  # for a stochastic matrix, the two conditioning methods agree
  expect_equal(
    entropy_traj(psi, conditioning = "one_step"),
    entropy_traj(psi)
  )
  expect_equal(
    persistence_time(psi, conditioning = "one_step"),
    persistence_time(psi)
  )
})

test_that("long-run conditioning weights stages by survival prospects", {
  # stage 2 has much lower survival; conditioning on long-run survival makes
  # transitions into it less likely than conditioning on one step
  U <- rbind(c(0.45, 0.2), c(0.45, 0.1))
  ct_long <- cond_transitions(U, "long_run")
  ct_one <- cond_transitions(U, "one_step")
  expect_equal(colSums(ct_long$R), c(1, 1))
  expect_lt(ct_long$R[2, 1], ct_one$R[2, 1])
})

test_that("transient and unreachable stages are handled", {
  # transient juvenile stage (1) excluded from K and from persistence
  U <- rbind(
    c(0.2, 0, 0),
    c(0.5, 0.5, 0.4),
    c(0, 0.4, 0.5)
  )
  ct <- cond_transitions(U, "long_run")
  expect_equal(ct$recurrent, c(FALSE, TRUE, TRUE))
  expect_equal(entropy_traj(U), entropy_traj(U[2:3, 2:3]))
  expect_equal(persistence_time(U), persistence_time(U[2:3, 2:3]))

  # killer whale: the post-reproductive stage has the highest survival, so
  # long-run conditioning places everyone there
  kw_U <- rbind(
    c(0, 0, 0, 0),
    c(0.9775, 0.9111, 0, 0),
    c(0, 0.0736, 0.9534, 0),
    c(0, 0, 0.0452, 0.9804)
  )
  expect_equal(entropy_traj(kw_U), 0)
  expect_equal(unname(residence_time(kw_U)[4]), Inf)
  # restricting to pre-reproductive and reproductive stages: mature females
  # never leave the mature stage, so there is a single recurrent stage
  expect_equal(entropy_traj(kw_U[1:3, 1:3]), 0)
  expect_equal(persistence_time(kw_U[1:3, 1:3]), 0)

  # with lower post-reproductive survival, that stage cannot reach the
  # reproductive part of the life cycle and is excluded
  kw_U2 <- kw_U
  kw_U2[4, 4] <- 0.5
  expect_true(is.na(residence_time(kw_U2)[4]))
  expect_equal(
    unname(residence_time(kw_U2)[1:3]),
    unname(residence_time(kw_U[1:3, 1:3]))
  )
})

test_that("dynamic heterogeneity functions fail gracefully", {
  expect_error(entropy_traj(mat_u_na))
  expect_error(entropy_traj(mat_u, conditioning = "forever"))
  expect_error(suppressWarnings(persistence_time(mat_u_zero)))
  U0 <- mat_u
  U0[, 4] <- 0
  expect_error(entropy_traj(U0, conditioning = "one_step"))
  expect_warning(entropy_traj(mat_u_survissue))

  expect_length(entropy_traj(mat_u), 1L)
  expect_length(persistence_time(mat_u), 1L)
  expect_length(residence_time(mat_u), 4L)
  expect_named(residence_time(mat_u_named), colnames(mat_u_named))
})
