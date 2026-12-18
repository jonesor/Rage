#' Calculate mean and variance of lifetime reproductive output from a matrix
#' population model
#'
#' Applies Markov chain approaches to obtain the mean and variance of lifetime
#' reproductive output (LRO, also called lifetime reproductive success) among
#' individuals that share identical vital rates, following Steiner &
#' Tuljapurkar (2012). The variance arises solely from chance differences in
#' the sequence of stages that individuals pass through and in when they die
#' ("dynamic heterogeneity" or individual stochasticity). It therefore provides
#' a neutral null expectation against which observed variation in reproductive
#' success can be compared.
#'
#' @param matU The survival component of a MPM (i.e., a square projection matrix
#'   reflecting survival-related transitions; e.g., progression, stasis, and
#'   retrogression). Optionally with named rows and columns indicating the
#'   corresponding life stage names.
#' @param matR The reproductive component of a MPM (i.e., a square projection
#'   matrix only reflecting transitions due to reproduction; either sexual,
#'   clonal, or both). If \code{matR} is supplied, \code{matF} and \code{matC}
#'   are ignored. Otherwise, \code{matR} is constructed by summing \code{matF}
#'   and \code{matC}.
#' @param matF The matrix reflecting sexual reproduction. If provided without
#'   \code{matC}, \code{matC} is assumed to be a zero matrix. If \code{matR} is
#'   provided, this argument is ignored.
#' @param matC The matrix reflecting clonal (asexual) reproduction. If provided
#'   without \code{matF}, \code{matF} is assumed to be a zero matrix. If
#'   \code{matR} is provided, this argument is ignored.
#' @param mixdist A vector with a length equal to the dimension of the MPM
#'   defining how the function should average the output over the possible
#'   starting states. If this argument is used, `start` must be set to `NULL`.
#'   See \code{\link{life_expect_mean}} for details.
#' @param start The index (or stage name) of the first stage of the life cycle
#'   which the user considers to be the beginning of life. Defaults to \code{1}.
#'   If set to `NULL` the function returns values for each of the stages of the
#'   MPM.
#'
#' @details
#' Let \eqn{\mathbf{N} = (\mathbf{I} - \mathbf{U})^{-1}} be the fundamental
#' matrix and \eqn{\mathbf{f}} the vector of column sums of \code{matR} (the
#' expected number of offspring, of any stage, produced in one time step by an
#' individual in each stage). For an individual starting in stage \eqn{i}, mean
#' LRO is \eqn{E(R_i) = \mathbf{f}^\top \mathbf{N} \mathbf{e}_i} and the second
#' moment is \eqn{E(R_i^2) = \mathbf{f}^\top (2\mathbf{N} - \mathbf{I})
#' \mathbf{G} \mathbf{N} \mathbf{e}_i}, where \eqn{\mathbf{G}} is a diagonal
#' matrix with \eqn{\mathbf{f}} on the diagonal (Steiner & Tuljapurkar 2012,
#' Table 2). The variance is \eqn{E(R_i^2) - E(R_i)^2}.
#'
#' These formulas treat the number of offspring produced by an individual in a
#' given stage as fixed (equal to its expectation). Variation in offspring
#' number among individuals in the same stage (e.g. Poisson or Bernoulli
#' reproduction) would add further variance, so the values returned are a lower
#' bound on the variance expected from individual stochasticity (see van Daalen
#' & Caswell 2017).
#'
#' Note that \code{lifetime_repro_mean} counts offspring of all stages. It
#' therefore differs from \code{\link{net_repro_rate}} with
#' \code{method = "start"}, which counts only offspring born into the starting
#' stage, and from \code{net_repro_rate} with \code{method = "generation"}, which
#' is the per-generation growth rate.
#'
#' @return For \code{lifetime_repro_mean}, the mean, and for
#'   \code{lifetime_repro_var}, the variance, of lifetime reproductive output.
#'   Returns a single value when \code{start} is a single stage or when
#'   \code{mixdist} is used, or a named vector with one value per starting stage
#'   when \code{start = NULL}. If \code{matU} is singular (often indicating
#'   infinite life expectancy), returns \code{NA}.
#'
#' @author Owen R. Jones <jones@@biology.sdu.dk>
#'
#' @family life history traits
#'
#' @references Steiner, U. K. & Tuljapurkar, S. 2012. Neutral theory for life
#'   histories and individual variability in fitness components. Proceedings of
#'   the National Academy of Sciences 109 (12): 4684-4689.
#'   <doi:10.1073/pnas.1018096109>
#'
#'   van Daalen, S. F. & Caswell, H. 2017. Lifetime reproductive output:
#'   individual stochasticity, variance, and sensitivity analysis. Theoretical
#'   Ecology 10: 355-374. <doi:10.1007/s12080-017-0335-2>
#'
#' @examples
#' data(mpm1)
#'
#' # mean and variance of lifetime reproductive output from stage 1
#' lifetime_repro_mean(matU = mpm1$matU, matF = mpm1$matF)
#' lifetime_repro_var(matU = mpm1$matU, matF = mpm1$matF)
#'
#' # coefficient of variation
#' sqrt(lifetime_repro_var(matU = mpm1$matU, matF = mpm1$matF)) /
#'   lifetime_repro_mean(matU = mpm1$matU, matF = mpm1$matF)
#'
#' # from each starting stage
#' lifetime_repro_mean(matU = mpm1$matU, matF = mpm1$matF, start = NULL)
#'
#' # averaged over a mixing distribution of starting stages
#' lifetime_repro_var(
#'   matU = mpm1$matU, matF = mpm1$matF,
#'   mixdist = c(0, 0.5, 0.5, 0, 0), start = NULL
#' )
#'
#' @rdname lifetime_repro
#' @export lifetime_repro_mean
lifetime_repro_mean <- function(matU, matR = NULL, matF = NULL, matC = NULL,
                                mixdist = NULL, start = 1L) {
  m <- lifetime_repro_moments(matU, matR, matF, matC, mixdist, start)
  if (anyNA(m$mean_z) && length(m$mean_z) == 1L) {
    return(NA_real_)
  }
  lifetime_repro_output(m$mean_z, mixdist, m$start)
}

#' @rdname lifetime_repro
#' @export lifetime_repro_var
lifetime_repro_var <- function(matU, matR = NULL, matF = NULL, matC = NULL,
                               mixdist = NULL, start = 1L) {
  m <- lifetime_repro_moments(matU, matR, matF, matC, mixdist, start)
  if (anyNA(m$mean_z) && length(m$mean_z) == 1L) {
    return(NA_real_)
  }

  var_z <- m$second_z - m$mean_z^2

  if (!is.null(mixdist)) {
    # variance within trajectories plus variance among starting stages
    var_within <- sum(var_z * mixdist)
    var_between <- sum(m$mean_z^2 * mixdist) - sum(m$mean_z * mixdist)^2
    return(var_within + var_between)
  }

  lifetime_repro_output(var_z, mixdist = NULL, m$start)
}


#' @noRd
lifetime_repro_moments <- function(matU, matR, matF, matC, mixdist, start) {
  matR <- process_fertility_inputs(matR, matF, matC)
  if (is.null(matR)) {
    stop("At least one of matR, matF or matC must be provided.\n",
      call. = FALSE
    )
  }

  if (!is.null(mixdist) && !is.null(start)) {
    stop(strwrap(prefix = " ", initial = "", "You cannot apply the mixing
    distribution and also specify a starting state. Set start = NULL when
    using mixdist."), call. = FALSE)
  }

  checkValidMat(matU, warn_surv_issue = TRUE)
  checkValidMat(matR, warn_all_zero = FALSE)
  if (!identical(dim(matU), dim(matR))) {
    stop("matU and matR must have the same dimensions.\n", call. = FALSE)
  }
  if (!is.null(mixdist) && length(mixdist) != ncol(matU)) {
    stop("mixdist must have length equal to the dimension of matU.\n",
      call. = FALSE
    )
  }

  if (!is.null(start)) {
    checkValidStartLife(start, matU)
    if (is.character(start)) {
      start <- match(start, colnames(matU))
    }
  }

  matDim <- nrow(matU)
  N <- try(solve(diag(matDim) - matU), silent = TRUE)
  if (inherits(N, "try-error")) {
    return(list(mean_z = NA_real_, second_z = NA_real_, start = start))
  }

  f <- colSums(matR)
  mean_z <- as.vector(f %*% N)
  second_z <- as.vector(f %*% (2 * N - diag(matDim)) %*% diag(f, matDim) %*% N)
  names(mean_z) <- names(second_z) <- colnames(matU)

  list(mean_z = mean_z, second_z = second_z, start = start)
}

#' @noRd
lifetime_repro_output <- function(x, mixdist, start) {
  if (!is.null(mixdist)) {
    return(sum(x * mixdist))
  }
  if (!is.null(start)) {
    return(unname(x[start]))
  }
  x
}
