#' Reproductive dispersion and the approximation of population growth rate from
#' a stable cohort
#'
#' @description
#' Steiner et al. (2014) generalised the classic Dublin-Lotka result, \eqn{r
#' \approx \log(R_0)/T_c}, to stage-structured populations. Their approach is
#' built around the \emph{stable cohort}: the unique stage structure of newborns
#' whose descendant generations grow by exactly \eqn{R_0} per generation.
#'
#' \code{repro_dispersion} calculates how spread out a stable cohort's
#' reproduction is, either across ages (\code{type = "age"}, \eqn{V_a}) or
#' across the stage structure of the offspring (\code{type = "stage"},
#' \eqn{V_s}).
#'
#' \code{growth_approx} approximates the population growth rate \eqn{r =
#' \log(\lambda)} from the level (\eqn{R_0}), timing (\eqn{T_c}) and dispersion
#' (\eqn{V_a}, \eqn{V_s}) of reproduction. The approximation shows how these
#' components of the life history combine to determine fitness.
#'
#' The cohort generation time \eqn{T_c} is available from
#' \code{\link{gen_time}} with \code{method = "stable_cohort"}.
#'
#' @inheritParams lifetime_repro
#' @param type Either \code{"age"} (the default) for the age dispersion of
#'   reproduction, \eqn{V_a}, or \code{"stage"} for the stage dispersion,
#'   \eqn{V_s}.
#' @param order Either \code{2} (the default) or \code{1}. With \code{order = 1}
#'   the approximation is \eqn{\log(R_0)/T_c}. With \code{order = 2} it
#'   includes the dispersion terms.
#'
#' @details
#' Following Steiner et al. (2014), the generation matrix is \eqn{\mathbf{A}_0 =
#' \mathbf{R}\mathbf{N}}, where \eqn{\mathbf{N} = (\mathbf{I} -
#' \mathbf{U})^{-1}}. Its dominant eigenvalue is \eqn{R_0}, its right
#' eigenvector \eqn{\mathbf{c}} (scaled to sum to 1) is the stage structure of
#' the stable cohort, and its left eigenvector \eqn{\mathbf{d}} (scaled so that
#' \eqn{\mathbf{d}^\top \mathbf{c} = 1}) is the generational reproductive value.
#'
#' The fraction of a stable cohort's reproduction occurring at age \eqn{a} is
#' \eqn{\phi_a = \mathbf{d}^\top \mathbf{R} \mathbf{U}^{a-1} \mathbf{c} / R_0}
#' for \eqn{a = 1, 2, \dots}. Then \eqn{T_c = \sum_a a \phi_a}, \eqn{\mu_2 =
#' \sum_a a^2 \phi_a} and \eqn{V_a = \mu_2 - T_c^2}. For a stage-only MPM these
#' sums have closed forms (\eqn{\sum_a a \mathbf{U}^{a-1} = \mathbf{N}^2} and
#' \eqn{\sum_a a^2 \mathbf{U}^{a-1} = (\mathbf{I} + \mathbf{U})\mathbf{N}^3}), so
#' no truncation is needed.
#'
#' The stage dispersion is \eqn{V_s = \mathbf{d}^\top \mathbf{B}_1 \mathbf{H}
#' \mathbf{B}_1 \mathbf{c} - T_c^2}, where \eqn{\mathbf{B}_1 = \mathbf{R}
#' \mathbf{N}^2 / R_0}, \eqn{\mathbf{Z} = \mathbf{c}\mathbf{d}^\top} and
#' \eqn{\mathbf{H} = (\mathbf{I} - [\mathbf{A}_0/R_0 - \mathbf{Z}])^{-1}}.
#' \eqn{V_s} is zero when all parents produce offspring with the same stage
#' distribution (e.g. a single newborn stage). It can be positive or negative,
#' and becomes important when parents of different ages or stages produce
#' different kinds of offspring (e.g. different sizes, or in different patches).
#'
#' The approximation of growth rate is
#' \deqn{r \approx \frac{\log R_0}{T_c} + \frac{(V_a + 2 V_s)(\log
#' R_0)^2}{2 T_c^3},}
#' with an error of order \eqn{(\log R_0)^3}. It is therefore accurate when
#' \eqn{R_0} is close to 1.
#'
#' Age is counted from 1, so that offspring produced in an individual's first
#' projection interval are produced at age 1 (\eqn{\mathbf{U}^0 = \mathbf{I}}).
#' This is the convention under which the approximation above holds exactly to
#' second order for the projection matrix \eqn{\mathbf{U} + \mathbf{R}}. It
#' means that, for MPMs with a single newborn stage, \eqn{T_c} is one time step
#' larger than \code{gen_time(method = "cohort")}, which counts age from 0. The
#' dispersion \eqn{V_a} does not depend on this choice.
#'
#' @return For \code{repro_dispersion}, the age or stage dispersion of
#'   reproduction (in squared units of the projection interval). For
#'   \code{growth_approx}, the approximate population growth rate on the
#'   logarithmic scale (\eqn{r}, so that \eqn{\lambda \approx e^r}). If
#'   \code{matU} is singular (often indicating infinite life expectancy),
#'   returns \code{NA}.
#'
#' @author Owen R. Jones <jones@@biology.sdu.dk>
#'
#' @family life history traits
#'
#' @references Steiner, U. K., Tuljapurkar, S. & Coulson, T. 2014. Generation
#'   time, net reproductive rate, and growth in stage-age-structured
#'   populations. The American Naturalist 183 (6): 771-783.
#'   <doi:10.1086/675894>
#'
#'   Dublin, L. I. & Lotka, A. J. 1925. On the true rate of natural increase.
#'   Journal of the American Statistical Association 20: 305-339.
#'
#' @examples
#' data(mpm1)
#'
#' repro_dispersion(matU = mpm1$matU, matF = mpm1$matF, type = "age")
#' repro_dispersion(matU = mpm1$matU, matF = mpm1$matF, type = "stage")
#'
#' # compare approximations with the true value of r
#' growth_approx(matU = mpm1$matU, matF = mpm1$matF, order = 1)
#' growth_approx(matU = mpm1$matU, matF = mpm1$matF, order = 2)
#' log(popdemo::eigs(mpm1$matU + mpm1$matF, what = "lambda"))
#'
#' @rdname stable_cohort
#' @export repro_dispersion
repro_dispersion <- function(matU, matR = NULL, matF = NULL, matC = NULL,
                             type = c("age", "stage")) {
  type <- match.arg(type)
  sc <- stable_cohort(matU, matR, matF, matC)
  if (is.null(sc)) {
    return(NA_real_)
  }
  switch(type,
    "age" = sc$Va,
    "stage" = sc$Vs
  )
}

#' @rdname stable_cohort
#' @export growth_approx
growth_approx <- function(matU, matR = NULL, matF = NULL, matC = NULL,
                          order = 2) {
  if (length(order) != 1L || !order %in% c(1, 2)) {
    stop("Argument order must be 1 or 2.\n", call. = FALSE)
  }
  sc <- stable_cohort(matU, matR, matF, matC)
  if (is.null(sc)) {
    return(NA_real_)
  }
  logR0 <- log(sc$R0)
  r1 <- logR0 / sc$Tc
  if (order == 1) {
    return(r1)
  }
  r1 + (sc$Va + 2 * sc$Vs) * logR0^2 / (2 * sc$Tc^3)
}


#' Properties of the stable cohort (Steiner et al. 2014)
#'
#' Returns NULL if matU is singular.
#' @noRd
stable_cohort <- function(matU, matR = NULL, matF = NULL, matC = NULL) {
  matR <- process_fertility_inputs(matR, matF, matC)
  if (is.null(matR)) {
    stop("At least one of matR, matF or matC must be provided.\n",
      call. = FALSE
    )
  }
  checkValidMat(matU, warn_surv_issue = TRUE)
  checkValidMat(matR)
  if (!identical(dim(matU), dim(matR))) {
    stop("matU and matR must have the same dimensions.\n", call. = FALSE)
  }

  matDim <- nrow(matU)
  I <- diag(matDim)
  N <- try(solve(I - matU), silent = TRUE)
  if (inherits(N, "try-error")) {
    return(NULL)
  }

  A0 <- matR %*% N

  eig_r <- eigen(A0)
  i_r <- which.max(Re(eig_r$values))
  R0 <- Re(eig_r$values[i_r])
  if (R0 <= 0) {
    stop("The net reproductive rate is zero; the stable cohort is undefined.\n",
      call. = FALSE
    )
  }
  cvec <- Re(eig_r$vectors[, i_r])
  cvec <- cvec / sum(cvec)

  eig_l <- eigen(t(A0))
  dvec <- Re(eig_l$vectors[, which.max(Re(eig_l$values))])
  dvec <- dvec / sum(dvec * cvec)

  N2 <- N %*% N
  B1 <- matR %*% N2 / R0
  Tc <- drop(dvec %*% B1 %*% cvec)
  mu2 <- drop(dvec %*% matR %*% (I + matU) %*% N2 %*% N %*% cvec) / R0
  Va <- mu2 - Tc^2

  Z <- cvec %*% t(dvec)
  H <- solve(I - (A0 / R0 - Z))
  Vs <- drop(dvec %*% B1 %*% H %*% B1 %*% cvec) - Tc^2

  names(cvec) <- names(dvec) <- colnames(matU)

  list(R0 = R0, Tc = Tc, mu2 = mu2, Va = Va, Vs = Vs, c = cvec, d = dvec)
}
