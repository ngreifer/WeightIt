#' Energy Balancing
#' @name method_energy
#' @usage NULL
#'
#' @description
#' This page explains the details of estimating weights using
#' energy balancing by setting `method = "energy"` in the call to [weightit()]
#' or [weightitMSM()]. This method can be used with binary, multi-category, and
#' continuous treatments, as well as for estimating censoring weights.
#'
#' In general, this method relies on estimating weights by minimizing an energy
#' statistic related to covariate balance. For binary and multi-category
#' treatments, this is the energy distance, which is a multivariate distance
#' between distributions, between the treatment groups. For continuous treatments,
#' this is the sum of the distance covariance between the treatment variable and
#' the covariates and the energy distances between the treatment and covariates
#' in the weighted sample and their distributions in the original sample. This
#' method relies on code written for \pkg{WeightIt} using \pkgfun{osqp}{osqp}
#' from the \CRANpkg{osqp} package to perform the optimization. This method may
#' be slow or memory-intensive for large datasets.
#'
#' ## Binary Treatments
#'
#' For binary treatments, this method estimates the weights using `osqp()` using
#' formulas described by Huling and Mak (2024). The following estimands are
#' allowed: ATE, ATT, and ATC.
#'
#' ## Multi-Category Treatments
#'
#' For multi-category treatments, this method estimates the weights using
#' `osqp()` using formulas described by Huling and Mak (2024). The following
#' estimands are allowed: ATE, ATT, and ATC.
#'
#' ## Continuous Treatments
#'
#' For continuous treatments, this method estimates the weights using `osqp()`
#' using formulas described by Huling, Greifer, and Chen (2024).
#'
#' ## Censoring Weights
#'
#' For censoring weights, requested by wrapping the censoring indicator in [.cens()], the energy distance minimized is that between the weighted units still under observation and the full at-risk sample (censored and uncensored combined), rather than that between two treatment groups. Weights are estimated for the units still under observation only; the censored units receive a weight of 0. `improved` does not apply, as only one group is weighted.
#'
#' ## Longitudinal Treatments
#'
#' For longitudinal treatments, the weights are the product of the weights
#' estimated at each time point. This method is not guaranteed to yield optimal
#' balance at each time point. **NOTE: the use of energy balancing with longitudinal treatments has not been validated!** Because of this, [weightitMSM()] errors when this method is
#' requested; set `weightit.force = TRUE` to bypass that error.
#'
#' ## Sampling Weights
#'
#' Sampling weights are supported through `s.weights` in all scenarios.
#'
#' ## Missing Data
#'
#' In the presence of missing data, the following value(s) for `missing` are
#' allowed:
#'     \describe{
#'       \item{`"ind"` (default)}{
#'         First, for each variable with missingness, a new missingness indicator variable is created which takes the value 1 if the original covariate is `NA` and 0 otherwise. The missingness indicators are added to the model formula as main effects. The missing values in the covariates are then replaced with the covariate medians (this value is arbitrary and does not affect estimation). The weight estimation then proceeds with this new formula and set of covariates. The covariates output in the resulting `weightit` object will be the original covariates with the `NA`s.
#'       }
#'     }
#'
#' ## M-estimation
#'
#' M-estimation is not supported.
#'
#' @section Additional Arguments:
#'
#' The following additional arguments can be specified:
#'
#' \describe{
#'   \item{`dist.mat`}{the name of the method used to compute the distance matrix of the covariates or the numeric distance matrix itself. Allowable options include `"scaled_euclidean"` for the Euclidean (L2) distance on the scaled covariates (the default), `"mahalanobis"` for the Mahalanobis distance, and `"euclidean"` for the raw Euclidean distance. Abbreviations allowed. Note that some user-supplied distance matrices can cause the R session to abort due to a bug within \pkg{osqp}, so this argument should be used with caution. A distance matrix must be a square, symmetric, numeric matrix with zeros along the diagonal and a row and column for each unit. Can also be supplied as the output of a call to [dist()]. A supplied distance matrix that is not of negative type (e.g., the Chebyshev distance) makes the optimization problem nonconvex, in which case the optimization may fail; see *Convexity* in Details.}
#'   \item{`lambda`}{a positive numeric scalar used to penalize the square of the weights. The penalty added to the loss function is `lambda` times half the sum of the squared normalized weights, \eqn{(s_i w_i / n_g)^2}, where \eqn{s_i} is the sampling weight of unit \eqn{i} and \eqn{n_g} is the size of its treatment group (or of the sample, for continuous treatments). Higher values favor weights with less variability. A negative value requests the smallest penalty that makes the problem convex; because the problem is already convex unless a distance matrix supplied to `dist.mat` or `treat.dist.mat` is not of negative type (see *Convexity* in Details), a negative value is otherwise set to 0 with a warning. Note this is distinct from the lambda value described in Huling and Mak (2024), which penalizes the complexity of individual treatment rules rather than the weights, but does correspond to lambda from Huling et al. (2024). Default is .0001, which is essentially 0.}
#'   \item{`moments`}{`integer`; the highest power of each covariate to be balanced. For example, if `moments = 3`, each covariate, its square, and its cube will be balanced. Can also be a named vector with a value for each covariate (e.g., `moments = c(x1 = 2, x2 = 4)`). Values greater than 1 for categorical covariates are ignored. Default is 0 to impose no constraint on balance.}
#'   \item{`int`}{`logical`; whether first-order interactions of the covariates are to be balanced. Default is `FALSE`.}
#'   \item{`tols`}{when `moments` is positive, a number corresponding to the maximum allowed standardized mean difference (for binary and multi-category treatments) or treatment-covariate correlation (for continuous treatments) allowed. Default is 0. Ignored when `moments = 0`.}
#'   \item{`min.w`}{the minimum allowable weight. Negative values (including `-Inf`) are allowed. Default is `1e-8`.}
#' }
#'
#' For binary and multi-category treatments, the following additional arguments can be specified:
#'   \describe{
#'     \item{`improved`}{`logical`; whether to use the improved energy balancing weights as described by Huling and Mak (2024) when `estimand = "ATE"`. This involves optimizing balance not only between each treatment group and the overall sample, but also between each pair of treatment groups. Huling and Mak (2024) found that the improved energy balancing weights generally outperformed standard energy balancing. Default is `TRUE`; set to `FALSE` to use the standard energy balancing weights instead (not recommended).}
#'     \item{`quantile`}{a named list of quantiles (values between 0 and 1) for each continuous covariate, which are used to create additional variables that when balanced ensure balance on the corresponding quantile of the variable. For example, setting `quantile = list(x1 = c(.25, .5, .75))` ensures the 25th, 50th, and 75th percentiles of `x1` in each treatment group will be balanced in the weighted sample. Can also be a single number (e.g., `.5`) or a vector (e.g., `c(.25, .5, .75)`) to request the same quantile(s) for all continuous covariates.
#'     }
#'   }
#'
#' For continuous treatments, the following additional arguments can be specified:
#'
#'   \describe{
#'     \item{`d.moments`}{
#'       The number of moments of the treatment and covariate distributions that are constrained to be the same in the weighted sample as in the original sample. For example, setting `d.moments = 3` ensures that the mean, variance, and skew of the treatment and covariates are the same in the weighted sample as in the unweighted sample. `d.moments` should be greater than or equal to `moments` and will be automatically set accordingly if not (or if not specified).
#'     }
#'     \item{`dimension.adj`}{
#'       `logical`; whether to include the dimensionality adjustment described by Huling et al. (2024). If `TRUE`, the default, the energy distance for the covariates is weighted \eqn{\sqrt{p}} times as much as the energy distance for the treatment, where \eqn{p} is the number of covariates. If `FALSE`, the two energy distances are given equal weights. Default is `TRUE`.
#'     }
#'     \item{`treat.dist.mat`}{
#'       the numeric distance matrix of the treatment, playing the same role for the treatment that `dist.mat` plays for the covariates. If unspecified, the Euclidean distance on the treatment scaled by its weighted standard deviation is used. Must be a square, symmetric, numeric matrix with zeros along the diagonal and a row and column for each unit; can also be supplied as the output of a call to [dist()]. As with `dist.mat`, some user-supplied matrices can cause the R session to abort due to a bug within \pkg{osqp}, so this argument should be used with caution.
#'     }
#'   }
#'
#' The `moments` argument functions differently for `method = "energy"` from
#' how it does with other methods. When unspecified or set to zero, energy
#' balancing weights are estimated as described by Huling and Mak (2024) for
#' binary and multi-category treatments or by Huling et al. (2024) for
#' continuous treatments. When `moments` is set to an integer larger than 0,
#' additional balance constraints on the requested moments of the covariates
#' are also included, guaranteeing exact moment balance on these covariates
#' while minimizing the energy distance of the weighted sample. For binary and
#' multi-category treatments, this involves exact balance on the means of the
#' entered covariates; for continuous treatments, this involves exact balance
#' on the treatment-covariate correlations of the entered covariates. The constraint on exact balance can be relaxed using the `tols` argument.
#'
#' Any other arguments will be passed to \pkgfun{osqp}{osqpSettings}. Some defaults differ from those in `osqpSettings()`; see *Reproducibility* section.
#'
#' @section Additional Outputs:
#'
#' \describe{
#'   \item{`obj`}{When `include.obj = TRUE`, the output of the call to \pkgfun{osqp}{solve_osqp}, which contains the dual variables and convergence information.
#'   }
#' }
#'
#' @details
#' Energy balancing is a method of estimating weights using
#' optimization without a propensity score. The weights are the solution to a
#' constrained quadratic optimization problem where the objective function
#' concerns covariate balance as measured by the energy distance and (for
#' continuous treatments) the distance covariance.
#'
#' Energy balancing for binary and multi-category treatments involves minimizing
#' the energy distance between the treatment groups and between each treatment
#' group and a target group (e.g., the full sample for the ATE). The energy
#' distance is a scalar measure of the difference between two multivariate
#' distributions and is equal to 0 when the two distributions are identical.
#'
#' Energy balancing for continuous treatments involves minimizing the distance
#' covariance between the treatment and the covariates; the distance covariance
#' is a scalar measure of the association between two (possibly multivariate)
#' distributions that is equal to 0 when the two distributions are independent.
#' In addition, the energy distances between the treatment and covariate
#' distributions in the weighted sample and the treatment and covariate
#' distributions in the original sample are minimized.
#'
#' The primary benefit of energy balancing is that all features of the covariate
#' distribution are balanced, not just means, unlike with other optimization-based
#' methods like entropy balancing. Still, it is possible to add additional
#' balance constraints to require balance on individual terms using the
#' `moments` argument, as with entropy balancing. Energy balancing can
#' sometimes yield weights with high variability; the `lambda` argument can be
#' supplied to penalize highly variable weights to increase the effective sample
#' size at the expense of balance.
#'
#' ## Convexity
#'
#' The energy distance and the distance covariance are quadratic functions of the
#' weights. Written in terms of the distances between units, the matrix of the
#' quadratic program has negative eigenvalues, so the problem appears not to be
#' convex, and \pkg{osqp}, which requires a positive semidefinite matrix, often
#' failed to find the weights, especially when sampling weights were supplied.
#' Because the weights in each treatment group are constrained to sum to a fixed
#' value, the distances can be replaced by their double-centered versions (i.e.,
#' with the row and column means subtracted and the grand mean added) without
#' changing the solution. When the distance is Euclidean, possibly after a linear
#' transformation of the covariates (as it is for all allowable values of
#' `dist.mat`), the resulting matrix is positive semidefinite, and the problem is
#' convex. This formulation was derived by Jared Huling. It yields the same
#' weights as the uncentered formulation used in previous versions whenever that
#' one converged, up to the tolerance of the optimizer. Because the objective can
#' be nearly flat near its minimum, especially in large samples with a small
#' `lambda`, weights that differ noticeably can still have essentially the same
#' value of the objective and the same balance.
#'
#' The double-centered distances are always used with the allowable values of
#' `dist.mat` and `treat.dist.mat`. When a distance matrix is supplied to either
#' argument, they are used only if the distance is of negative type (e.g., the
#' Euclidean or Manhattan distance), which is checked using its eigenvalues;
#' otherwise, the uncentered distances are used, as in previous versions, and the
#' optimization may fail to converge.
#'
#' ## Reproducibility
#'
#' Although there are no stochastic components to the optimization, \pkg{osqp}
#' by default updates the optimization based on how long the optimization has
#' been running, which will vary across runs even when a seed is set and no
#' parameters have been changed. See the discussion
#' [here](https://github.com/osqp/osqp-r/issues/19) for more details. To ensure
#' reproducibility by default, `adaptive_rho_interval` is set to 50, which fixes
#' the update schedule at a set number of iterations. See
#' \pkgfun{osqp}{osqpSettings} for details.
#'
#' @note
#' Sometimes the optimization can fail to converge, in which case a warning
#' will be displayed. This is uncommon unless the constraints requested by
#' `moments`, `int`, or `quantile` cannot all be satisfied (e.g., in small
#' samples) or a distance matrix supplied to `dist.mat` is not of negative type
#' (see *Convexity* in Details). Because the optimization is
#' deterministic (see the *Reproducibility* section above), re-fitting without
#' changing anything will reproduce the failure; increasing `max_iter` or changing
#' `adaptive_rho_interval` may help instead. If the method repeatedly fails, you
#' should try another method or change the supplied parameters (though this is
#' uncommon).
#'
#' If it seems like the weights are balancing the covariates but you still get a
#' failure to converge, this usually indicates that more iterations are needed to
#' find the optimal solution. This can occur when `moments` or `int` are
#' specified. `max_iter` should be increased, and setting `verbose = TRUE`
#' allows you to monitor the process and examine if the optimization is
#' approaching convergence.
#'
#' If `min.w` is positive and you still get a warning about the presence of negative weights, try setting `eps` to a smaller number (e.g., to `1e-12`).
#'
#' As of version 1.5.0, `polish` is now set to `TRUE` by default. This should yield slightly improved solutions but may be a little slower.
#'
#' @author Noah Greifer, using code from Jared Huling's \CRANpkg{independenceWeights} package for continuous treatments.
#'
#' @seealso [weightit()], [weightitMSM()]
#'
#' `vignette("weighting-methods")` for descriptions of all the weighting methods and guidance on choosing among them.
#'
#' @references
#' ## Binary and multi-category treatments
#'
#' Huling, J. D., & Mak, S. (2024). Energy balancing of covariate distributions. *Journal of Causal Inference*, 12(1). \doi{10.1515/jci-2022-0029}
#'
#' ## Continuous treatments
#'
#' Huling, J. D., Greifer, N., & Chen, G. (2024). Independence weights for causal inference with continuous treatments. *Journal of the American Statistical Association*, 119(546), 1657–1670. \doi{10.1080/01621459.2023.2213485}
#'
#' @examplesIf rlang::is_installed("osqp")
#' data("lalonde", package = "cobalt")
#'
#' #Balancing covariates between treatment groups (binary)
#' (W1 <- weightit(treat ~ age + educ + married +
#'                   nodegree + re74, data = lalonde,
#'                 method = "energy", estimand = "ATE"))
#'
#' summary(W1)
#'
#' cobalt::bal.tab(W1)
#'
#' #Balancing covariates with respect to race (multi-category)
#' (W2 <- weightit(race ~ age + educ + married +
#'                   nodegree + re74, data = lalonde,
#'                 method = "energy", estimand = "ATT",
#'                 focal = "black"))
#'
#' summary(W2)
#'
#' cobalt::bal.tab(W2)
#'
#' \donttest{#Balancing covariates with respect to re75 (continuous)
#' (W3 <- weightit(re75 ~ age + educ + married +
#'                     nodegree + re74, data = lalonde,
#'                   method = "energy", moments = 1,
#'                   tols = .01))
#'
#' summary(W3)
#'
#' cobalt::bal.tab(W3, poly = 2)}
NULL

weightit2energy <- function(covs, treat, s.weights, subset, estimand, focal,
                            missing, verbose, ...) {

  #Read before `subset` narrows `treat`; see `.recorded_treated_level()`.
  t.lev <- .recorded_treated_level(treat)

  missing <- .process_missing2(missing, covs)

  if (missing == "ind") {
    covs <- add_missing_indicators(covs)
  }

  d <- ...get("dist.mat", "scaled_euclidean")
  user_dist <- !rlang::is_string(d)

  if (!user_dist) {
    d <- arg::match_arg(d, weightit_distances(), .arg = "dist.mat")

    d <- transform_covariates(data = covs, method = d,
                              s.weights = s.weights, discarded = !subset) |>
      eucdist_internal() |>
      unname()
  }
  else {
    if (inherits(d, "dist")) {
      d <- as.matrix(d)
    }

    if (!is.matrix(d) || !all(dim(d) == length(treat)) ||
        !all(check_if_zero(diag(d))) ||
        any(d < 0) ||
        !isSymmetric(unname(d))) {
      arg::err("{.arg dist.mat} must be one of {.or {.val {weightit_distances()}}} or a square, symmetric distance matrix with a value for all pairs of units")
    }
  }

  #`d` is double-centered so the problem is convex, unless it is a user-supplied
  #distance that is not of negative type; see `.subset_dist()`
  d_sub <- .subset_dist(d, subset, check = user_dist)
  d <- d_sub$d
  convex <- d_sub$centered
  rm(d_sub)

  covs <- covs[subset, , drop = FALSE]
  treat <- treat[subset]
  s.weights <- s.weights[subset]

  t.lev <- t.lev %or% .get_treated_level(treat, estimand, focal)
  treat <- binarize(treat, one = t.lev)

  n <- length(treat)

  sw0 <- check_if_zero(s.weights)

  covs <- scale(covs)

  min.w <- ...get("min.w", 1e-8)
  arg::arg_number(min.w)

  lambda <- ...get("lambda", 1e-4)
  arg::arg_number(lambda)
  lambda <- .check_neg_lambda(lambda, convex)

  moments <- ...get("moments", 0)
  int <- isTRUE(...get("int", FALSE))
  quantile <- ...get("quantile")
  add_constraints <- any(moments > 0) || int || is_not_null(quantile)

  if (add_constraints) {
    tols <- ...get("tols", 0)
    arg::arg_number(tols)
    tols <- abs(tols)
  }

  options.list <- .process_osqp_settings(verbose = verbose, ...)

  t0 <- which(treat == 0)
  t1 <- which(treat == 1)

  s.weights[t0] <- s.weights[t0] / mean_fast(s.weights[t0])
  s.weights[t1] <- s.weights[t1] / mean_fast(s.weights[t1])

  n0 <- length(t0)
  n1 <- length(t1)

  s.weights_n_0 <- s.weights_n_1 <- rep.int(0, n)
  s.weights_n_0[t0] <- s.weights[t0] / n0
  s.weights_n_1[t1] <- s.weights[t1] / n1

  if (estimand == "ATE") {
    improved <- ...get("improved", TRUE)
    arg::arg_flag(improved)

    nn <- tcrossprod(cbind(s.weights_n_0, s.weights_n_1))

    if (improved) {
      nn <- nn + tcrossprod(s.weights_n_0 - s.weights_n_1)
    }

    P <- -2 * d * nn

    q <- ((s.weights * 2 / n) %*% d) * (s.weights_n_0 + s.weights_n_1)

    #Constraints on the sum of the weights; the bounds on the weights are added
    #by `.osqp_constraints()`
    Amat <- cbind(s.weights_n_0, s.weights_n_1)
    lvec <- c(1, 1)
    uvec <- c(1, 1)

    #Units with sampling weights of 0 have their weights fixed at 1
    w_fixed <- sw0

    if (add_constraints) {
      #Exactly balance moments, interactions, and/or quantiles
      covs <- .apply_moments_int_quantile(covs,
                                          moments = moments,
                                          int = int,
                                          quantile = quantile,
                                          s.weights = s.weights)

      targets <- col.w.m(covs, s.weights)

      sds <- rep.int(1, ncol(covs))

      if (tols > 0) {
        bin.vars <- is_binary_col(covs)

        if (!all(bin.vars)) {
          sds[!bin.vars] <- sqrt(colMeans(rbind(col.w.v(covs[t1, !bin.vars, drop = FALSE], w = s.weights[t1]),
                                                col.w.v(covs[t0, !bin.vars, drop = FALSE], w = s.weights[t0]))))
        }
      }

      Amat <- cbind(Amat, covs * s.weights_n_0, covs * s.weights_n_1)
      lvec <- c(lvec, targets - sds * tols / 2, targets - sds * tols / 2)
      uvec <- c(uvec, targets + sds * tols / 2, targets + sds * tols / 2)
    }
  }
  else if (estimand == "ATT") {
    nn <- tcrossprod(s.weights_n_0[t0])

    P <- -2 * d[t0, t0, drop = FALSE] * nn

    q <- 2 * (s.weights_n_1[t1] %*% d[t1, t0, drop = FALSE]) * s.weights_n_0[t0]

    Amat <- cbind(s.weights_n_0[t0])
    lvec <- 1
    uvec <- 1

    #Units with sampling weights of 0 have their weights fixed at 1
    w_fixed <- sw0[t0]

    if (add_constraints) {
      #Exactly balance moments, interactions, and/or quantiles
      covs <- .apply_moments_int_quantile(covs,
                                          moments = moments,
                                          int = int,
                                          quantile = quantile,
                                          s.weights = s.weights, focal = 1,
                                          treat = treat)

      targets <- col.w.m(covs[t1, , drop = FALSE], s.weights[t1])

      sds <- rep.int(1, ncol(covs))

      if (tols > 0) {
        bin.vars <- is_binary_col(covs)

        if (!all(bin.vars)) {
          sds[!bin.vars] <- sqrt(col.w.v(covs[t1, !bin.vars, drop = FALSE], w = s.weights[t1]))
        }
      }

      Amat <- cbind(Amat, covs[t0, , drop = FALSE] * s.weights_n_0[t0])
      lvec <- c(lvec, targets - sds * tols)
      uvec <- c(uvec, targets + sds * tols)
    }
  }
  else if (estimand == "ATC") {
    nn <- tcrossprod(s.weights_n_1[t1])

    P <- -2 * d[t1, t1, drop = FALSE] * nn

    q <- 2 * (s.weights_n_0[t0] %*% d[t0, t1, drop = FALSE]) * s.weights_n_1[t1]

    Amat <- cbind(s.weights_n_1[t1])
    lvec <- 1
    uvec <- 1

    #Units with sampling weights of 0 have their weights fixed at 1
    w_fixed <- sw0[t1]

    if (add_constraints) {
      #Exactly balance moments, interactions, and/or quantiles
      covs <- .apply_moments_int_quantile(covs,
                                          moments = moments,
                                          int = int,
                                          quantile = quantile,
                                          s.weights = s.weights, focal = 0,
                                          treat = treat)

      targets <- col.w.m(covs[t0, , drop = FALSE], s.weights[t0])

      sds <- rep.int(1, ncol(covs))

      if (tols > 0) {
        bin.vars <- is_binary_col(covs)

        if (!all(bin.vars)) {
          sds[!bin.vars] <- sqrt(col.w.v(covs[t0, !bin.vars, drop = FALSE], w = s.weights[t0]))
        }
      }

      Amat <- cbind(Amat, covs[t1, , drop = FALSE] * s.weights_n_1[t1])
      lvec <- c(lvec, targets - sds * tols)
      uvec <- c(uvec, targets + sds * tols)
    }
  }

  rm(d, nn)

  #Add weight penalty. `P` is twice the matrix of the quadratic form, because
  #`osqp` minimizes x'Px/2 + q'x, so the penalty is not halved.
  if (lambda < 0) {
    #Only reached when the problem is not convex; see `.check_neg_lambda()`
    diag(P) <- diag(P) + .neg_lambda_penalty(P)
  }
  else if (lambda != 0) {
    diag(P) <- switch(estimand,
                      ATE = diag(P) + lambda * (s.weights_n_0 + s.weights_n_1)^2,
                      ATT = diag(P) + lambda * s.weights_n_0[t0]^2,
                      ATC = diag(P) + lambda * s.weights_n_1[t1]^2)
  }

  P <- .osqp_P(P)
  A <- .osqp_constraints(Amat, lvec, uvec, min.w = min.w, fixed = w_fixed)

  verbosely({
    opt.out <- osqp::solve_osqp(P = P, q = q, A = A$A, l = A$l, u = A$u,
                                pars = options.list)
  }, verbose = verbose)

  opt.out <- .process_osqp_output(opt.out, options.list)

  if (estimand == "ATT") {
    w <- rep.int(1, n)
    w[t0] <- opt.out$x
  }
  else if (estimand == "ATC") {
    w <- rep.int(1, n)
    w[t1] <- opt.out$x
  }
  else {
    w <- opt.out$x
  }

  # Fix inaccuracies in weights
  w[w < min.w] <- min.w

  # Shrink tiny weights to 0
  if (abs(min.w) < 1e-10) {
    w[abs(w) < 1e-10] <- 0
  }

  opt.out$lambda <- lambda

  list(w = w, fit.obj = opt.out)
}

weightit2energy.cens <- function(covs, treat, s.weights, subset, missing, verbose,
                                 estimand = NULL, focal = NULL, ...) {

  missing <- .process_missing2(missing, covs)

  if (missing == "ind") {
    covs <- add_missing_indicators(covs)
  }

  d <- ...get("dist.mat", "scaled_euclidean")
  user_dist <- !rlang::is_string(d)

  if (!user_dist) {
    d <- arg::match_arg(d, weightit_distances(), .arg = "dist.mat")

    d <- transform_covariates(data = covs, method = d,
                              s.weights = s.weights, discarded = !subset) |>
      eucdist_internal() |>
      unname()
  }
  else {
    if (inherits(d, "dist")) {
      d <- as.matrix(d)
    }

    if (!is.matrix(d) || !all(dim(d) == length(treat)) ||
        !all(check_if_zero(diag(d))) ||
        any(d < 0) ||
        !isSymmetric(unname(d))) {
      arg::err("{.arg dist.mat} must be one of {.or {.val {weightit_distances()}}} or a square, symmetric distance matrix with a value for all pairs of units")
    }
  }

  #`d` is double-centered so the problem is convex, unless it is a user-supplied
  #distance that is not of negative type; see `.subset_dist()`
  d_sub <- .subset_dist(d, subset, check = user_dist)
  d <- d_sub$d
  convex <- d_sub$centered
  rm(d_sub)

  covs <- covs[subset, , drop = FALSE]
  cens <- .make_cens_treat(treat)[subset]
  s.weights <- s.weights[subset]

  out <- .cens_degenerate_out(cens)

  if (is_not_null(out)) {
    return(out)
  }

  n <- length(cens)

  sw0 <- check_if_zero(s.weights)

  covs <- scale(covs)

  min.w <- ...get("min.w", 1e-8)
  arg::arg_number(min.w)

  lambda <- ...get("lambda", 1e-4)
  arg::arg_number(lambda)
  lambda <- .check_neg_lambda(lambda, convex)

  moments <- ...get("moments", 0)
  int <- isTRUE(...get("int", FALSE))
  quantile <- ...get("quantile")
  add_constraints <- any(moments > 0) || int || is_not_null(quantile)

  if (add_constraints) {
    tols <- ...get("tols", 0)
    arg::arg_number(tols)
    tols <- abs(tols)
  }

  options.list <- .process_osqp_settings(verbose = verbose, ...)

  u <- which(cens == 0)
  nu <- length(u)

  #The energy distance is between the weighted units still under observation and
  #the *full at-risk sample*, rather than between two treatment groups. Both sets
  #of masses therefore use the same global normalization, which also makes the
  #sum-to-one constraint below equivalent to
  #
  #  sum_{uncensored}(SW * w) == sum_{all}(SW),
  #
  #putting the weights on the 1/P(C = 0 | X) scale used by the other methods.
  s.weights <- s.weights / mean_fast(s.weights)
  s.weights_n <- s.weights / n

  #Dropping the w-free term of the energy distance leaves
  #  2 * m' d r - m' d m,   m = masses on the uncensored, r = masses on everyone
  P <- -2 * d[u, u, drop = FALSE] * tcrossprod(s.weights_n[u])

  q <- 2 * drop(s.weights_n %*% d[, u, drop = FALSE]) * s.weights_n[u]

  #Constraints on the sum of the weights; the bounds on the weights are added by
  #`.osqp_constraints()`
  Amat <- cbind(s.weights_n[u])
  lvec <- 1
  uvec <- 1

  #Units with sampling weights of 0 have their weights fixed at 1
  w_fixed <- sw0[u]

  if (add_constraints) {
    #Exactly balance moments, interactions, and/or quantiles against the full
    #at-risk sample. `focal` and `treat` are omitted so the terms and the target
    #are both defined by that sample.
    covs <- .apply_moments_int_quantile(covs,
                                        moments = moments,
                                        int = int,
                                        quantile = quantile,
                                        s.weights = s.weights)

    targets <- col.w.m(covs, s.weights)

    sds <- rep.int(1, ncol(covs))

    if (tols > 0) {
      bin.vars <- is_binary_col(covs)

      if (!all(bin.vars)) {
        sds[!bin.vars] <- sqrt(col.w.v(covs[, !bin.vars, drop = FALSE], w = s.weights))
      }
    }

    #Only one group is weighted, so unlike the ATE the tolerances are not halved
    Amat <- cbind(Amat, covs[u, , drop = FALSE] * s.weights_n[u])
    lvec <- c(lvec, targets - sds * tols)
    uvec <- c(uvec, targets + sds * tols)
  }

  rm(d)

  #Add weight penalty. `P` is twice the matrix of the quadratic form, because
  #`osqp` minimizes x'Px/2 + q'x, so the penalty is not halved.
  if (lambda < 0) {
    #Only reached when the problem is not convex; see `.check_neg_lambda()`
    diag(P) <- diag(P) + .neg_lambda_penalty(P)
  }
  else if (lambda != 0) {
    diag(P) <- diag(P) + lambda * s.weights_n[u]^2
  }

  P <- .osqp_P(P)
  A <- .osqp_constraints(Amat, lvec, uvec, min.w = min.w, fixed = w_fixed)

  verbosely({
    opt.out <- osqp::solve_osqp(P = P, q = q, A = A$A, l = A$l, u = A$u,
                                pars = options.list)
  }, verbose = verbose)

  opt.out <- .process_osqp_output(opt.out, options.list)

  #The inaccuracy fix-ups must be applied before padding with zeros, or the
  #censored units' zeros would be raised to `min.w`.
  wu <- opt.out$x

  wu[wu < min.w] <- min.w

  if (abs(min.w) < 1e-10) {
    wu[abs(wu) < 1e-10] <- 0
  }

  #Censored units get a weight of 0
  w <- rep.int(0, n)
  w[u] <- wu

  opt.out$lambda <- lambda

  list(w = w, fit.obj = opt.out)
}

weightit2energy.multi <- function(covs, treat, s.weights, subset, estimand, focal,
                                  missing, verbose, ...) {

  missing <- .process_missing2(missing, covs)

  if (missing == "ind") {
    covs <- add_missing_indicators(covs)
  }

  d <- ...get("dist.mat", "scaled_euclidean")
  user_dist <- !rlang::is_string(d)

  if (!user_dist) {
    d <- arg::match_arg(d, weightit_distances(), .arg = "dist.mat")

    d <- transform_covariates(data = covs, method = d,
                              s.weights = s.weights, discarded = !subset) |>
      eucdist_internal() |>
      unname()
  }
  else {
    if (inherits(d, "dist")) {
      d <- as.matrix(d)
    }

    if (!is.matrix(d) || !all(dim(d) == length(treat)) ||
        !all(check_if_zero(diag(d))) || any(d < 0) ||
        !isSymmetric(unname(d))) {
      arg::err("{.arg dist.mat} must be one of {.or {.val {weightit_distances()}}} or a square, symmetric distance matrix with a value for all pairs of units")
    }

  }

  #`d` is double-centered so the problem is convex, unless it is a user-supplied
  #distance that is not of negative type; see `.subset_dist()`
  d_sub <- .subset_dist(d, subset, check = user_dist)
  d <- d_sub$d
  convex <- d_sub$centered
  rm(d_sub)

  covs <- covs[subset, , drop = FALSE]
  treat <- factor(treat[subset])
  s.weights <- s.weights[subset]

  n <- length(treat)

  sw0 <- check_if_zero(s.weights)

  levels_treat <- levels(treat)

  min.w <- ...get("min.w", 1e-8)
  arg::arg_number(min.w)

  lambda <- ...get("lambda", 1e-4)
  arg::arg_number(lambda)
  lambda <- .check_neg_lambda(lambda, convex)

  moments <- ...get("moments", 0)
  int <- isTRUE(...get("int", FALSE))
  quantile <- ...get("quantile")
  add_constraints <- any(moments > 0) || int || is_not_null(quantile)

  if (add_constraints) {
    tols <- ...get("tols", 0)
    arg::arg_number(tols)
    tols <- abs(tols)
    covs <- scale(covs)
  }

  options.list <- .process_osqp_settings(verbose = verbose, ...)

  treat_t <- matrix(0, nrow = n, ncol = length(levels_treat),
                    dimnames = list(NULL, levels_treat))

  for (t in levels_treat) {
    in_t <- which(treat == t)
    s.weights[in_t] <- s.weights[in_t] / mean_fast(s.weights[in_t])
    treat_t[in_t, t] <- 1
  }

  n_t <- colSums(treat_t)

  s.weights_n_t <- vapply(levels_treat, function(t) treat_t[, t] * s.weights / n_t[t],
                          numeric(n))

  if (estimand == "ATE") {
    improved <- ...get("improved", TRUE)
    arg::arg_flag(improved)

    nn <- tcrossprod(s.weights_n_t)

    if (improved) {
      .col_diff <- function(x) x[, 1L] - x[, 2L]
      all_pairs <- utils::combn(levels_treat, 2L, simplify = FALSE)
      nn <- nn + tcrossprod(vapply(all_pairs, function(p) .col_diff(s.weights_n_t[, p, drop = FALSE]),
                                   numeric(n)))
    }

    P <- -2 * d * nn

    q <- ((s.weights * 2 / n) %*% d) * rowSums(s.weights_n_t)

    #Constraints on the sum of the weights; the bounds on the weights are added
    #by `.osqp_constraints()`
    Amat <- cbind(s.weights_n_t)
    lvec <- rep.int(1, length(levels_treat))
    uvec <- rep.int(1, length(levels_treat))

    #Units with sampling weights of 0 have their weights fixed at 1
    w_fixed <- sw0

    if (add_constraints) {
      #Exactly balance moments, interactions, and/or quantiles
      covs <- .apply_moments_int_quantile(covs,
                                          moments = moments,
                                          int = int,
                                          quantile = quantile,
                                          s.weights = s.weights)

      targets <- col.w.m(covs, s.weights)

      sds <- rep.int(1, ncol(covs))

      if (tols > 0) {
        bin.vars <- is_binary_col(covs)

        if (!all(bin.vars)) {
          sds[!bin.vars] <- sqrt(colMeans(do.call("rbind",
                                                  lapply(levels_treat, function(t) {
                                                    col.w.v(covs[treat == t, !bin.vars, drop = FALSE], w = s.weights[treat == t])
                                                  }))))
        }
      }

      Amat <- cbind(Amat, do.call("cbind", apply(s.weights_n_t, 2L, function(x) covs * x, simplify = FALSE)))
      lvec <- c(lvec, rep.int(targets - sds * tols / 2, length(levels_treat)))
      uvec <- c(uvec, rep.int(targets + sds * tols / 2, length(levels_treat)))
    }
  }
  else {
    non_focal <- setdiff(levels_treat, focal)
    in_focal <- treat == focal

    nn <- tcrossprod(s.weights_n_t[!in_focal, non_focal, drop = FALSE])

    P <- -2 * d[!in_focal, !in_focal, drop = FALSE] * nn

    q <- 2 * (s.weights_n_t[in_focal, focal] %*% d[in_focal, !in_focal, drop = FALSE]) *
      rowSums(s.weights_n_t[!in_focal, non_focal, drop = FALSE])

    Amat <- cbind(s.weights_n_t[!in_focal, non_focal])
    lvec <- rep.int(1, length(non_focal))
    uvec <- rep.int(1, length(non_focal))

    #Units with sampling weights of 0 have their weights fixed at 1
    w_fixed <- sw0[!in_focal]

    if (add_constraints) {
      #Exactly balance moments, interactions, and/or quantiles
      covs <- .apply_moments_int_quantile(covs,
                                          moments = moments,
                                          int = int,
                                          quantile = quantile,
                                          s.weights = s.weights, focal = focal,
                                          treat = treat)

      targets <- col.w.m(covs[in_focal, , drop = FALSE], s.weights[in_focal])

      sds <- rep.int(1, ncol(covs))

      if (tols > 0) {
        bin.vars <- is_binary_col(covs)

        if (!all(bin.vars)) {
          sds[!bin.vars] <- sqrt(col.w.v(covs[in_focal, !bin.vars, drop = FALSE], w = s.weights[in_focal]))
        }
      }

      Amat <- cbind(Amat, do.call("cbind", apply(s.weights_n_t[!in_focal, non_focal, drop = FALSE], 2L,
                                                 function(x) covs[!in_focal, , drop = FALSE] * x,
                                                 simplify = FALSE)))
      lvec <- c(lvec, rep.int(targets - sds * tols, length(non_focal)))
      uvec <- c(uvec, rep.int(targets + sds * tols, length(non_focal)))
    }
  }

  rm(d, nn)

  #Add weight penalty. `P` is twice the matrix of the quadratic form, because
  #`osqp` minimizes x'Px/2 + q'x, so the penalty is not halved.
  if (lambda < 0) {
    #Only reached when the problem is not convex; see `.check_neg_lambda()`
    diag(P) <- diag(P) + .neg_lambda_penalty(P)
  }
  else if (lambda != 0) {
    diag(P) <- switch(estimand,
                      ATE = diag(P) + lambda * rowSums(s.weights_n_t)^2,
                      ATT = diag(P) + lambda * rowSums(s.weights_n_t[!in_focal, non_focal, drop = FALSE])^2)
  }

  P <- .osqp_P(P)
  A <- .osqp_constraints(Amat, lvec, uvec, min.w = min.w, fixed = w_fixed)

  verbosely({
    opt.out <- osqp::solve_osqp(P = P, q = q, A = A$A, l = A$l, u = A$u,
                                pars = options.list)
  }, verbose = verbose)

  opt.out <- .process_osqp_output(opt.out, options.list)

  if (estimand == "ATE") {
    w <- opt.out$x
  }
  else {
    w <- rep.int(1, n)
    w[treat != focal] <- opt.out$x
  }

  # Fix inaccuracies in weights
  w[w < min.w] <- min.w

  # Shrink tiny weights to 0
  if (abs(min.w) < 1e-10) {
    w[abs(w) < 1e-10] <- 0
  }

  opt.out$lambda <- lambda

  list(w = w, fit.obj = opt.out)
}

weightit2energy.cont <- function(covs, treat, s.weights, subset, missing, verbose, ...) {

  missing <- .process_missing2(missing, covs)

  if (missing == "ind") {
    covs <- add_missing_indicators(covs)
  }

  Xdist <- ...get("dist.mat", "scaled_euclidean")
  user_Xdist <- !rlang::is_string(Xdist)

  if (!user_Xdist) {
    Xdist <- arg::match_arg(Xdist, weightit_distances(), .arg = "dist.mat")

    Xdist <- transform_covariates(data = covs, method = Xdist,
                                  s.weights = s.weights, discarded = !subset) |>
      eucdist_internal() |>
      unname()
  }
  else {
    if (inherits(Xdist, "dist")) {
      Xdist <- as.matrix(Xdist)
    }

    if (!is.matrix(Xdist) || !all(dim(Xdist) == length(treat)) ||
        !all(check_if_zero(diag(Xdist))) || any(Xdist < 0) ||
        !isSymmetric(unname(Xdist))) {
      arg::err("{.arg dist.mat} must be one of {.or {.val {weightit_distances()}}} or a square, symmetric distance matrix with a value for all pairs of units")
    }
  }

  #The distance covariance uses the double-centered distances by definition. The
  #two energy distances use them so the problem is convex, unless a user-supplied
  #distance is not of negative type; see `.subset_dist()`
  X_sub <- .subset_dist(Xdist, subset, check = user_Xdist)
  Xdist <- X_sub$d
  convex_X <- X_sub$centered
  rm(X_sub)

  XA <- {
    if (convex_X) Xdist
    else .double_center(Xdist)
  }

  user_Adist <- is_not_null(...get("treat.dist.mat"))

  if (!user_Adist) {
    Adist <- eucdist_internal(X = treat / sqrt(col.w.v(treat, s.weights)))
  }
  else {
    Adist <- ...get("treat.dist.mat")

    if (inherits(Adist, "dist")) {
      Adist <- as.matrix(Adist)
    }

    if (!is.matrix(Adist) || !all(dim(Adist) == length(treat)) ||
        !all(check_if_zero(diag(Adist))) || any(Adist < 0) ||
        !isSymmetric(unname(Adist))) {
      arg::err("{.arg treat.dist.mat} must be a square, symmetric distance matrix with a value for all pairs of units")
    }
  }

  A_sub <- .subset_dist(Adist, subset, check = user_Adist)
  Adist <- A_sub$d
  convex_A <- A_sub$centered
  rm(A_sub)

  AA <- {
    if (convex_A) Adist
    else .double_center(Adist)
  }

  covs <- covs[subset, , drop = FALSE]
  treat <- treat[subset]
  s.weights <- s.weights[subset]

  n <- length(treat)

  sw0 <- check_if_zero(s.weights)

  s.weights <- s.weights * n / sum(s.weights)

  min.w <- ...get("min.w", 1e-8)
  arg::arg_number(min.w)

  lambda <- ...get("lambda", 1e-4)
  arg::arg_number(lambda)
  lambda <- .check_neg_lambda(lambda, convex_X && convex_A)

  moments <- ...get("moments", 0)
  int <- isTRUE(...get("int", FALSE))
  add_constraints <- any(moments > 0) || int

  if (add_constraints) {
    tols <- ...get("tols", 0)
    arg::arg_number(tols)
    tols <- abs(tols)
  }

  options.list <- .process_osqp_settings(verbose = verbose, ...)

  d.moments <- ...get("d.moments", 0)
  arg::arg_count(d.moments)
  d.moments <- max(d.moments, moments)

  dimension.adj <- ...get("dimension.adj", TRUE)
  arg::arg_flag(dimension.adj)

  Q_energy_A_adj <- {
    if (dimension.adj) 1 / (1 + sqrt(ncol(covs)))
    else .5
  }

  Q_energy_X_adj <- 1 - Q_energy_A_adj

  P <- (XA * AA - Q_energy_A_adj * Adist - Q_energy_X_adj * Xdist) *
    (2 * tcrossprod(s.weights / n))

  q <- (Q_energy_A_adj * drop(s.weights %*% Adist) +
          Q_energy_X_adj * drop(s.weights %*% Xdist)) * s.weights * 2 / n^2

  rm(XA, AA, Xdist, Adist)

  Amat <- cbind(s.weights)
  lvec <- n
  uvec <- n

  #Units with sampling weights of 0 have their weights fixed at 1
  w_fixed <- sw0

  if (d.moments > 0) {
    d.covs <- .apply_moments_int_quantile(covs, moments = d.moments)
    d.treat <- cbind(poly(treat, degree = d.moments))

    d.covs <- scale_w(d.covs, s.weights)
    d.treat <- scale_w(d.treat, s.weights)

    Amat <- cbind(Amat, d.covs * s.weights / n, d.treat * s.weights / n)
    lvec <- c(lvec, rep.int(0, ncol(d.covs)), rep.int(0, ncol(d.treat)))
    uvec <- c(uvec, rep.int(0, ncol(d.covs)), rep.int(0, ncol(d.treat)))
  }

  if (add_constraints) {
    covs <- .apply_moments_int_quantile(covs,
                                        moments = moments,
                                        int = int)

    covs <- scale_w(covs, s.weights)
    treat <- scale_w(treat, s.weights)

    tols[] <- tols * (1 - 1 / ESS(s.weights))

    Amat <- cbind(Amat, covs * treat * s.weights / n)

    lvec <- c(lvec, rep.int(-tols, ncol(covs)))
    uvec <- c(uvec, rep.int(tols, ncol(covs)))
  }

  #Add weight penalty. `P` is twice the matrix of the quadratic form, because
  #`osqp` minimizes x'Px/2 + q'x, so the penalty is not halved.
  if (lambda < 0) {
    #Only reached when the problem is not convex; see `.check_neg_lambda()`
    diag(P) <- diag(P) + .neg_lambda_penalty(P)
  }
  else if (lambda != 0) {
    diag(P) <- diag(P) + lambda * (s.weights / n)^2
  }

  P <- .osqp_P(P)
  A <- .osqp_constraints(Amat, lvec, uvec, min.w = min.w, fixed = w_fixed)

  verbosely({
    opt.out <- osqp::solve_osqp(P = P, q = q, A = A$A, l = A$l, u = A$u,
                                pars = options.list)
  }, verbose = verbose)

  opt.out <- .process_osqp_output(opt.out, options.list)

  w <- opt.out$x

  # Fix inaccuracies in weights
  w[w < min.w] <- min.w

  # Shrink tiny weights to 0
  if (abs(min.w) < 1e-10) {
    w[abs(w) < 1e-10] <- 0
  }

  opt.out$lambda <- lambda

  list(w = w, fit.obj = opt.out)
}

#Subsets the distance matrix `d` to the units in `subset` and double-centers
#the result, returning a list with the matrix, `d`, and whether it was centered,
#`centered`. Double-centering returns HdH with H = I - 11'/n, i.e., subtracts the
#row and column means and adds the grand mean.
#
#The energy distance enters the quadratic programs only through the masses of
#each weighted group, which sum to 1, and of its target, which also sum to 1 (or,
#for the difference between two groups, sum to 0). For such masses, replacing
#`d` with HdH changes the objective only by a constant, so the solution is the
#same. When `d` contains Euclidean distances, possibly after a linear
#transformation of the covariates, -d has negative eigenvalues but -HdH is
#positive semidefinite, so the problem is convex in the form OSQP requires. This
#holds more generally for any distance of negative type (e.g., the Manhattan
#distance), but not for an arbitrary distance supplied to `dist.mat`. For such a
#distance, the centered form fails more often than the uncentered one, so when
#`check = TRUE`, the uncentered subset is returned unless `.is_negative_type()`
#says otherwise.
#
#The centering is done column by column on the subset, which this function
#owns, so R modifies it in place rather than creating a second n x n matrix.
#That only works here; in a separate function the subset would be copied.
.subset_dist <- function(d, subset, center = TRUE, check = FALSE) {
  ds <- unname(d[subset, subset, drop = FALSE])

  if (!center) {
    return(list(d = ds, centered = FALSE))
  }

  r <- rowMeans(ds) - mean(ds) / 2

  for (j in seq_along(r)) {
    ds[, j] <- ds[, j] - r - r[j]
  }

  if (check && !.is_negative_type(ds)) {
    rm(ds)

    return(list(d = unname(d[subset, subset, drop = FALSE]), centered = FALSE))
  }

  list(d = ds, centered = TRUE)
}

.double_center <- function(d) {
  .subset_dist(d, seq_len(nrow(d)))$d
}

#Whether the distance matrix whose double-centered form is `dc` is of negative
#type, i.e., whether -dc is positive semidefinite up to rounding
.is_negative_type <- function(dc) {
  e <- eigen(dc, symmetric = TRUE, only.values = TRUE)$values

  max(e) <= sqrt(.Machine$double.eps) * max(abs(e))
}

#A negative `lambda` requests the smallest penalty that makes the quadratic
#program convex. When the program is already convex, as it is unless a
#user-supplied distance is not of negative type, no penalty is needed, so
#`lambda` is set to 0.
.check_neg_lambda <- function(lambda, convex) {
  if (lambda < 0 && convex) {
    arg::wrn("a negative {.arg lambda} requests the smallest penalty that makes the optimization problem convex, but the problem is already convex; setting {.code lambda = 0}")
    return(0)
  }

  lambda
}

#The penalty added to the diagonal of `P` when `lambda` is negative, the
#smallest that makes `P` positive semidefinite
.neg_lambda_penalty <- function(P) {
  e.min <- min(eigen(P, symmetric = TRUE, only.values = TRUE)$values)

  if (e.min < 0) {
    return(.Machine$double.eps - e.min)
  }

  0
}
