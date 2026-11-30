#' Covariate Balancing Propensity Score Weighting
#' @name method_cbps
#' @usage NULL
#'
#' @description
#' This page explains the details of estimating weights from covariate balancing
#' propensity scores by setting `method = "cbps"` in the call to [weightit()] or
#' [weightitMSM()]. This method can be used with binary, multi-category, and
#' continuous treatments, as well as for estimating censoring weights.
#'
#' In general, this method relies on estimating propensity scores using
#' generalized method of moments and then converting those propensity scores
#' into weights using a formula that depends on the desired estimand. This
#' method relies on code written for \pkg{WeightIt} using [optim()].
#'
#' ## Binary Treatments
#'
#' For binary treatments, this method estimates the propensity scores and
#' weights using `optim()` using formulas described by Imai and Ratkovic (2014).
#' The following estimands are allowed: ATE, ATT, ATC, and ATO.
#'
#' ## Multi-Category Treatments
#'
#' For multi-category treatments, this method estimates the generalized
#' propensity scores and weights using `optim()` using formulas described by
#' Imai and Ratkovic (2014). The following estimands are allowed: ATE, ATT, ATC, and ATO.
#'
#' ## Continuous Treatments
#'
#' For continuous treatments, this method estimates the generalized propensity
#' scores and weights using `optim()` using a modification of the formulas
#' described by Fong, Hazlett, and Imai (2018). See Details.
#'
#' ## Censoring Weights
#'
#' For censoring weights, requested by wrapping the censoring indicator in [.cens()], the balance conditions require the weighted covariate means of the units still under observation to equal those of the full at-risk sample. The censored units receive a weight of 0.
#'
#' Censoring weights are also available with `is.MSM.method = TRUE`, i.e., when the weights at all time points are estimated simultaneously. Each time point's balance condition is then evaluated among the units still under observation at that time point, so the covariates and treatments that are missing for already-censored units never enter. The treatment conditions use the cumulative weights, which include the censoring factors; each censoring condition uses its own factor. As for treatments, M-estimation is not available with `is.MSM.method = TRUE`.
#'
#' ## Longitudinal Treatments
#'
#' For longitudinal treatments, the weights are computed using methods similar
#' to those described by Huffman and van Gameren (2018). This involves
#' specifying moment conditions for the models at each time point as with
#' single-time point treatments but using the product of the time-specific
#' weights as the weights that are used in the balance moment conditions. This
#' yields weights that balance the covariates at each time point. This is not the
#' same implementation as is implemented in `CBPS::CBMSM()`, and results should
#' not be expected to align between the two methods. Any combination of
#' treatment types is supported.
#'
#' For the over-identified version (i.e., setting `over = TRUE`), the empirical
#' variance is used in the objective function, whereas the expected variance
#' averaging over the treatment is used with binary and multi-category point
#' treatments.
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
#' M-estimation is supported for the just-identified CBPS (the default, setting
#' `over = FALSE`) for binary and multi-category treatments and censoring weights. Otherwise (i.e.,
#' for continuous or longitudinal treatments or when `over = TRUE`),
#' M-estimation is not supported. See [glm_weightit()] and
#' `vignette("estimating-effects")` for details.
#'
#' @section Additional Arguments:
#'
#' The following additional arguments can be specified:
#' \describe{
#'     \item{`over`}{`logical`; whether to request the over-identified CBPS, which combines the generalized linear model regression score equations (for binary treatments and censoring weights), multinomial logistic regression score equations (for multi-category treatments), or linear regression score equations (for continuous treatments) to the balance moment conditions. Default is `FALSE` to use the just-identified CBPS. With a binary treatment, `estimand = "ATO"`, and the logit link, `over` is ignored and the just-identified CBPS is used, since the balance conditions are then the logistic regression score equations and the two versions have the same solution.
#'     }
#'     \item{`twostep`}{`logical`; when `over = TRUE`, whether to use the two-step approximation to the generalized method of moments variance. Default is `TRUE`. Setting to `FALSE` increases computation time but may improve estimation. Ignored with a warning when `over = FALSE`.
#'     }
#'     \item{`link`}{the link used in the generalized linear model for the propensity scores when treatment is binary. Default is `"logit"` for logistic regression, which is used in the original description of the method by Imai and Ratkovic (2014), but others are allowed, including `"probit"`, `"cauchit"`, `"cloglog"`, `"loglog"`, `"log"`, `"clog"`, `"softplus"`, and `"identity"`. Note that negative weights are possible with these last four and they should be used with caution. An object of class `"link-glm"` can also be supplied. The argument is passed to [quasibinomial()]. Ignored for multi-category, continuous, and longitudinal treatments.
#'     }
#'     \item{`reltol`}{the relative tolerance for convergence of the optimization. Passed to the `control` argument of `optim()`. Default is `1e-10`.
#'     }
#'     \item{`maxit`}{the maximum number of iterations for convergence of the optimization. Passed to the `control` argument of `optim()`. Default is 5000 for binary treatments and censoring, 1000 for multi-category treatments, and 10000 for continuous and longitudinal treatments.
#'     }
#'     \item{`solver`}{the solver to use to estimate the parameters of the just-identified CBPS. Allowable options include `"multiroot"` to use \pkgfun{rootSolve}{multiroot} and `"optim"` to use [stats::optim()]. `"multiroot"` is the default when \pkg{rootSolve} is installed, as it tends to be much faster and more accurate; otherwise, `"optim"` is the default and requires no dependencies. Regardless of `solver`, the output of `optim()` is returned when `include.obj = TRUE` (see below). When `over = TRUE`, the parameter estimates of the just-identified CBPS are used as starting values for the over-identified CBPS.
#'     }
#'     \item{`moments`}{`integer`; the highest power of each covariate to be balanced. For example, if `moments = 3`, each covariate, its square, and its cube will be balanced. Can also be a named vector with a value for each covariate (e.g., `moments = c(x1 = 2, x2 = 4)`). Values greater than 1 for categorical covariates are ignored. Default is 1 to balance covariate means.
#'     }
#'     \item{`int`}{`logical`; whether first-order interactions of the covariates are to be balanced. Default is `FALSE`.
#'     }
#'     \item{`quantile`}{a named list of quantiles (values between 0 and 1) for each continuous covariate, which are used to create additional variables that when balanced ensure balance on the corresponding quantile of the variable. For example, setting `quantile = list(x1 = c(.25, .5, .75))` ensures the 25th, 50th, and 75th percentiles of `x1` in each treatment group will be balanced in the weighted sample. Can also be a single number (e.g., `.5`) or a vector (e.g., `c(.25, .5, .75)`) to request the same quantile(s) for all continuous covariates. Only allowed with binary and multi-category treatments.
#'     }
#'
#' }
#'
#' @section Additional Outputs:
#' \describe{
#'   \item{`obj`}{When `include.obj = TRUE`, the output of the final call to `optim()` used to produce the model parameters. Note that because of variable transformations, the resulting parameter estimates may not be interpretable.
#'   }
#' }
#'
#' @details
#' CBPS estimates the coefficients of a generalized linear model (for
#' binary treatments and censoring weights), multinomial logistic regression model (for multi-category
#' treatments), or linear regression model (for continuous treatments) that is
#' used to compute (generalized) propensity scores, from which the weights are
#' computed. It involves replacing (or augmenting, in the case of the
#' over-identified version) the standard maximum likelihood score equations with the
#' balance constraints in a generalized method of moments estimation. The idea
#' is to nudge the estimation of the coefficients toward those that produce
#' balance in the weighted sample. The just-identified version (with `over = FALSE`) does away with the maximum likelihood score equations for the coefficients so that only
#' the balance constraints are used, which will therefore
#' produce superior balance on the means (i.e., corresponding to the balance
#' constraints) for binary and multi-category treatments and linear terms for
#' continuous treatments than will the over-identified version.
#'
#' Just-identified CBPS is very similar to entropy balancing and inverse
#' probability tilting. For the ATT, all three methods will yield identical
#' estimates. For other estimands, the results will differ.
#'
#' Note that \pkg{WeightIt} provides different functionality from the \pkg{CBPS}
#' package in terms of the versions of CBPS available; for extensions to CBPS
#' (e.g., optimal CBPS and CBPS for instrumental variables), the \pkg{CBPS}
#' package may be preferred. Note that for longitudinal treatments,
#' `CBPS::CBMSM()` uses different methods and produces different results from
#' `weightitMSM()` called with `method = "cbps"`.
#'
#' @note
#' This method used to rely on functionality in the \pkg{CBPS} package,
#' but no longer does. Slight differences may be found between the two packages
#' in some cases due to numerical imprecision (or, for continuous and
#' longitudinal treatments, due to a difference in the estimator).
#' \pkg{WeightIt} supports arbitrary numbers of groups for the multi-category
#' CBPS and any estimand, whereas \pkg{CBPS} only supports up to four groups and
#' only the ATE. For continuous treatments, the treatment mean and variance used
#' in the numerator of the weights are fixed to their sample values, as in Fong
#' et al. (2018). In versions up to 2.2.0, they were estimated along with the
#' other parameters, which, when the balance conditions could not be solved,
#' could yield weights that were all 0. For continuous treatments
#' with the over-identified CBPS, \pkg{WeightIt} and \pkg{CBPS} use different
#' methods of specifying the GMM variance matrix, which may lead to differing
#' results.
#'
#' Note that the default method differs between the two implementations; by
#' default \pkg{WeightIt} uses the just-identified CBPS, which is faster to fit,
#' yields better balance, and is compatible with M-estimation for estimating the
#' standard error of the treatment effect, whereas \pkg{CBPS} uses the
#' over-identified CBPS by default. However, both the just-identified and
#' over-identified versions are available in both packages.
#'
#' When the \pkg{rootSolve} package is installed, the optimization process will
#' be slightly faster and more accurate because starting values are provided by
#' an initial call to \pkgfun{rootSolve}{multiroot}. However, the package is not
#' required.
#'
#' ## Unsolvable Balance Conditions
#'
#' The just-identified CBPS (`over = FALSE`) has exactly as many parameters as balance
#' conditions, so at a solution the conditions hold exactly and the corresponding
#' covariate moments are exactly balanced. For some samples no such solution exists: the
#' optimizer settles at a point where the conditions are still unmet, and the resulting
#' weights balance the covariates only approximately. This is most likely with a
#' continuous treatment and many covariates, and whether it happens depends on the
#' sample, not just on the specification.
#'
#' `weightit()` warns when this occurs, since the returned weights are otherwise
#' indistinguishable from ones that did solve the conditions. When it does, assess the
#' balance actually achieved (e.g., with `cobalt::bal.tab()`) rather than assuming it is
#' exact. With `include.obj = TRUE`, the `value` component of the returned `optim()` output object is the
#' norm of the mean estimating function, which is what the warning is based on: it is
#' essentially 0 when the conditions were solved.
#'
#' @seealso
#' [weightit()], [weightitMSM()]
#'
#' [method_ebal] and [method_ipt] for entropy balancing and inverse probability
#' tilting, which work similarly.
#'
#' `vignette("weighting-methods")` for descriptions of all the weighting methods and guidance on choosing among them.
#'
#' @references
#' ## Binary treatments
#'
#' Imai, K., & Ratkovic, M. (2014). Covariate balancing propensity score.
#' *Journal of the Royal Statistical Society: Series B (Statistical Methodology)*, 76(1), 243–263.
#'
#' ## Multi-Category treatments
#'
#' Imai, K., & Ratkovic, M. (2014). Covariate balancing propensity score.
#' *Journal of the Royal Statistical Society: Series B (Statistical Methodology)*, 76(1), 243–263.
#'
#' ## Continuous treatments
#'
#' Fong, C., Hazlett, C., & Imai, K. (2018). Covariate balancing propensity
#' score for a continuous treatment: Application to the efficacy of political
#' advertisements. *The Annals of Applied Statistics*, 12(1), 156–177.
#' \doi{10.1214/17-AOAS1101}
#'
#' ## Longitudinal treatments
#'
#' Huffman, C., & van Gameren, E. (2018). Covariate Balancing Inverse
#' Probability Weights for Time-Varying Continuous Interventions. *Journal of Causal Inference*, 6(2). \doi{10.1515/jci-2017-0002}
#'
#' Note: one should not cite Imai & Ratkovic (2015) when using CBPS for
#' longitudinal treatments.
#'
#' Some of the code was inspired by the source code of the \pkg{CBPS} package.
#'
#' @examples
#' data("lalonde", package = "cobalt")
#'
#' #Balancing covariates between treatment groups (binary)
#' (W1a <- weightit(treat ~ age + educ + married +
#'                   nodegree + re74, data = lalonde,
#'                 method = "cbps", estimand = "ATT"))
#'
#' summary(W1a)
#'
#' cobalt::bal.tab(W1a)
#'
#' #Balancing covariates between treatment groups (binary)
#' #using over-identified CBPS with probit link
#' (W1b <- weightit(treat ~ age + educ + married +
#'                   nodegree + re74, data = lalonde,
#'                 method = "cbps", estimand = "ATT",
#'                 over = TRUE, link = "probit"))
#'
#' summary(W1b)
#'
#' cobalt::bal.tab(W1b)
#'
#' #Balancing covariates with respect to race (multi-category)
#' (W2 <- weightit(race ~ age + educ + married +
#'                   nodegree + re74, data = lalonde,
#'                 method = "cbps", estimand = "ATE"))
#'
#' summary(W2)
#'
#' cobalt::bal.tab(W2)
#'
#' #Balancing covariates with respect to re75 (continuous)
#' (W3 <- weightit(re75 ~ age + educ + married +
#'                   nodegree + re74, data = lalonde,
#'                 method = "cbps"))
#'
#' summary(W3)
#'
#' cobalt::bal.tab(W3)
#' \donttest{
#' #Longitudinal treatments
#' data("msmdata")
#' (W4 <- weightitMSM(list(A_1 ~ X1_0 + X2_0,
#'                         A_2 ~ X1_1 + X2_1 +
#'                           A_1 + X1_0 + X2_0),
#'                    data = msmdata,
#'                    method = "cbps"))
#'
#' summary(W4)
#'
#' cobalt::bal.tab(W4)
#' }
NULL

weightit2cbps <- function(covs, treat, s.weights, estimand, focal, subset,
                          missing, verbose, ...) {

  #Read before `subset` narrows `treat`; see `.recorded_treated_level()`.
  t.lev <- .recorded_treated_level(treat)

  covs <- covs[subset, , drop = FALSE]
  treat <- treat[subset]
  s.weights <- s.weights[subset]

  missing <- .process_missing2(missing, covs)

  if (missing == "ind") {
    covs <- add_missing_indicators(covs)
  }

  covs <- covs |>
    .apply_moments_int_quantile(moments = ...get("moments"),
                                int = ...get("int"),
                                quantile = ...get("quantile"),
                                s.weights = s.weights, focal = focal,
                                treat = treat) |>
    .make_covs_full_rank()

  t.lev <- t.lev %or% .get_treated_level(treat, estimand, focal)
  treat <- binarize(treat, one = t.lev)

  mod_covs <- cbind(`(Intercept)` = 1, scale(svd(covs)$u))
  bal_covs <- mod_covs

  solver <- ...get("solver", NULL)
  if (is_null(solver)) {
    solver <- {
      if (rlang::is_installed("rootSolve")) "multiroot"
      else "optim"
    }
  }
  else {
    solver <- arg::match_arg(solver, c("optim", "multiroot"))

    if (solver == "multiroot") {
      rlang::check_installed("rootSolve")
    }
  }

  over <- ...get("over", FALSE)
  arg::arg_flag(over)

  twostep <- ...get("twostep", TRUE)

  if (over) {
    arg::arg_flag(twostep)
  }
  else if (!isTRUE(twostep)) {
    arg::wrn("{.arg twostep} is ignored when {.code over = FALSE}")
  }

  reltol <- ...get("reltol", 1e-10)
  arg::arg_number(reltol)

  maxit <- ...get("maxit", 5e3L)
  arg::arg_count(maxit)

  N <- sum(s.weights)

  link <- ...get("link", "logit")

  if (rlang::is_string(link)) {
    arg::arg_element(link, c("logit", "probit", "cloglog", "loglog", "cauchit",
                             "log", "clog", "identity", "softplus"))

    link <- .make_link(link)
  }
  else if (inherits(link, "family") && is_not_null(link$linkfun) &&
           is_not_null(link$linkinv) && is_not_null(link$mu.eta) &&
           is_not_null(link$valideta)) {
    link <- list(linkfun = link$linkfun,
                 linkinv = link$linkinv,
                 mu.eta = link$mu.eta,
                 valideta = link$valideta,
                 name = link$link)
    class(link) <- "link-glm"
  }
  else if (!inherits(link, "link-glm")) {
    arg::err('{.arg link} must be a string or an object of class {.cls link-glm}')
  }

  #With the logit link, the ATO balance conditions are the logistic regression score
  #equations, so the over-identified CBPS has the same solution as the just-identified one
  if (estimand == "ATO" && identical(link$name, "logit")) {
    over <- FALSE
  }

  .fam <- quasibinomial(link)

  # Balance condition for ATT
  psi_bal <- switch(estimand,
                    ATE = function(B, Xm, Xb = Xm, A, SW) {
                      p <- .fam$linkinv(drop(Xm %*% B))
                      SW * (A / p - (1 - A) / (1 - p)) * Xb
                    },
                    ATT = function(B, Xm, Xb = Xm, A, SW) {
                      p <- .fam$linkinv(drop(Xm %*% B))
                      SW * ((A - p) / (1 - p)) * Xb
                    },
                    ATC = function(B, Xm, Xb = Xm, A, SW) {
                      p <- .fam$linkinv(drop(Xm %*% B))
                      SW * ((A - p) / p) * Xb
                    },
                    ATO = function(B, Xm, Xb = Xm, A, SW) {
                      p <- .fam$linkinv(drop(Xm %*% B))
                      SW * (A * (1 - p) - (1 - A) * p) * Xb
                    })

  obj_bal <- function(B, Xm, Xb = Xm, A, SW) {
    gbar <- colMeans(psi_bal(B, Xm, Xb, A, SW))
    sqrt(sum(gbar^2))
  }

  # Initialize coefs using glm
  par_glm <- .get_glm_starting_values(X = mod_covs, Y = treat, w = s.weights,
                                      family = .fam)

  # Slightly improve glm coefs to move closer to optimal
  alpha.func <- function(alpha) obj_bal(par_glm * alpha, mod_covs, bal_covs, treat, s.weights)
  par_alpha <- par_glm * optimize(alpha.func, interval = c(.8, 1.1))$min

  solved <- FALSE
  if (solver == "multiroot") {
    out <- suppressWarnings({
      try(verbosely({
        rootSolve::multiroot(f = function(...) colMeans(psi_bal(...)),
                             start = par_alpha,
                             Xm = mod_covs,
                             Xb = bal_covs,
                             A = treat,
                             SW = s.weights,
                             rtol = reltol,
                             atol = reltol,
                             ctol = reltol)
      }, verbose = FALSE), silent = TRUE)
    })

    if (!null_or_error(out) && utils::hasName(out, "root") &&
        utils::hasName(out, "estim.precis") &&
        is_number(out[["estim.precis"]]) &&
        out[["estim.precis"]] < 1e-5) {
      solved <- TRUE
      par_alpha <- out[["root"]]
    }
  }

  # Optimize balance objective
  out <- optim(par = par_alpha,
               fn = obj_bal,
               method = "BFGS",
               control = list(maxit = if (solved) 0L else maxit,
                              reltol = reltol,
                              trace = as.integer(!over && verbose)),
               Xm = mod_covs,
               Xb = bal_covs,
               A = treat,
               SW = s.weights)

  par_out <- out$par

  if (over) {
    #Generalized linear model score
    psi_glm <- function(B, Xm, A, SW) {
      lin_pred <- drop(Xm %*% B)
      p <- .fam$linkinv(lin_pred)
      (SW * (A - p) * .fam$mu.eta(lin_pred) / .fam$variance(p)) * Xm
    }

    # Combine LR and balance
    psi <- function(B, Xm, Xb = Xm, A, SW) {
      cbind(psi_glm(B, Xm, A, SW), psi_bal(B, Xm, Xb, A, SW))
    }

    Sigma <- function(B, Xm, Xb = Xm, A, SW) {
      lp <- drop(Xm %*% B)
      p <- .fam$linkinv(lp)
      g <- .fam$mu.eta(lp) / .fam$variance(p)

      S11 <- crossprod(SW * g * (p * (1 - p)) * Xm, SW * g * Xm)
      S12 <- switch(estimand,
                    ATE = crossprod(SW * g * Xm, SW * Xb),
                    ATT = crossprod(SW * g * Xm, SW * p * Xb),
                    ATC = crossprod(SW * g * Xm, SW * (1 - p) * Xb),
                    ATO = crossprod(SW * g * Xm, SW * p * (1 - p) * Xb))
      S21 <- t(S12)
      S22 <- switch(estimand,
                    ATE = crossprod(SW / (p * (1 - p)) * Xb, SW * Xb),
                    ATT = crossprod(SW * (p / (1 - p)) * Xb, SW * Xb),
                    ATC = crossprod(SW * ((1 - p) / p) * Xb, SW * Xb),
                    ATO = crossprod(SW * (p * (1 - p)) * Xb, SW * Xb))

      rbind(cbind(S11, S12),
            cbind(S21, S22)) / N
    }

    obj <- function(B, Xm, Xb = Xm, A, SW, invS = NULL) {
      if (is_null(invS)) {
        invS <- generalized_inverse(Sigma(B, Xm, Xb, A, SW))
      }

      gbar <- colMeans(psi(B, Xm, Xb, A, SW))

      sqrt(drop(t(gbar) %*% invS %*% gbar))
    }

    invS <- {
      if (twostep) generalized_inverse(Sigma(par_alpha, mod_covs, bal_covs, treat, s.weights))
      else NULL
    }

    start.list <- {
      if (max(abs(par_alpha - par_out)) < 1e-6) list(par_out)
      else list(par_alpha, par_out)
    }

    out <- lapply(start.list, function(par_) {
      optim(par = par_,
            fn = obj,
            method = "BFGS",
            control = list(maxit = maxit,
                           reltol = reltol,
                           trace = as.integer(verbose)),
            Xm = mod_covs,
            Xb = bal_covs,
            A = treat,
            SW = s.weights,
            invS = invS)
    })

    out <- out[[which.min(unlist(grab(out, "value")))]]

    par_out <- out$par
  }

  p.score <- .fam$linkinv(drop(mod_covs %*% par_out))

  .check_cbps_converged(out, over)

  w <- .get_w_from_ps_internal_bin(p.score, treat, estimand = estimand)

  Mparts <- if (!over) {list(
    psi_treat = function(Btreat, Xtreat, A, SW) {
      psi_bal(Btreat, Xtreat, Xtreat, A, SW)
    },
    wfun = function(Btreat, Xtreat, A) {
      ps <- .fam$linkinv(drop(Xtreat %*% Btreat))
      .get_w_from_ps_internal_bin(ps, A, estimand = estimand)
    },
    dw_dBtreat = function(Btreat, Xtreat, A, SW) {
      XB <- drop(Xtreat %*% Btreat)
      ps <- .fam$linkinv(XB)
      .dw_dp_bin(ps, A, estimand = estimand) * .fam$mu.eta(XB) * Xtreat
    },
    hess_treat = function(Btreat, Xtreat, A, SW) {
      XB <- drop(Xtreat %*% Btreat)
      ps <- .fam$linkinv(XB)

      dw <- .dw_dp_bin(ps, A, estimand = estimand) * .fam$mu.eta(XB) * SW
      crossprod(Xtreat, dw * (2 * A - 1) * Xtreat)
    },
    Xtreat = mod_covs,
    A = treat,
    btreat = par_out
  )}

  list(w = w, ps = p.score, fit.obj = out,
       Mparts = Mparts)
}

weightit2cbps.cens <- function(covs, treat, s.weights, subset, missing, verbose,
                               estimand = NULL, focal = NULL, ...) {

  cens <- .make_cens_treat(treat)[subset]
  covs <- covs[subset, , drop = FALSE]
  s.weights <- s.weights[subset]

  out <- .cens_degenerate_out(cens)

  if (is_not_null(out)) {
    return(out)
  }

  missing <- .process_missing2(missing, covs)

  if (missing == "ind") {
    covs <- add_missing_indicators(covs)
  }

  #`focal` and `treat` are deliberately omitted: any quantile terms must be defined
  #by the full at-risk sample, which is the target here.
  covs <- covs |>
    .apply_moments_int_quantile(moments = ...get("moments"),
                                int = ...get("int"),
                                quantile = ...get("quantile"),
                                s.weights = s.weights) |>
    .make_covs_full_rank()

  mod_covs <- cbind(`(Intercept)` = 1, scale(svd(covs)$u))
  bal_covs <- mod_covs

  solver <- ...get("solver", NULL)
  if (is_null(solver)) {
    solver <- {
      if (rlang::is_installed("rootSolve")) "multiroot"
      else "optim"
    }
  }
  else {
    solver <- arg::match_arg(solver, c("optim", "multiroot"))

    if (solver == "multiroot") {
      rlang::check_installed("rootSolve")
    }
  }

  over <- ...get("over", FALSE)
  arg::arg_flag(over)

  twostep <- ...get("twostep", TRUE)

  if (over) {
    arg::arg_flag(twostep)
  }
  else if (!isTRUE(twostep)) {
    arg::wrn("{.arg twostep} is ignored when {.code over = FALSE}")
  }

  reltol <- ...get("reltol", 1e-10)
  arg::arg_number(reltol)

  maxit <- ...get("maxit", 5e3L)
  arg::arg_count(maxit)

  N <- sum(s.weights)

  link <- ...get("link", "logit")

  if (rlang::is_string(link)) {
    arg::arg_element(link, c("logit", "probit", "cloglog", "loglog", "cauchit",
                             "log", "clog", "identity", "softplus"))

    link <- .make_link(link)
  }
  else if (inherits(link, "family") && is_not_null(link$linkfun) &&
           is_not_null(link$linkinv) && is_not_null(link$mu.eta) &&
           is_not_null(link$valideta)) {
    link <- list(linkfun = link$linkfun,
                 linkinv = link$linkinv,
                 mu.eta = link$mu.eta,
                 valideta = link$valideta,
                 name = link$link)
    class(link) <- "link-glm"
  }
  else if (!inherits(link, "link-glm")) {
    arg::err('{.arg link} must be a string or an object of class {.cls link-glm}')
  }

  .fam <- quasibinomial(link)

  # Balance condition for the censoring target: the inverse probability of
  # censoring weights must reproduce the full at-risk sample's covariate totals,
  #
  #   sum_i SW_i * [(1 - C_i)/(1 - p_i) - 1] * X_i = 0
  #
  # which is the negative of the ATT condition with the censored units as focal.
  # `p` is evaluated only where C == 0 because the first term is 0 elsewhere; this
  # also keeps unbounded links (e.g., `link = "identity"`) from producing 0/0.
  psi_bal <- function(B, Xm, Xb = Xm, A, SW) {
    p <- rep.int(0, length(A))
    p[A == 0] <- .fam$linkinv(drop(Xm[A == 0, , drop = FALSE] %*% B))

    SW * ((1 - A) / (1 - p) - 1) * Xb
  }

  obj_bal <- function(B, Xm, Xb = Xm, A, SW) {
    gbar <- colMeans(psi_bal(B, Xm, Xb, A, SW))
    sqrt(sum(gbar^2))
  }

  # Initialize coefs using glm
  par_glm <- .get_glm_starting_values(X = mod_covs, Y = cens, w = s.weights,
                                      family = .fam)

  # Slightly improve glm coefs to move closer to optimal
  alpha.func <- function(alpha) obj_bal(par_glm * alpha, mod_covs, bal_covs, cens, s.weights)
  par_alpha <- par_glm * optimize(alpha.func, interval = c(.8, 1.1))$min

  solved <- FALSE
  if (solver == "multiroot") {
    out <- suppressWarnings({
      try(verbosely({
        rootSolve::multiroot(f = function(...) colMeans(psi_bal(...)),
                             start = par_alpha,
                             Xm = mod_covs,
                             Xb = bal_covs,
                             A = cens,
                             SW = s.weights,
                             rtol = reltol,
                             atol = reltol,
                             ctol = reltol)
      }, verbose = FALSE), silent = TRUE)
    })

    if (!null_or_error(out) && utils::hasName(out, "root") &&
        utils::hasName(out, "estim.precis") &&
        is_number(out[["estim.precis"]]) &&
        out[["estim.precis"]] < 1e-5) {
      solved <- TRUE
      par_alpha <- out[["root"]]
    }
  }

  # Optimize balance objective
  out <- optim(par = par_alpha,
               fn = obj_bal,
               method = "BFGS",
               control = list(maxit = if (solved) 0L else maxit,
                              reltol = reltol,
                              trace = as.integer(!over && verbose)),
               Xm = mod_covs,
               Xb = bal_covs,
               A = cens,
               SW = s.weights)

  par_out <- out$par

  if (over) {
    #Generalized linear model score
    psi_glm <- function(B, Xm, A, SW) {
      lin_pred <- drop(Xm %*% B)
      p <- .fam$linkinv(lin_pred)
      (SW * (A - p) * .fam$mu.eta(lin_pred) / .fam$variance(p)) * Xm
    }

    # Combine LR and balance
    psi <- function(B, Xm, Xb = Xm, A, SW) {
      cbind(psi_glm(B, Xm, A, SW), psi_bal(B, Xm, Xb, A, SW))
    }

    Sigma <- function(B, Xm, Xb = Xm, A, SW) {
      lp <- drop(Xm %*% B)
      p <- .fam$linkinv(lp)
      g <- .fam$mu.eta(lp) / .fam$variance(p)

      S11 <- crossprod(SW * g * (p * (1 - p)) * Xm, SW * g * Xm)

      #The censoring balance condition is the negative of the ATT's, so the
      #cross-term flips sign while the balance block, being quadratic in it, does not.
      S12 <- -crossprod(SW * g * Xm, SW * p * Xb)
      S21 <- t(S12)
      S22 <- crossprod(SW * (p / (1 - p)) * Xb, SW * Xb)

      rbind(cbind(S11, S12),
            cbind(S21, S22)) / N
    }

    obj <- function(B, Xm, Xb = Xm, A, SW, invS = NULL) {
      if (is_null(invS)) {
        invS <- generalized_inverse(Sigma(B, Xm, Xb, A, SW))
      }

      gbar <- colMeans(psi(B, Xm, Xb, A, SW))

      sqrt(drop(t(gbar) %*% invS %*% gbar))
    }

    invS <- {
      if (twostep) generalized_inverse(Sigma(par_alpha, mod_covs, bal_covs, cens, s.weights))
      else NULL
    }

    start.list <- {
      if (max(abs(par_alpha - par_out)) < 1e-6) list(par_out)
      else list(par_alpha, par_out)
    }

    out <- lapply(start.list, function(par_) {
      optim(par = par_,
            fn = obj,
            method = "BFGS",
            control = list(maxit = maxit,
                           reltol = reltol,
                           trace = as.integer(verbose)),
            Xm = mod_covs,
            Xb = bal_covs,
            A = cens,
            SW = s.weights,
            invS = invS)
    })

    out <- out[[which.min(unlist(grab(out, "value")))]]

    par_out <- out$par
  }

  p.score <- .fam$linkinv(drop(mod_covs %*% par_out))

  .check_cbps_converged(out, over)

  w <- .get_w_from_ps_internal_cens(p.score, cens)

  Mparts <- if (!over) {list(
    psi_treat = function(Btreat, Xtreat, A, SW) {
      psi_bal(Btreat, Xtreat, Xtreat, A, SW)
    },
    wfun = function(Btreat, Xtreat, A) {
      .get_w_from_ps_internal_cens(.fam$linkinv(drop(Xtreat %*% Btreat)), A)
    },
    dw_dBtreat = function(Btreat, Xtreat, A, SW) {
      XB <- drop(Xtreat %*% Btreat)
      ps <- .fam$linkinv(XB)

      .dw_dp_cens(ps, A) * .fam$mu.eta(XB) * Xtreat
    },
    hess_treat = function(Btreat, Xtreat, A, SW) {
      XB <- drop(Xtreat %*% Btreat)
      ps <- .fam$linkinv(XB)

      dw <- .dw_dp_cens(ps, A) * .fam$mu.eta(XB) * SW

      crossprod(Xtreat, dw * Xtreat)
    },
    Xtreat = mod_covs,
    A = cens,
    btreat = par_out
  )}

  list(w = w, ps = p.score, fit.obj = out,
       Mparts = Mparts)
}

weightit2cbps.multi <- function(covs, treat, s.weights, estimand, focal, subset,
                                missing, verbose, ...) {

  covs <- covs[subset, , drop = FALSE]
  treat <- droplevels(treat[subset])
  s.weights <- s.weights[subset]

  missing <- .process_missing2(missing, covs)

  if (missing == "ind") {
    covs <- add_missing_indicators(covs)
  }

  covs <- covs |>
    .apply_moments_int_quantile(moments = ...get("moments"),
                                int = ...get("int"),
                                quantile = ...get("quantile"),
                                s.weights = s.weights, focal = focal,
                                treat = treat) |>
    .make_covs_full_rank()

  mod_covs <- cbind(`(Intercept)` = 1, scale(svd(covs)$u))
  bal_covs <- mod_covs

  solver <- ...get("solver", NULL)
  if (is_null(solver)) {
    solver <- {
      if (rlang::is_installed("rootSolve")) "multiroot"
      else "optim"
    }
  }
  else {
    solver <- arg::match_arg(solver, c("optim", "multiroot"))

    if (solver == "multiroot") {
      rlang::check_installed("rootSolve")
    }
  }

  over <- ...get("over", FALSE)
  arg::arg_flag(over)

  twostep <- ...get("twostep", TRUE)

  if (over) {
    arg::arg_flag(twostep)
  }
  else if (!isTRUE(twostep)) {
    arg::wrn("{.arg twostep} is ignored when {.code over = FALSE}")
  }

  reltol <- ...get("reltol", 1e-10)
  arg::arg_number(reltol)

  maxit <- ...get("maxit", 1e3L)
  arg::arg_count(maxit)

  N <- sum(s.weights)

  #Function to compute predicted probabilities
  get_pp <- function(B, Xm) {
    qq <- exp(Xm %*% matrix(B, nrow = ncol(Xm)))

    pp <- cbind(1, qq) / (1 + rowSums(qq))

    colnames(pp) <- levels(treat)
    pp
  }

  # Balance measured between all combinations of treatment groups
  combs <- {
    if (over) utils::combn(levels(treat), 2L, simplify = FALSE)
    else lapply(levels(treat)[-1L], function(i) c(levels(treat)[1L], i))
  }

  psi_bal <- switch(estimand,
                    ATE = function(B, Xm, Xb = Xm, A, SW) {
                      pp <- get_pp(B, Xm)

                      do.call("cbind", lapply(combs, function(co) {
                        SW * ((A == co[1L]) / pp[, co[1L]] - (A == co[2L]) / pp[, co[2L]]) * Xb
                      }))
                    },
                    ATO = function(B, Xm, Xb = Xm, A, SW) {
                      pp <- get_pp(B, Xm)

                      do.call("cbind", lapply(combs, function(co) {
                        SW * ((A == co[1L]) / pp[, co[1L]] - (A == co[2L]) / pp[, co[2L]]) * Xb / rowSums(1 / pp)
                      }))
                    },
                    function(B, Xm, Xb = Xm, A, SW) {
                      pp <- get_pp(B, Xm)

                      do.call("cbind", lapply(combs, function(co) {
                        SW * pp[, focal] * ((A == co[1L]) / pp[, co[1L]] - (A == co[2L]) / pp[, co[2L]]) * Xb
                      }))
                    })

  obj_bal <- function(B, Xm, Xb = Xm, A, SW) {
    gbar <- colMeans(psi_bal(B, Xm, Xb, A, SW))
    sqrt(sum(gbar^2))
  }

  # Initialize coefs using multinomial logistic regression
  par_glm <- .multinom_weightit.fit(mod_covs, treat, weights = s.weights,
                                    hess = FALSE)$coefficients

  # Slightly improve glm coefs to move closer to optimal
  alpha.func <- function(alpha) obj_bal(par_glm * alpha, Xm = mod_covs, Xb = bal_covs,
                                        A = treat, SW = s.weights)
  par_alpha <- par_glm * optimize(alpha.func, interval = c(.8, 1.1))$min

  solved <- FALSE
  if (solver == "multiroot") {
    out <- suppressWarnings({
      try(verbosely({
        rootSolve::multiroot(f = function(...) colMeans(psi_bal(...)),
                             start = par_alpha,
                             Xm = mod_covs,
                             Xb = bal_covs,
                             A = treat,
                             SW = s.weights,
                             rtol = reltol,
                             atol = reltol,
                             ctol = reltol)
      }, verbose = FALSE), silent = TRUE)
    })

    if (!null_or_error(out) && utils::hasName(out, "root") &&
        utils::hasName(out, "estim.precis") &&
        is_number(out[["estim.precis"]]) &&
        out[["estim.precis"]] < 1e-5) {
      solved <- TRUE
      par_alpha <- out[["root"]]
    }
  }

  # Optimize balance objective
  out <- optim(par = par_alpha,
               fn = obj_bal,
               method = "BFGS",
               control = list(maxit = if (solved) 0L else maxit,
                              reltol = reltol,
                              trace = as.integer(!over && verbose)),
               Xm = mod_covs,
               Xb = bal_covs,
               A = treat,
               SW = s.weights)

  par_out <- out$par

  if (over) {
    #Multinomial logistic regression score
    psi_mlr <- function(B, Xm, A, SW) {
      pp <- get_pp(B, Xm)

      do.call("cbind", lapply(levels(treat), function(i) {
        SW * ((A == i) - pp[, i]) * Xm
      }))
    }

    # Combine LR and balance
    psi <- function(B, Xm, Xb = Xm, A, SW) {
      cbind(psi_mlr(B, Xm, A, SW),
            psi_bal(B, Xm, Xb, A, SW))
    }

    Sigma <- function(B, Xm, Xb = Xm, A, SW) {
      pp <- get_pp(B, Xm)

      if (estimand == "ATO") {
        wden <- rowSums(1 / pp)
      }

      swXmXb <- switch(estimand,
                       ATE = crossprod(SW * Xm, SW * Xb),
                       ATO = crossprod(SW * Xm, SW * Xb / wden),
                       crossprod(SW * Xm, SW * pp[, focal] * Xb))

      S <- list()

      for (i in levels(treat)) {
        for (j in levels(treat)) {
          S[[sprintf("m%s_m%s", i, j)]] <- {
            if      (i == j) crossprod(SW * (pp[, i] * (1 - pp[, i])) *  Xm, SW * Xm)
            else if (i < j) -crossprod(SW * (pp[, i] * pp[, j]) * Xm, SW * Xm)
            else t(S[[sprintf("m%s_m%s", j, i)]])
          }
        }
      }

      for (i in levels(treat)) {
        for (jj in combs) {
          m <- {
            if      (i == jj[1L])  swXmXb
            else if (i == jj[2L]) -swXmXb
            else matrix(0, ncol(Xm), ncol(Xb))
          }
          S[[sprintf("m%s_b%s%s", i, jj[1L], jj[2L])]] <- m
          S[[sprintf("b%s%s_m%s", jj[1L], jj[2L], i)]] <- t(m)
        }
      }

      for (ii in combs) {
        for (jj in combs) {
          m <- switch(estimand,
                      ATE = {
                        if (identical(ii, jj))    crossprod(SW * (1 / pp[, ii[1L]] + 1 / pp[, ii[2L]]) * Xb,
                                                            SW * Xb)
                        else if (ii[1L] == jj[1L])  crossprod(SW * (1 / pp[, ii[1L]]) * Xb, SW * Xb)
                        else if (ii[1L] == jj[2L]) -crossprod(SW * (1 / pp[, ii[1L]]) * Xb, SW * Xb)
                        else if (ii[2L] == jj[1L]) -crossprod(SW * (1 / pp[, ii[2L]]) * Xb, SW * Xb)
                        else if (ii[2L] == jj[2L])  crossprod(SW * (1 / pp[, ii[2L]]) * Xb, SW * Xb)
                        else sq_matrix(0, n = ncol(Xb))
                      },
                      ATO = {
                        if (identical(ii, jj))    crossprod(SW * (1 / pp[, ii[1L]] + 1 / pp[, ii[2L]]) * Xb,
                                                            SW * Xb / wden)
                        else if (ii[1L] == jj[1L])  crossprod(SW * (1 / pp[, ii[1L]]) * Xb, SW * Xb / wden)
                        else if (ii[1L] == jj[2L]) -crossprod(SW * (1 / pp[, ii[1L]]) * Xb, SW * Xb / wden)
                        else if (ii[2L] == jj[1L]) -crossprod(SW * (1 / pp[, ii[2L]]) * Xb, SW * Xb / wden)
                        else if (ii[2L] == jj[2L])  crossprod(SW * (1 / pp[, ii[2L]]) * Xb, SW * Xb / wden)
                        else sq_matrix(0, n = ncol(Xb))
                      },
                      {
                        if (identical(ii, jj)) crossprod(SW * (1 / pp[, ii[1L]] + 1 / pp[, ii[2L]]) * pp[, focal] * Xb,
                                                         SW * pp[, focal] * Xb)
                        else if (ii[1L] == jj[1L])  crossprod(SW * (1 / pp[, ii[1L]]) * pp[, focal] * Xb, SW * pp[, focal] * Xb)
                        else if (ii[1L] == jj[2L]) -crossprod(SW * (1 / pp[, ii[1L]]) * pp[, focal] * Xb, SW * pp[, focal] * Xb)
                        else if (ii[2L] == jj[1L]) -crossprod(SW * (1 / pp[, ii[2L]]) * pp[, focal] * Xb, SW * pp[, focal] * Xb)
                        else if (ii[2L] == jj[2L])  crossprod(SW * (1 / pp[, ii[2L]]) * pp[, focal] * Xb, SW * pp[, focal] * Xb)
                        else sq_matrix(0, n = ncol(Xb))
                      })
          S[[sprintf("b%s%s_b%s%s", ii[1L], ii[2L], jj[1L], jj[2L])]] <- m
          S[[sprintf("b%s%s_b%s%s", jj[1L], jj[2L], ii[1L], ii[2L])]] <- m
        }
      }

      nms <- c(sprintf("m%s", levels(treat)),
               sprintf("b%s", vapply(combs, paste0, character(1L), collapse = "")))

      do.call("rbind", lapply(nms, function(i) {
        do.call("cbind", lapply(nms, function(j) {
          S[[sprintf("%s_%s", i, j)]]
        }))
      })) / N
    }

    obj <- function(B, Xm, Xb = Xm, A, SW, invS = NULL) {
      if (is_null(invS)) {
        invS <- generalized_inverse(Sigma(B, Xm, Xb, A, SW))
      }

      gbar <- colMeans(psi(B, Xm, Xb, A, SW))

      sqrt(drop(t(gbar) %*% invS %*% gbar)) #use sqrt to improve convergence
    }

    invS <- {
      if (twostep) generalized_inverse(Sigma(par_alpha, mod_covs, bal_covs,
                                             treat, s.weights))
      else NULL
    }

    start.list <- {
      if (max(abs(par_alpha - par_out)) < 1e-6) list(par_out)
      else list(par_alpha, par_out)
    }

    out <- lapply(start.list, function(par_) {
      optim(par = par_,
            fn = obj,
            method = "BFGS",
            control = list(maxit = maxit,
                           reltol = reltol,
                           trace = as.integer(verbose)),
            Xm = mod_covs,
            Xb = bal_covs,
            A = treat,
            SW = s.weights,
            invS = invS)
    })

    out <- out[[which.min(unlist(grab(out, "value")))]]

    par_out <- out$par
  }

  .check_cbps_converged(out, over)

  pp <- get_pp(par_out, mod_covs)

  w <- .get_w_from_ps_internal_multi(pp, treat,
                                     estimand = estimand,
                                     focal = focal)

  out$pp <- pp

  Mparts <- if (!over) {list(
    psi_treat = function(Btreat, Xtreat, A, SW) {
      psi_bal(Btreat, Xtreat, Xtreat, A, SW)
    },
    wfun = function(Btreat, Xtreat, A) {
      ps <- get_pp(Btreat, Xtreat)
      .get_w_from_ps_internal_multi(ps, A, estimand = estimand, focal = focal)
    },
    dw_dBtreat = function(Btreat, Xtreat, A, SW) {
      ps <- get_pp(Btreat, Xtreat)
      dw <- .dw_dp_multi(ps, A, estimand = estimand, focal = focal)

      do.call("cbind", lapply(levels(A)[-1L], function(i) {
        Xtreat * Reduce("+", lapply(levels(A), function(j) {
          dw[, j] * ps[, j] * ((i == j) - ps[, i])
        }))
      }))
    },
    hess_treat = function(Btreat, Xtreat, A, SW) {
      ps <- get_pp(Btreat, Xtreat)
      dw <- .dw_dp_multi(ps, A, estimand = estimand, focal = focal)

      dpsi_dw <- do.call("cbind", lapply(levels(A)[-1L], function(i) {
        ((A == levels(A)[1L]) - (A == i)) * SW * Xtreat
      }))

      dw_dB <- do.call("cbind", lapply(levels(A)[-1L], function(i) {
        Xtreat * Reduce("+", lapply(levels(A), function(j) {
          dw[, j] * ps[, j] * ((i == j) - ps[, i])
        }))
      }))

      crossprod(dpsi_dw, dw_dB)
    },
    Xtreat = mod_covs,
    A = treat,
    btreat = par_out
  )}

  list(w = w, fit.obj = out,
       Mparts = Mparts)
}

weightit2cbps.cont <- function(covs, treat, s.weights, subset, missing, verbose, ...) {

  covs <- covs[subset, , drop = FALSE]
  treat <- as.numeric(treat[subset])
  s.weights <- s.weights[subset]

  missing <- .process_missing2(missing, covs)

  if (missing == "ind") {
    covs <- add_missing_indicators(covs)
  }

  covs <- covs |>
    .apply_moments_int_quantile(moments = ...get("moments"),
                                int = ...get("int")) |>
    .make_covs_full_rank()

  treat <- scale_w(treat, s.weights)

  for (i in seq_col(covs)) {
    covs[, i] <- scale_w(covs[, i], s.weights)
  }

  mod_covs <- cbind(`(Intercept)` = 1, scale(svd(covs)$u))

  bal_covs <- mod_covs

  solver <- ...get("solver", NULL)
  if (is_null(solver)) {
    solver <- {
      if (rlang::is_installed("rootSolve")) "multiroot"
      else "optim"
    }
  }
  else {
    solver <- arg::match_arg(solver, c("optim", "multiroot"))

    if (solver == "multiroot") {
      rlang::check_installed("rootSolve")
    }
  }

  over <- ...get("over", FALSE)
  arg::arg_flag(over)

  twostep <- ...get("twostep", TRUE)

  if (over) {
    arg::arg_flag(twostep)
  }
  else if (!isTRUE(twostep)) {
    arg::wrn("{.arg twostep} is ignored when {.code over = FALSE}")
  }

  reltol <- ...get("reltol", 1e-10)
  arg::arg_number(reltol)

  maxit <- ...get("maxit", 1e4L)
  arg::arg_count(maxit)

  s.weights <- s.weights / mean_fast(s.weights)

  squish_tol <- 50

  #The marginal mean and variance of the treatment (the numerator of the weights)
  #are set to their sample values rather than optimized over. At an exact solution
  #of the balance conditions they take these values anyway. When the balance
  #conditions cannot be solved, optimizing over them let the optimizer give up
  #their moment conditions instead, shrinking the marginal variance until every
  #weight was 0 (or all the weight was on a few units with treatment values near
  #the mean), which balances the covariates trivially.
  un_p <- mean_fast(s.weights * treat)
  un_s2 <- mean_fast(s.weights * (treat - un_p)^2)
  log.dens.num <- squish(dnorm(treat, un_p, sqrt(un_s2), log = TRUE),
                         lo = -Inf, hi = squish_tol)

  get_w <- function(B, Xm, A) {
    s2 <- exp(B[1L])
    p <- drop(Xm %*% B[-1L])
    log.dens.denom <- squish(dnorm(A, p, sqrt(s2), log = TRUE),
                             lo = -squish_tol, hi = Inf)

    exp(log.dens.num - log.dens.denom)
  }

  # Balance condition
  psi_bal <- function(B, Xm, Xb = Xm, A, SW) {
    s2 <- exp(B[1L])
    p <- drop(Xm %*% B[-1L])

    cbind(SW * (A - p)^2 - s2,
          SW * get_w(B, Xm, A) * A * Xb)
  }

  obj_bal <- function(B, Xm, Xb = Xm, A, SW) {
    gbar <- colMeans(psi_bal(B, Xm, Xb, A, SW))
    sqrt(sum(gbar^2))
  }

  # Initialize coefs using linear regression
  init.fit <- lm.wfit(mod_covs, treat, w = s.weights)
  par_glm <- c(`log(s_r^2)` = log(var(init.fit$residuals)),
               init.fit$coefficients)

  # Slightly improve glm coefs to move closer to optimal
  alpha.func <- function(alpha) obj_bal(par_glm * alpha, mod_covs, bal_covs, treat, s.weights)
  par_alpha <- par_glm * optimize(alpha.func, interval = c(.8, 1.1))$min

  solved <- FALSE
  if (solver == "multiroot") {
    out <- suppressWarnings({
      try(verbosely({
        rootSolve::multiroot(f = function(...) colMeans(psi_bal(...)),
                             start = par_alpha,
                             Xm = mod_covs,
                             Xb = bal_covs,
                             A = treat,
                             SW = s.weights,
                             rtol = reltol,
                             atol = reltol,
                             ctol = reltol)
      }, verbose = FALSE), silent = TRUE)
    })

    if (!null_or_error(out) && utils::hasName(out, "root") &&
        utils::hasName(out, "estim.precis") &&
        is_number(out[["estim.precis"]]) &&
        out[["estim.precis"]] < 1e-5) {
      solved <- TRUE
      par_alpha <- out[["root"]]
    }
  }

  # Optimize balance objective
  out <- optim(par = par_alpha,
               fn = obj_bal,
               method = "BFGS",
               control = list(maxit = if (solved) 0L else maxit,
                              reltol = reltol,
                              trace = as.integer(!over && verbose)),
               Xm = mod_covs,
               Xb = bal_covs,
               A = treat,
               SW = s.weights)

  par_out <- out$par

  if (over) {

    #Linear regression score
    psi_lm <- function(B, Xm, A, SW) {
      p <- drop(Xm %*% B[-1L])

      SW * (A - p) * Xm
    }

    # Combine LR and balance
    psi <- function(B, Xm, Xb = Xm, A, SW) {
      cbind(psi_lm(B, Xm, A, SW), psi_bal(B, Xm, Xb, A, SW))
    }

    Sigma <- function(B, Xm, Xb = Xm, A, SW) {
      crossprod(psi(B, Xm, Xb, A, SW))
    }

    obj <- function(B, Xm, Xb = Xm, A, SW, invS = NULL) {
      psi0 <- psi(B, Xm, Xb, A, SW)

      if (is_null(invS)) {
        invS <- generalized_inverse(crossprod(psi0))
      }

      gbar <- colMeans(psi0)
      sqrt(drop(t(gbar) %*% invS %*% gbar))
    }

    invS <- {
      if (twostep) generalized_inverse(Sigma(par_alpha, mod_covs, bal_covs, treat, s.weights))
      else NULL
    }

    start.list <- {
      if (max(abs(par_alpha - par_out)) < 1e-6) list(par_out)
      else list(par_alpha, par_out)
    }

    out <- lapply(start.list, function(par_) {
      optim(par = par_,
            fn = obj,
            method = "BFGS",
            control = list(maxit = maxit,
                           reltol = reltol,
                           trace = as.integer(verbose)),
            Xm = mod_covs,
            Xb = bal_covs,
            A = treat,
            SW = s.weights,
            invS = invS)
    })

    out <- out[[which.min(unlist(grab(out, "value")))]]

    par_out <- out$par
  }

  .check_cbps_converged(out, over)

  w <- get_w(par_out, mod_covs, treat)

  Mparts <- NULL

  list(w = w, fit.obj = out,
       Mparts = Mparts)
}

weightitMSM2cbps <- function(covs.list, treat.list, s.weights, subset, missing, verbose,
                             atrisk.list = NULL, ...) {

  s.weights <- s.weights[subset]
  treat.types <- character(length(treat.list))

  n <- sum(subset)

  #A censoring time point at which no unit under observation is censored needs no
  #weighting at all: its factor is identically 1. Such a block is given zero
  #parameters, since its balance condition would otherwise drive the censoring
  #probability to 0 and the coefficients to -Inf.
  degenerate <- rep.int(FALSE, length(treat.list))

  #Units still under observation when each model is fit. Without censoring every
  #unit is at risk at every time point and everything below reduces to the
  #original computation exactly.
  atrisk <- lapply(seq_along(covs.list), function(i) {
    if (is_null(atrisk.list)) rep.int(TRUE, n)
    else atrisk.list[[i]][subset]
  })

  for (i in seq_along(covs.list)) {
    treat.list[[i]] <- treat.list[[i]][subset]

    if (!has_treat_type(treat.list[[i]])) {
      treat.list[[i]] <- assign_treat_type(treat.list[[i]])
    }
    treat.types[i] <- get_treat_type(treat.list[[i]])

    r <- which(atrisk[[i]])

    if (treat.types[i] == "censoring") {
      degenerate[i] <- !any(.make_cens_treat(treat.list[[i]])[r] == 1)
    }

    #The covariates are prepared using the units under observation only: they are
    #the sample this time point's balance condition is evaluated on, and the
    #covariates of the already-censored units are missing, which `svd()` below
    #would not tolerate.
    covs_i <- covs.list[[i]][subset, , drop = FALSE][r, , drop = FALSE]

    if (.process_missing2(missing, covs_i) == "ind") {
      covs_i <- add_missing_indicators(covs_i)
    }

    if (treat.types[i] %in% c("binary", "multinomial", "multi-category", "censoring")) {
      covs_i <- covs_i |>
        .apply_moments_int_quantile(moments = ...get("moments"),
                                    int = ...get("int"),
                                    quantile = ...get("quantile"),
                                    s.weights = s.weights[r]) |>
        .make_covs_full_rank()
    }
    else {
      covs_i <- covs_i |>
        .apply_moments_int_quantile(moments = ...get("moments"),
                                    int = ...get("int")) |>
        .make_covs_full_rank()
    }

    treat.list[[i]] <- switch(
      treat.types[i],
      binary = {
        #Binarized among the units under observation only: `binarize()` counts a
        #missing value as a third level, and the treatment is legitimately missing
        #for units that have already been censored
        z <- treat.list[[i]]
        z[r] <- binarize(z[r], one = .get_treated_level(z[r], "ATE"))
        unclass(z)
      },
      `multi-category` =,
      multinomial = factor(treat.list[[i]]),
      continuous = {
        #Scaled among the units under observation, the sample the conditions use
        z <- treat.list[[i]]
        z[r] <- scale_w(z[r], s.weights[r])
        unclass(z)
      },
      censoring = .make_cens_treat(treat.list[[i]])
    )

    for (j in seq_col(covs_i)) {
      covs_i[, j] <- scale_w(covs_i[, j], s.weights[r])
    }

    #A time point with no covariates (an empty formula) contributes only the
    #intercept condition, i.e., that the weighted marginal treatment or censoring
    #probability match its unweighted counterpart. `svd()` cannot be called on a
    #zero-column matrix, and there is nothing for it to orthogonalize anyway. The
    #intercept-only shortcut `weightit.fit()` takes for a covariate-free model is not
    #available here, since one set of weights is estimated for all time points at
    #once and a single empty formula cannot stand in for the whole problem.
    covs_i <- {
      if (ncol(covs_i) == 0L) {
        matrix(1, nrow = nrow(covs_i), ncol = 1L,
               dimnames = list(NULL, "(Intercept)"))
      }
      else {
        cbind(`(Intercept)` = 1, scale(svd(covs_i)$u))
      }
    }

    #Scattered back with zeros outside the risk set, so those units contribute
    #nothing to this time point's balance condition. Every closure below relies on
    #this, together with `!is.na(A)` marking exactly the units under observation.
    covs.list[[i]] <- matrix(0, nrow = n, ncol = ncol(covs_i),
                             dimnames = list(NULL, colnames(covs_i)))
    covs.list[[i]][r, ] <- covs_i
  }

  solver <- ...get("solver", NULL)
  if (is_null(solver)) {
    solver <- {
      if (rlang::is_installed("rootSolve")) "multiroot"
      else "optim"
    }
  }
  else {
    solver <- arg::match_arg(solver, c("optim", "multiroot"))

    if (solver == "multiroot") {
      rlang::check_installed("rootSolve")
    }
  }

  over <- ...get("over", FALSE)
  arg::arg_flag(over)

  twostep <- ...get("twostep", TRUE)

  if (over) {
    arg::arg_flag(twostep)
  }
  else if (!isTRUE(twostep)) {
    arg::wrn("{.arg twostep} is ignored when {.code over = FALSE}")
  }

  reltol <- ...get("reltol", 1e-10)
  arg::arg_number(reltol)

  maxit <- ...get("maxit", 1e4L)
  arg::arg_count(maxit)

  coef_ind <- make_list(length(treat.list))
  for (i in seq_along(treat.list)) {
    coef_ind[[i]] <- length(unlist(coef_ind)) + switch(
      treat.types[i],
      binary = seq_col(covs.list[[i]]),
      `multi-category` =,
      multinomial = seq_len((nlevels(treat.list[[i]]) - 1L) * ncol(covs.list[[i]])),
      continuous = seq_len(1L + ncol(covs.list[[i]])),
      censoring = if (degenerate[i]) integer() else seq_col(covs.list[[i]])
    )
  }

  squish_tol <- 50

  #The root finder, which also supplies the starting values for the
  #over-identified CBPS, balances each level of a multi-category treatment against
  #the first; the optimizer, and so the over-identified CBPS, balances all pairs
  all_pairs <- FALSE

  get_p <- get_w <- get_psi_bal <- get_par_glm <- make_list(length(treat.list))

  for (i in seq_along(treat.list)) {
    if (treat.types[i] == "binary") {
      get_p[[i]] <- function(B, X, A) {
        plogis(drop(X %*% B))
      }

      get_w[[i]] <- function(p, A, B) {
        #1 outside the risk set, so the cumulative product is unaffected by time
        #points a unit had already dropped out of. `is.na(A)` marks exactly those
        #units. Logical rather than negative indexing: `-which(A == 1)` would
        #select everything when no unit is treated.
        w <- rep.int(1, length(A))

        ar <- !is.na(A)
        a1 <- ar & A == 1
        a0 <- ar & A == 0

        w[a1] <- 1 / p[a1]
        w[a0] <- 1 / (1 - p[a0])

        w
      }

      get_psi_bal[[i]] <- function(w, B, X, A, SW) {
        #Rows outside the risk set have `X == 0`, so neutralizing the missing `A`
        #is enough to make their contribution exactly 0 rather than `NA`
        A[is.na(A)] <- 0

        SW * w * (A - (1 - A)) * X
      }

      get_par_glm[[i]] <- function(X, A, SW) {
        ar <- !is.na(A)

        glm.fit(X[ar, , drop = FALSE], A[ar], family = quasibinomial(),
                weights = SW[ar])$coefficients
      }
    }
    else if (treat.types[i] %in% c("multinomial", "multi-category")) {
      get_p[[i]] <- function(B, X, A) {
        qq <- exp(X %*% matrix(B, nrow = ncol(X)))

        pp <- cbind(1, qq) / (1 + rowSums(qq))

        colnames(pp) <- levels(A)

        pp
      }

      get_w[[i]] <- function(p, A, B) {
        #1 outside the risk set; see the binary case
        w <- rep.int(1, length(A))

        for (a in levels(A)) {
          wa <- which(A == a)
          w[wa] <- 1 / p[wa, a]
        }

        w
      }

      get_psi_bal[[i]] <- function(w, B, X, A, SW) {
        #Each level against the first gives a square system (one condition per
        #parameter) that `multiroot()` can solve exactly; all pairs of levels give
        #the same roots but an objective that is symmetric in the levels, so the
        #optimizer's solution does not depend on the coding of the treatment when
        #no exact root is found. See `all_pairs` below.
        combs <- {
          if (all_pairs) utils::combn(levels(A), 2L, simplify = FALSE)
          else lapply(levels(A)[-1L], function(l) c(levels(A)[1L], l))
        }

        do.call("cbind", lapply(combs, function(co) {
          #Rows outside the risk set have `X == 0`; the indicators below are FALSE
          #rather than NA there, so their contribution is exactly 0
          SW * w * (!is.na(A) & A == co[1L]) * X -
            SW * w * (!is.na(A) & A == co[2L]) * X
        }))
      }

      get_par_glm[[i]] <- function(X, A, SW) {
        ar <- !is.na(A)

        .multinom_weightit.fit(X[ar, , drop = FALSE], droplevels(A[ar]), hess = FALSE,
                               weights = SW[ar])$coefficients
      }
    }
    else if (treat.types[i] == "continuous") {
      get_p[[i]] <- function(B, X, A) {
        drop(X %*% B[-1L])
      }

      #The marginal mean and variance of the treatment (the numerator of the
      #weights) are set to their values among the units under observation rather
      #than optimized over; see `weightit2cbps.cont()`. `local()` gives each time
      #point's function its own copy.
      get_w[[i]] <- local({
        A <- treat.list[[i]]
        ar <- !is.na(A)

        un_p <- sum(s.weights[ar] * A[ar]) / sum(s.weights[ar])
        un_s2 <- sum(s.weights[ar] * (A[ar] - un_p)^2) / sum(ar)

        log.dens.num <- squish(dnorm(A, un_p, sqrt(un_s2), log = TRUE),
                               lo = -Inf, hi = squish_tol)

        function(p, A, B) {
          ar <- !is.na(A)

          s2 <- exp(B[1L])
          log.dens.denom <- squish(dnorm(A, p, sqrt(s2), log = TRUE),
                                   lo = -squish_tol, hi = Inf)

          #1 outside the risk set; see the binary case
          w <- rep.int(1, length(A))
          w[ar] <- exp(log.dens.num[ar] - log.dens.denom[ar])

          w
        }
      })

      get_psi_bal[[i]] <- function(w, B, X, A, SW) {
        s2 <- exp(B[1L])
        p <- drop(X %*% B[-1L])

        ar <- !is.na(A)

        #The residual variance column does not involve `X`, so unlike the other
        #treatment types the rows outside the risk set have to be zeroed
        #explicitly rather than relying on `X == 0`
        A[!ar] <- 0

        out <- cbind(
          SW * (A - p)^2 - s2,
          SW * w * A * X)

        out[!ar, ] <- 0

        out
      }

      get_par_glm[[i]] <- function(X, A, SW) {
        ar <- !is.na(A)

        init.fit <- lm.wfit(X[ar, , drop = FALSE], A[ar], w = SW[ar])
        c(`log(s_r^2)` = log(var(init.fit$residuals)),
          init.fit$coefficients)
      }
    }
    else if (treat.types[i] == "censoring") {
      if (degenerate[i]) {
        #No unit under observation is censored here, so this time point contributes a
        #weight factor of exactly 1 and no parameters or conditions.
        get_p[[i]] <- function(B, X, A) {
          rep.int(0, length(A))
        }

        get_w[[i]] <- function(p, A, B) {
          rep.int(1, length(A))
        }

        get_psi_bal[[i]] <- function(w, B, X, A, SW) {
          matrix(0, nrow = length(A), ncol = 0L)
        }

        get_par_glm[[i]] <- function(X, A, SW) {
          numeric()
        }
      }
      else {
        get_p[[i]] <- function(B, X, A) {
          plogis(drop(X %*% B))
        }

        get_w[[i]] <- function(p, A, B) {
          #1 outside the risk set, 1/P(C = 0 | X) for the units still under
          #observation, and exactly 0 for those censored at this time point -- so the
          #cumulative product is 0 for every censored unit from here on
          w <- rep.int(1, length(A))

          ar <- !is.na(A)
          u <- ar & A == 0

          w[u] <- 1 / (1 - p[u])
          w[ar & A == 1] <- 0

          w
        }

        get_psi_bal[[i]] <- function(w, B, X, A, SW) {
          #This time point's censoring factor must make the units still under
          #observation reproduce the covariate totals of the whole risk set:
          #
          #  sum_{i in R_t} SW_i [(1 - C_ti)/(1 - e_t(X_ti)) - 1] X_ti = 0
          #
          #Note this uses the censoring factor rather than the cumulative weight
          #`w`. With the cumulative weight, the intercept row would instead demand
          #that the *total* weights average 1 over the risk set, which directly
          #contradicts the treatment conditions (whose weights do not average 1) and
          #leaves the system unsolvable. The treatment conditions still use the
          #cumulative weight, so they account for censoring; that is what makes this
          #simultaneous rather than a product of separate fits.
          ar <- !is.na(A)

          p <- plogis(drop(X %*% B))

          wc <- rep.int(1, length(A))
          wc[ar] <- (1 - A[ar]) / (1 - p[ar])

          #Outside the risk set `wc == 1` and `X == 0`, so those rows contribute 0
          SW * (wc - 1) * X
        }

        get_par_glm[[i]] <- function(X, A, SW) {
          ar <- !is.na(A)

          glm.fit(X[ar, , drop = FALSE], A[ar], family = quasibinomial(),
                  weights = SW[ar])$coefficients
        }
      }
    }
  }

  # Balance condition
  psi_bal <- function(B, X.list, A.list, SW) {
    w <- Reduce("*", lapply(seq_along(A.list), function(i) {
      Bi <- B[coef_ind[[i]]]
      p <- get_p[[i]](Bi, X.list[[i]], A.list[[i]])
      get_w[[i]](p, A.list[[i]], Bi)
    }), init = 1)

    do.call("cbind", lapply(seq_along(A.list), function(i) {
      get_psi_bal[[i]](w, B[coef_ind[[i]]], X.list[[i]], A.list[[i]], SW)
    }))
  }

  obj_bal <- function(B, X.list, A.list, SW) {
    gbar <- colMeans(psi_bal(B, X.list, A.list, SW))
    sqrt(sum(gbar^2))
  }

  # Initialize coefs using GLMs
  par_glm <- unlist(lapply(seq_along(treat.list), function(i) {
    get_par_glm[[i]](covs.list[[i]], treat.list[[i]], s.weights)
  }))

  # Slightly improve glm coefs to move closer to optimal
  alpha.func <- function(alpha) obj_bal(par_glm * alpha, covs.list, treat.list, s.weights)
  par_alpha <- par_glm * optimize(alpha.func, interval = c(.8, 1.1))$min

  solved <- FALSE
  if (solver == "multiroot") {
    out <- suppressWarnings({
      try(verbosely({
        rootSolve::multiroot(f = function(...) colMeans(psi_bal(...)),
                             start = par_alpha,
                             X.list = covs.list,
                             A.list = treat.list,
                             SW = s.weights,
                             rtol = reltol,
                             atol = reltol,
                             ctol = reltol)
      }, verbose = FALSE), silent = TRUE)
    })

    if (!null_or_error(out) && utils::hasName(out, "root") &&
        utils::hasName(out, "estim.precis") &&
        is_number(out[["estim.precis"]]) &&
        out[["estim.precis"]] < 1e-5) {
      solved <- TRUE
      par_alpha <- out[["root"]]
    }
  }

  all_pairs <- TRUE

  # Optimize balance objective
  out <- optim(par = par_alpha,
               fn = obj_bal,
               method = "BFGS",
               control = list(maxit = if (solved) 0L else maxit,
                              reltol = reltol,
                              trace = as.integer(!over && verbose)),
               X.list = covs.list,
               A.list = treat.list,
               SW = s.weights)

  par_out <- out$par

  if (over) {
    get_psi_glm <- make_list(length(treat.list))

    for (i in seq_along(treat.list)) {
      #Rows outside the risk set have `X == 0`, so it is enough to keep the other
      #factors from being `NA` there; see `get_psi_bal()` above.
      if (treat.types[i] == "censoring" && degenerate[i]) {
        get_psi_glm[[i]] <- function(p, X, A, SW) {
          matrix(0, nrow = length(A), ncol = 0L)
        }
      }
      else if (treat.types[i] %in% c("binary", "continuous", "censoring")) {
        get_psi_glm[[i]] <- function(p, X, A, SW) {
          A[is.na(A)] <- 0

          SW * (A - p) * X
        }
      }
      else if (treat.types[i] %in% c("multinomial", "multi-category")) {
        get_psi_glm[[i]] <- function(p, X, A, SW) {
          do.call("cbind", lapply(levels(A), function(a) {
            SW * ((!is.na(A) & A == a) - p[, a]) * X
          }))
        }
      }
    }

    psi <- function(B, X.list, A.list, SW) {
      p.list <- lapply(seq_along(A.list), function(i) {
        get_p[[i]](B[coef_ind[[i]]], X.list[[i]], A.list[[i]])
      })

      w <- Reduce("*", lapply(seq_along(A.list), function(i) {
        get_w[[i]](p.list[[i]], A.list[[i]], B[coef_ind[[i]]])
      }), init = 1)

      cbind(
        do.call("cbind", lapply(seq_along(A.list), function(i) {
          get_psi_bal[[i]](w, B[coef_ind[[i]]], X.list[[i]], A.list[[i]], SW)
        })),
        do.call("cbind", lapply(seq_along(A.list), function(i) {
          get_psi_glm[[i]](p.list[[i]], X.list[[i]], A.list[[i]], SW)
        }))
      )
    }

    Sigma <- function(B, X.list, A.list, SW) {
      crossprod(psi(B, X.list, A.list, SW))
    }

    obj <- function(B, X.list, A.list, SW, invS = NULL) {
      psi0 <- psi(B, X.list, A.list, SW)

      if (is_null(invS)) {
        invS <- generalized_inverse(crossprod(psi0))
      }

      gbar <- colMeans(psi0)
      sqrt(drop(t(gbar) %*% invS %*% gbar))
    }

    invS <- {
      if (twostep) generalized_inverse(Sigma(par_alpha, covs.list, treat.list, s.weights))
      else NULL
    }

    start.list <- {
      if (max(abs(par_alpha - par_out)) < 1e-6) list(par_out)
      else list(par_alpha, par_out)
    }

    out <- lapply(start.list, function(par_) {
      optim(par = par_,
            fn = obj,
            method = "BFGS",
            control = list(maxit = maxit,
                           reltol = reltol,
                           trace = as.integer(verbose)),
            X.list = covs.list,
            A.list = treat.list,
            SW = s.weights,
            invS = invS)
    })

    out <- out[[which.min(unlist(grab(out, "value")))]]

    par_out <- out$par
  }

  .check_cbps_converged(out, over)

  w <- Reduce("*", lapply(seq_along(treat.list), function(i) {
    Bi <- par_out[coef_ind[[i]]]
    p <- get_p[[i]](Bi, covs.list[[i]], treat.list[[i]])
    get_w[[i]](p, treat.list[[i]], Bi)
  }), init = 1)

  Mparts <- NULL

  list(w = w, fit.obj = out,
       Mparts = Mparts)
}

#Convergence check shared by every `method = "cbps"` fitting function.
#
#`optim()`'s `convergence` flag only reports whether it hit its iteration limit or a
#line-search failure; it says nothing about whether the estimating equations were
#actually solved. With `over = FALSE` the system is exactly identified, so `obj_bal()` --
#the Euclidean norm of the mean estimating function -- must be ~0 at a solution, and BFGS
#can stop at a stationary point where it is not while still reporting `convergence == 0`.
#Without this check that stall is invisible and the returned weights simply do not
#balance the covariates.
#
#An absolute tolerance is meaningful because the objective is built on standardized
#quantities: the treatment goes through `scale_w()` and the covariates through
#`scale(svd(covs)$u)`, so every component of the mean estimating function is O(1). The
#observed split is wide -- a solved system lands between 1e-16 and 1e-10 and a stalled one
#at 1e-3 or above -- so 1e-5 separates the two by orders of magnitude in both directions.
#It is also the threshold already used to accept a `multiroot()` root.
#
#`over = TRUE` is excluded: the objective is then the inverse-variance-weighted GMM
#criterion for an over-identified system, which has no reason to reach 0.
.check_cbps_converged <- function(out, over = FALSE, tol = 1e-5) {
  if (!isTRUE(all.equal(out$convergence, 0))) {
    arg::wrn("the optimization failed to converge; try again with a higher value of {.arg maxit}")

  }
  else if (!over && is_number(out$value) && out$value > tol) {
    arg::wrn(c("The covariate balancing conditions could not be solved, so the covariates will not be exactly balanced.",
               "i" = "The optimizer reached a stationary point at which the conditions are still unmet, which usually means they have no solution for this sample rather than that it stopped early. Assess the balance that was achieved (e.g., with {.fun cobalt::bal.tab})."))
  }
}
