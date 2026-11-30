# Computes variance from model fit and call; used in glm_weightit()
.compute_vcov <- function(fit, weightit = NULL, vcov, cluster = NULL, model_call,
                          internal_model_call) {
  # Check missing
  if (is_not_null(fit[["na.action"]])) {
    arg::err("missing values are not allowed in the model variables")
  }

  if (is_not_null(cluster) && vcov %in% c("none", "const")) {
    arg::wrn('{.arg cluster} is not used when {.code vcov = "{vcov}"}')
  }

  if (vcov == "none") {
    return(.modify_vcov_info(sq_matrix(n = 0L),
                             vcov_type = "none",
                             cluster = cluster))
  }

  if (inherits(fit, "coxph.null")) {
    # A null (covariate-free) Cox model has no coefficients, so there is no
    # variance matrix to compute regardless of the requested type
    return(.modify_vcov_info(sq_matrix(n = 0L),
                             vcov_type = vcov,
                             cluster = cluster))
  }

  if (inherits(fit, "coxph") && isTRUE(fit[["nevent"]] == 0)) {
    # With no events, the coefficients are all `NA`, so their variance is, too
    nm <- names(fit[["coefficients"]])

    return(.modify_vcov_info(sq_matrix(NA_real_, n = length(nm), names = nm),
                             vcov_type = vcov,
                             cluster = cluster))
  }

  bout <- fit[["coefficients"]]
  aliased <- is.na(bout)

  if (vcov == "const") {
    if (inherits(fit, "ordinal_weightit")) {
      if (is_null(fit[["hessian"]])) {
        fit[["hessian"]] <- .get_hess_ordinal(fit)
      }

      V <- .solve_hessian(-fit[["hessian"]])
    }
    else if (inherits(fit, "multinom_weightit")) {
      if (is_null(fit[["hessian"]])) {
        fit[["hessian"]] <- .get_hess_multinom(fit)
      }

      V <- .solve_hessian(-fit[["hessian"]])
    }
    # Tested on "coxph", not "coxph_weightit", because the class is assigned
    # after `.compute_vcov()` is called from `coxph_weightit()`
    else if (inherits(fit, "coxph")) {
      if (is_null(fit[["hessian"]])) {
        fit[["hessian"]] <- .get_hess_coxph(fit)
      }

      V <- .solve_hessian(-fit[["hessian"]])
    }
    else {
      .declass <- function(obj) {
        class(obj) <- setdiff(class(obj), c("glm_weightit", "lm_weightit"))
        obj
      }

      V <- stats::vcov(.declass(fit))

      if (any(aliased) && NROW(V) == length(aliased)) {
        # `vcov()` methods expand to the full set of coefficients (with `NA`s)
        # by default; keep only the estimable ones
        V <- V[!aliased, !aliased, drop = FALSE]
      }
    }

    colnames(V) <- rownames(V) <- names(aliased)[!aliased]

    return(.modify_vcov_info(V, vcov_type = "const", cluster = cluster))
  }

  Xout <- fit[["x"]] %or% model.matrix(.fill_nzw_model(fit))
  Y <- fit[["y"]] %or% model.response(model.frame(.fill_nzw_model(fit)))

  if (is_not_null(weightit)) {
    W <- weightit[["weights"]]
    SW <- weightit[["s.weights"]]
  }
  else {
    W <- SW <- NULL
  }

  if (is_null(W)) {
    W <- rep_with(1, Y)
  }

  if (is_null(SW)) {
    SW <- rep_with(1, Y)
  }

  offset <- fit[["offset"]] %or% rep_with(0, Y)

  if (any(aliased)) {
    Xout <- .drop_aliased_cols(Xout, fit)

    bout <- bout[!aliased]
  }

  cluster_supplied <- cluster

  if (is_not_null(cluster) && vcov %in% c("asympt", "HC0", "BS", "FWB")) {
    if (inherits(cluster, "formula")) {
      cluster_tmp <- expand.model.frame(fit, cluster, na.expand = FALSE)
      cluster <- model.frame(cluster, cluster_tmp, na.action = na.pass)
    }
    else {
      cluster <- as.data.frame(cluster)
    }

    if (nrow(cluster) != length(Y)) {
      arg::err("the number of observations in {.arg cluster} must equal that in {.arg data}")
    }

    arg::arg_no_NA(cluster)

    #Stored on the fit as supplied, before the intersections of the clustering
    #variables are added below, so that recomputing the variance (e.g., with
    #`summary(fit, vcov = "FWB")`) expands them only once
    cluster_supplied <- cluster

    p <- ncol(cluster)
    if (p > 1L) {
      clu <- lapply(seq_len(p), function(i) utils::combn(seq_len(p), i, simplify = FALSE))
      clu <- unlist(clu, recursive = FALSE)
      sgn <- (-1L)^(lengths(clu) + 1L)
      paste_ <- function(...) paste(..., sep = "_")
      for (i in (p + 1L):length(clu)) {
        cluster <- cbind(cluster, Reduce(paste_, unclass(cluster[, clu[[i]]])))
      }
    }
    else {
      clu <- list(1)
      sgn <- 1
    }

    #Small sample adjustment (setting cadjust = TRUE in vcovCL)
    g <- vapply(seq_along(clu), function(i) {
      if (is.factor(cluster[[i]])) {
        nlevels(cluster[[i]])
      }
      else {
        length(unique(cluster[[i]]))
      }
    }, numeric(1L))
  }

  #Fixed weights supplied to `weights` are held fixed in the bootstrap rather than
  #re-estimated
  refit_weights <- is_not_null(weightit) && !inherits(weightit, "fake_weightit")

  if (vcov == "FWB") {
    R <- .attr(vcov, "R")
    fwb.args <- .attr(vcov, "fwb.args")

    internal_model_call$x <- FALSE
    internal_model_call$y <- FALSE
    internal_model_call$model <- FALSE

    if (refit_weights) {
      if (!came_from_weightit(weightit)) {
        arg::err("the supplied {.cls weightit} object does not appear to be the result of a call to {.fun weightit} or {.fun weightitMSM}, so bootstrapping cannot be used")
      }

      wcall <- weightit[["call"]]
      wenv <- weightit[["env"]]

      if (is_not_null(.attr(weightit, "calibrate"))) {
        .calibrate <- .attr(weightit, "calibrate")
        boot_calibrate <- function(x) {
          calibrate(x, method = .calibrate[["method"]])
        }
      }
      else {
        boot_calibrate <- base::identity
      }

      if (is_not_null(.attr(weightit, "trim"))) {
        .trim <- .attr(weightit, "trim")
        boot_trim <- function(x) {
          trim(x, at = .trim[["at"]], lower = .trim[["lower"]],
               drop = .trim[["drop"]])
        }
      }
      else {
        boot_trim <- base::identity
      }
    }

    genv <- environment(fit[["formula"]])

    fwbfun <- function(data, w) {
      if (refit_weights) {
        wcall$s.weights <- SW * w

        suppressMessages({
          weightit_boot <- .eval_fit(wcall, envir = wenv,
                                     warnings = c("some extreme weights were generated" = NA)) |>
            boot_calibrate() |>
            boot_trim()
        })

        internal_model_call$weights <- weightit_boot[["weights"]] * SW * w
      }
      else {
        internal_model_call$weights <- SW * w
      }

      fit_boot <- .eval_fit(internal_model_call, envir = genv,
                            warnings = c("non-integer" = NA))

      fit_boot[["coefficients"]][!aliased]
    }

    #Sham data.frame to get weight length
    fwb.args$data <- data.frame(SW)
    fwb.args$statistic <- fwbfun
    fwb.args$R <- R
    if (is_null(fwb.args$verbose)) {
      fwb.args$verbose <- FALSE
    }
    fwb.args <- fwb.args[names(fwb.args) %in% rlang::fn_fmls_names(fwb::fwb)]

    if (is_null(cluster)) {
      with_delayed_warnings({
        fwb_out <- eval(as.call(c(list(quote(fwb::fwb)), fwb.args)))
      })
      V <- cov(fwb_out$t)
    }
    else {
      V <- 0
      with_delayed_warnings({
        for (i in seq_along(clu)) {
          fwb.args$cluster <- cluster[[i]]
          fwb_out <- eval(as.call(c(list(quote(fwb::fwb)), fwb.args)))
          V <- V + sgn[i] * cov(fwb_out[["t"]])
        }
      })
    }
  }
  else if (vcov == "BS") {
    R <- .attr(vcov, "R")

    internal_model_call$x <- FALSE
    internal_model_call$y <- FALSE
    internal_model_call$model <- FALSE

    genv <- environment(fit[["formula"]])

    if (refit_weights) {
      if (!came_from_weightit(weightit)) {
        arg::err("the supplied {.cls weightit} object does not appear to be the result of a call to {.fun weightit} or {.fun weightitMSM}, so bootstrapping cannot be used")
      }

      wcall <- weightit[["call"]]
      wenv <- weightit[["env"]]

      data <- eval(wcall$data, wenv)
      if (is_null(data)) {
        arg::err('a dataset must have been supplied to {.arg data} in the original call to {.fun {rlang::call_name(wcall)}} to use {.code vcov = "BS"}')
      }

      if (is_not_null(.attr(weightit, "calibrate"))) {
        .calibrate <- .attr(weightit, "calibrate")
        boot_calibrate <- function(x) {
          calibrate(x, method = .calibrate[["method"]])
        }
      }
      else {
        boot_calibrate <- base::identity
      }

      if (is_not_null(.attr(weightit, "trim"))) {
        .trim <- .attr(weightit, "trim")
        boot_trim <- function(x) {
          trim(x, at = .trim[["at"]], lower = .trim[["lower"]],
               drop = .trim[["drop"]])
        }
      }
      else {
        boot_trim <- base::identity
      }
    }
    else {
      data <- eval(internal_model_call$data, genv)

      if (is_null(data)) {
        arg::err('a dataset must have been supplied to {.arg data} in the original call to {.fun {rlang::call_name(model_call)}} to use {.code vcov = "BS"}')
      }
    }

    bootfun <- function(data, ind) {
      if (refit_weights) {
        wcall$data <- data[ind, ]
        wcall$s.weights <- SW[ind]

        suppressMessages({
          weightit_boot <- .eval_fit(wcall, envir = wenv,
                                     warnings = c("some extreme weights were generated" = NA)) |>
            boot_calibrate() |>
            boot_trim()
        })

        internal_model_call$weights <- weightit_boot$weights * SW[ind]
      }
      else {
        internal_model_call$weights <- SW[ind]
      }

      internal_model_call$data <- data[ind, ]

      fit_boot <- .eval_fit(internal_model_call, envir = genv,
                            warnings = c("non-integer" = NA))

      fit_boot$coefficients[!aliased]
    }

    if (is_null(cluster)) {
      with_delayed_warnings({
        boot_out <- do.call("rbind", lapply(seq_len(R), function(i) {
          ind <- sample.int(nrow(data), replace = TRUE)
          bootfun(data, ind)
        }))
      })
      V <- cov(boot_out)
    }
    else {
      V <- 0
      with_delayed_warnings({
        for (i in seq_along(clu)) {
          cli <- split(seq_along(cluster[[i]]), cluster[[i]])

          boot_out <- do.call("rbind", lapply(seq_len(R), function(i) {
            ind <- unlist(cli[sample.int(length(cli), replace = TRUE)])
            bootfun(data, ind)
          }))

          V <- V + sgn[i] * cov(boot_out)
        }
      })
    }
  }
  else {
    if (vcov == "asympt") {
      Mparts <- .attr(weightit, "Mparts")
      Mparts.list <- .attr(weightit, "Mparts.list")
    }
    else {
      Mparts <- Mparts.list <- NULL
    }

    psi_out <- function(Bout, w, Y, Xout, SW, offset) {
      fit$psi(Bout, Xout, Y, w * SW, offset = offset)
    }

    psi_b <- fit[["gradient"]] %or% psi_out(bout, W, Y, Xout, SW, offset)

    H <- fit[["hessian"]] %or% {
      if (inherits(fit, "coxph_weightit")) {
        .get_hess_coxph(fit)
      }
      else if (inherits(fit, "ordinal_weightit")) {
        .get_hess_ordinal(fit)
      }
      else if (inherits(fit, "multinom_weightit")) {
        .get_hess_multinom(fit)
      }
      else if (inherits(fit, "glm")) {
        .get_hess_glm(fit)
      }
    } %or% {
      .gradient(function(Bout) {
        colSums(psi_out(Bout, W, Y, Xout, SW, offset))
      }, .x = bout)
    }

    if (is_not_null(Mparts)) {
      # Mparts from weightit()
      psi_treat <- Mparts[["psi_treat"]]
      wfun <- Mparts[["wfun"]]
      Xtreat <- Mparts[["Xtreat"]]
      A <- Mparts[["A"]]
      btreat <- Mparts[["btreat"]]
      hess_treat <- Mparts[["hess_treat"]]
      dw_dBtreat <- Mparts[["dw_dBtreat"]]

      H_treat <- {
        if (is_not_null(hess_treat)) {
          hess_treat(btreat, Xtreat, A, SW)
        }
        else {
          .gradient(function(Btreat) {
            colSums(psi_treat(Btreat, Xtreat, A, SW))
          }, .x = btreat)
        }
      }

      H_out_treat <- {
        #The shortcut requires the derivative of the outcome score with respect to
        #each weight in closed form (see `.dpsi_out_dw()`), which the bias-reducing
        #adjustment does not have
        if (is_not_null(dw_dBtreat) && !isTRUE(fit[["br"]])) {
          crossprod(.dpsi_out_dw(fit, bout, W, Y, Xout, SW, offset),
                    dw_dBtreat(btreat, Xtreat, A, SW))
        }
        else {
          .gradient(function(Btreat) {
            w <- wfun(Btreat, Xtreat, A)
            colSums(psi_out(bout, w, Y, Xout, SW, offset))
          }, .x = btreat)
        }
      }

      #Using formula from Wooldridge (2010) p. 419. `H_treat` has one row per estimating
      #equation, so it enters transposed; the untransposed form is right only for a
      #symmetric Jacobian, which multi-category CBPS for the ATE does not have
      psi_b <- psi_b + psi_treat(btreat, Xtreat, A, SW) %*%
        .solve_hessian(-t(H_treat), t(H_out_treat), model = "weights")
    }
    else if (is_not_null(Mparts.list)) {
      # Mparts.list from weightitMSM() or weightit()
      psi_treat.list <- grab(Mparts.list, "psi_treat")
      wfun.list <- grab(Mparts.list, "wfun")
      Xtreat.list <- grab(Mparts.list, "Xtreat")
      A.list <- grab(Mparts.list, "A")
      btreat.list <- grab(Mparts.list, "btreat")
      hess_treat.list <- grab(Mparts.list, "hess_treat")
      dw_dBtreat.list <- grab(Mparts.list, "dw_dBtreat")

      psi_treat <- function(Btreat.list, Xtreat.list, A.list, SW) {
        do.call("cbind", lapply(seq_along(Btreat.list), function(i) {
          psi_treat.list[[i]](Btreat.list[[i]], Xtreat.list[[i]], A.list[[i]], SW)
        }))
      }

      wfun <- function(Btreat.list, Xtreat.list, A.list) {
        Reduce("*", lapply(seq_along(Btreat.list), function(i) {
          wfun.list[[i]](Btreat.list[[i]], Xtreat.list[[i]], A.list[[i]])
        }), init = 1)
      }

      H_treat <- {
        if (all(lengths(hess_treat.list) > 0L)) {
          .block_diag(lapply(seq_along(hess_treat.list), function(i) {
            hess_treat.list[[i]](btreat.list[[i]], Xtreat.list[[i]], A.list[[i]], SW)
          }))
        }
        else {
          .gradient(function(Btreat) {
            Btreat.list <- .vec2list(Btreat, lengths(btreat.list))
            colSums(psi_treat(Btreat.list, Xtreat.list, A.list, SW))
          }, .x = unlist(btreat.list))
        }
      }

      #The shortcut requires the derivative of the outcome score with respect to each
      #weight in closed form (see `.dpsi_out_dw()`), which the bias-reducing
      #adjustment does not have
      if (all(lengths(dw_dBtreat.list) > 0L) && !isTRUE(fit[["br"]])) {
        w.list <- c(lapply(seq_along(btreat.list), function(i) {
          wfun.list[[i]](btreat.list[[i]], Xtreat.list[[i]], A.list[[i]])
        }), list(rep_with(1, A.list[[1L]])))

        dw_dBtreat <- do.call("cbind", lapply(seq_along(btreat.list), function(i) {
          dw_dBtreat.list[[i]](btreat.list[[i]], Xtreat.list[[i]], A.list[[i]], SW) *
            Reduce("*", w.list[-i])
        }))

        H_out_treat <- crossprod(.dpsi_out_dw(fit, bout, W, Y, Xout, SW, offset),
                                 dw_dBtreat)
      }
      else {
        H_out_treat <- .gradient(function(Btreat) {
          Btreat.list <- .vec2list(Btreat, lengths(btreat.list))
          w <- wfun(Btreat.list, Xtreat.list, A.list)
          colSums(psi_out(bout, w, Y, Xout, SW, offset))
        }, .x = unlist(btreat.list))
      }

      #Using formula from Wooldridge (2010) p. 419. `H_treat` has one row per estimating
      #equation, so it enters transposed; the untransposed form is right only for a
      #symmetric Jacobian, which multi-category CBPS for the ATE does not have
      psi_b <- psi_b + psi_treat(btreat.list, Xtreat.list, A.list, SW) %*%
        .solve_hessian(-t(H_treat), t(H_out_treat), model = "weights")
    }

    if (is_not_null(cluster)) {
      B1 <- 0

      for (i in seq_along(clu)) {
        adj <- g[i] / (g[i] - 1)

        B1 <- B1 + sgn[i] * adj * crossprod(rowsum(psi_b, cluster[[i]], reorder = FALSE))
      }
    }
    else {
      B1 <- crossprod(psi_b)
    }

    A1 <- .solve_hessian(H)

    V <- A1 %*% tcrossprod(B1, A1)

    # inf <- psi_b %*% A1
    # V <- crossprod(inf)
  }

  colnames(V) <- rownames(V) <- names(aliased)[!aliased]

  .modify_vcov_info(V, vcov_type = vcov, cluster = cluster_supplied)
}

# Derivative of the summed outcome estimating function with respect to each unit's
# estimated weight (one row per unit), which `.compute_vcov()` and `estfun()`
# multiply by `dw_dBtreat` to form the cross-derivative block of the M-estimation
# Jacobian. For most models, a unit's contribution is its weight times a function
# of its own data alone, so the derivative is that contribution at an estimated
# weight of 1. Cox score contributions also depend on the other units' weights
# through the risk sets, and differentiating their sum with respect to one unit's
# weight gives that unit's score residual at the weights actually used, i.e., its
# contribution divided by its estimated weight; setting the estimated weights to 1
# instead would recompute every risk set. Tested on "coxph", not
# "coxph_weightit", because the class is assigned after `.compute_vcov()` is
# called from `coxph_weightit()`.
.dpsi_out_dw <- function(fit, bout, W, Y, Xout, SW, offset) {
  if (!inherits(fit, "coxph")) {
    return(fit$psi(bout, Xout, Y, SW, offset = offset))
  }

  out <- fit$psi(bout, Xout, Y, W * SW, offset = offset) / W

  # A unit with an estimated weight of 0 is excluded from the Cox estimating
  # equation entirely (see `.get_coxph_psi()`), so it contributes 0 rather than 0/0
  out[W == 0, ] <- 0

  out
}

# Makes a phrase from vcov_type to be printed by print() and summary()
.vcov_to_phrase <- function(vcov_type, cluster = FALSE) {
  switch(vcov_type,
         const = "maximum likelihood",
         asympt = {
           if (cluster) "HC0 cluster-robust (adjusted for estimation of weights)"
           else"HC0 robust (adjusted for estimation of weights)"
         },
         HC0 = {
           if (cluster) "HC0 cluster-robust"
           else "HC0 robust"
         },
         BS = {
           if (cluster) "traditional cluster bootstrap"
           else "traditional bootstrap"
         },
         FWB = {
           if (cluster) "fractional weighted cluster bootstrap"
           else "fractional weighted bootstrap"
         },
         none = "none",
         "user-supplied")
}

# Processes the vcov argument from glm_weightit(); returns vcov_type with attributes
.process_vcov <- function(vcov = NULL, weightit = NULL, R = 500L, fwb.args = list(),
                          m_est_supported = TRUE) {
  if (is_null(weightit)) {
    if (is_null(vcov)) {
      return("HC0")
    }

    allowable_vcov <- c("none", "const", "HC0", "BS", "FWB")
  }
  else {
    arg::arg_is(weightit, "weightit")

    if (!m_est_supported ||
        (is_null(.attr(weightit, "Mparts")) &&
         is_null(.attr(weightit, "Mparts.list")))) {

      if (is_null(vcov)) {
        return("HC0")
      }

      allowable_vcov <- c("none", "const", "HC0", "BS", "FWB")
    }
    else {
      if (is_null(vcov)) {
        vcov <- "asympt"
      }

      allowable_vcov <- c("none", "const", "asympt", "HC0", "BS", "FWB")
    }
  }

  vcov <- arg::match_arg(vcov, allowable_vcov)

  if (is_not_null(weightit) && !inherits(weightit, "fake_weightit") && vcov == "const") {
    arg::wrn('{.code vcov = "{vcov}"} should not be used when {.arg weightit} is supplied; the resulting standard errors are invalid and should not be interpreted')
  }

  bootstrap <- vcov %in% c("BS", "FWB")

  if (bootstrap) {
    arg::arg_count(R)
    arg::arg_gt(R, 0L)
    attr(vcov, "R") <- R

    if (vcov == "FWB") {
      #Error for weighting methods that don't accept s.weights
      if (is_not_null(weightit)) {
        if (is.character(weightit$method) &&
            !.weightit_methods[[weightit$method]]$s.weights_ok) {
          arg::err('{.code vcov = "{vcov}"} cannot be used with {.code method = "{weightit$method}"}')
        }

        if (identical(weightit$missing, "saem")) {
          arg::err('{.code vcov = "{vcov}"} cannot be used with {.code missing = "{weightit$missing}"}')
        }
      }

      rlang::check_installed("fwb")

      arg::arg_list(fwb.args)
    }

    attr(vcov, "fwb.args") <- fwb.args
  }

  vcov
}

# Process a user-supplied vcov for use in anova.glm_weightit()
.process_vcov_anova <- function(object, object2 = NULL, vcov. = NULL, b1 = NULL, ...) {

  if (is_null(vcov.)) {
    if (identical(object[["vcov_type"]], "none") || is_null(stats::vcov(object))) {
      arg::err("no variance matrix found in {.arg object}; please supply an argument to {.arg vcov}")
    }

    if (!identical(as.vector(object[["vcov_type"]]), as.vector(object2[["vcov_type"]])) &&
        !identical(as.vector(object2[["vcov_type"]]), "none")) {
      arg::wrn("different {.arg vcov} types detected for each model; using the variance matrix from the larger model")
    }

    V <- stats::vcov(object)
    vcov_type <- object$vcov_type
    cluster <- .attr(object, "cluster")
  }
  else if (rlang::is_string(vcov.)) {
    V <- .vcov_glm_weightit.internal(object, vcov. = vcov., ...)

    vcov_type <- .attr(V, "vcov_type")
    cluster <- .attr(V, "cluster")
  }
  else {
    arg::err("{.arg vcov} must be {.val {list(NULL)}} or a string corresponding to a method of computing the parameter variance matrix")
  }

  if (is_null(V)) {
    arg::err("no variance matrix was found. See the {.arg vcov} argument of {.fun anova.glm_weightit} for details")
  }

  if (is_not_null(b1)) {
    if (!all(names(b1) %in% rownames(V)) || !all(names(b1) %in% colnames(V))) {
      arg::err("all coefficients in {.arg object} must have entries in the supplied variance matrix")
    }

    V <- V[names(b1), names(b1), drop = FALSE]
  }

  .modify_vcov_info(V, vcov_type = vcov_type, cluster = cluster)
}

# Sets the vcov, vcov_type, and cluster components when given a user-supplied vcov;
# for use in summary.glm_weightit()
# The ordinal and multinomial fitters compute the Hessian only for the variance types that
# use it, so for those models the fit itself depends on which type is requested
.vcov_uses_hessian <- function(vcov) {
  vcov %nin% c("none", "BS", "FWB")
}

.set_vcov <- function(object, vcov, vcov_type = NULL) {
  object$vcov_type <- {
    if (is_null(vcov)) "none"
    else vcov_type %or% .attr(vcov, "vcov_type")
  }

  attr(object, "cluster") <- .attr(vcov, "cluster")

  object$vcov <- .modify_vcov_info(vcov)

  object
}

# Dispatches computation of vcov; for using in vcov.glm_weightit() and summary.glm_weightit()
.vcov_glm_weightit.internal <- function(object, vcov. = NULL, ...) {

  if (is_null(vcov.)) {
    vcov. <- ...get("type")
  }

  #Only these arguments change how the variance is computed; others in `...`
  #(e.g., `conf.int` from `summary()`) must not trigger a recomputation
  recompute <- any(c("cluster", "R", "fwb.args") %in% ...names())

  if (is_null(vcov.) && recompute &&
      !identical(as.vector(object[["vcov_type"]]), "none")) {
    #Recompute the variance of the type used in the original fit
    vcov. <- as.vector(object[["vcov_type"]])
  }

  if (is_null(vcov.) && !recompute) {
    # An empty variance matrix is the correct answer for a model with no
    # coefficients (e.g., a null Cox model), so don't treat it as missing
    if (is_not_null(object[["vcov"]]) ||
        (utils::hasName(object, "vcov") && is_null(object[["coefficients"]]))) {
      return(.modify_vcov_info(object[["vcov"]],
                               vcov_type = object[["vcov_type"]],
                               cluster = .attr(object, "cluster")))
    }

    if (!identical(object[["vcov_type"]], "none")) {
      arg::err("no variance-covariance matrix was found in the supplied object; this is likely a bug")
    }

    arg::wrn('{.arg vcov} was specified as {.val none} in the original fitting call, so no variance-covariance matrix will be returned')

    return(NULL)
  }

  R <- ...get("R", .attr(object[["vcov_type"]], "R") %or% 500L)
  fwb.args <- ...get("fwb.args", .attr(object[["vcov_type"]], "fwb.args") %or% list())

  vcov. <- .process_vcov(vcov., object[["weightit"]], R, fwb.args)

  if (vcov. == "none") {
    return(NULL)
  }

  cluster <- {
    if ("cluster" %in% ...names()) ...get("cluster")
    else .attr(object, "cluster")
  }

  internal_model_call <- .build_internal_model_call(object, vcov = vcov.)

  .compute_vcov(object, object[["weightit"]], vcov., cluster,
                object[["call"]], internal_model_call)
}

.modify_vcov_info <- function(vcov, vcov_type = NULL, cluster = NULL) {
  attr(vcov, "vcov_type") <- vcov_type
  attr(vcov, "cluster") <- cluster

  vcov
}

# Custom printCoefmat for glm_weightit objects
.printCoefmat_glm_weightit <- function(x,
                                       digits = max(3L, getOption("digits") - 2L),
                                       signif.stars = TRUE,
                                       signif.legend = FALSE,
                                       dig.tst = max(1L, min(5L, digits - 1L)),
                                       cs.ind = NULL,
                                       tst.ind = NULL,
                                       p.ind = NULL,
                                       zap.ind = integer(),
                                       P.values = NULL,
                                       has.Pvalue = TRUE,
                                       eps.Pvalue = 1e-6,
                                       na.print = ".",
                                       quote = FALSE,
                                       right = TRUE,
                                       ...) {
  d <- dim(x)

  if (length(d) != 2L) {
    arg::err("{.arg x} must be a coefficient matrix or data frame")
  }

  nm <- colnames(x)

  arg::arg_flag(has.Pvalue)

  if (has.Pvalue) {
    if (is_null(p.ind)) {
      if (is_null(nm)) {
        arg::err("{.arg has.Pvalue} set to {.val {TRUE}} but {.arg p.ind} is {.val {list(NULL)}} and no colnames present")
      }

      p.ind <- which(substr(nm, 1L, 3L) %in% c("Pr(", "p-v"))

      if (is_null(p.ind)) {
        arg::err("{.arg has.Pvalue} set to {.val {TRUE}} but {.arg p.ind} is {.val {list(NULL)}} and no colnames match p-value strings")
      }
    }
    else {
      arg::arg_whole_number(p.ind)
      arg::arg_element(p.ind, seq_col(x))
    }
  }
  else if (is_not_null(p.ind)) {
    arg::err("{.arg has.Pvalue} set to {.val {FALSE}} but {.arg p.ind} is not {.val {list(NULL)}}")
  }

  if (is_null(P.values)) {
    scp <- getOption("show.coef.Pvalues")
    if (!is.logical(scp) || is.na(scp)) {
      arg::wrn('option {.val show.coef.Pvalues} is invalid: assuming {.val {TRUE}}')
      scp <- TRUE
    }
    P.values <- has.Pvalue && scp
  }
  else {
    arg::arg_flag(P.values)
  }

  if (P.values && !has.Pvalue) {
    arg::err("{.arg P.values} is {.val {TRUE}}, but {.arg has.Pvalue} is not")
  }

  if (is_null(cs.ind)) {
    cs.ind <- which(nm %in% c("Estimate", "Std. Error") | endsWith(nm, " %"))
  }
  else {
    arg::arg_whole_numeric(cs.ind)
    arg::arg_element(cs.ind, seq_col(x))
  }

  cs.ind <- setdiff(cs.ind, p.ind)

  if (is_null(tst.ind)) {
    tst.ind <- which(endsWith(nm, "value"))
  }
  else {
    arg::arg_whole_numeric(tst.ind)
    arg::arg_element(tst.ind, seq_col(x))
  }

  tst.ind <- setdiff(tst.ind, p.ind)

  if (any(tst.ind %in% cs.ind)) {
    arg::err("{.arg tst.ind} must not overlap with {.arg cs.ind}")
  }

  xm <- data.matrix(x)

  if (is_null(tst.ind)) {
    tst.ind <- setdiff(which(endsWith(nm, "value")), p.ind)
  }

  Cf <- array("", dim = d, dimnames = dimnames(xm))

  ina <- is.na(xm)
  ok <- !ina

  for (i in zap.ind) {
    xm[, i] <- zapsmall(xm[, i], digits)
  }

  if (is_not_null(cs.ind)) {
    coef.se <- xm[, cs.ind, drop = FALSE]
    acs <- abs(coef.se)
    ia <- is.finite(acs)
    if (any(ia)) {
      acs <- acs[ia & acs != 0]

      digmin <- {
        if (is_null(acs)) 1
        else 1 + floor(log10(range(acs[acs != 0], finite = TRUE)))
      }

      Cf[, cs.ind] <- format(round(coef.se, max(1L, digits - digmin)), digits = digits)
    }
  }

  if (is_not_null(tst.ind)) {
    Cf[, tst.ind] <- format(round(xm[, tst.ind], digits = dig.tst),
                            digits = digits)
  }

  r.ind <- setdiff(seq_col(xm), c(cs.ind, tst.ind, p.ind))
  if (is_not_null(r.ind)) {
    for (i in r.ind) {
      Cf[, i] <- format(xm[, i], digits = digits)
    }
  }

  ok[, tst.ind] <- FALSE
  okP <- if (has.Pvalue) ok[, -p.ind] else ok

  x1 <- Cf[okP]
  dec <- getOption("OutDec")

  if (dec != ".") {
    x1 <- chartr(dec, ".", x1)
  }

  x0 <- (xm[okP] == 0) != (as.numeric(x1) == 0)

  not.both.0 <- which(x0 & !is.na(x0))
  if (is_not_null(not.both.0)) {
    Cf[okP][not.both.0] <- format(xm[okP][not.both.0], digits = max(1L, digits - 1L))
  }

  if (any(ina)) {
    Cf[ina] <- na.print
  }

  inan <- is.nan(xm)
  if (any(inan)) {
    Cf[inan] <- "NaN"
  }

  if (P.values) {
    arg::arg_flag(signif.stars)

    okP <- ok[, p.ind]

    if (any(okP)) {
      pv <- as.vector(xm[, p.ind])
      Cf[okP, p.ind] <- format.pval(pv[okP], digits = dig.tst,
                                    eps = eps.Pvalue)

      signif.stars <- signif.stars && any(pv[okP] < 0.1)

      if (signif.stars) {
        Signif <- symnum(pv, corr = FALSE, na = FALSE,
                         cutpoints = c(0, 0.001, 0.01, 0.05, 0.1, 1),
                         symbols = c("***", "**", "*", ".", " "))
        Cf <- cbind(Cf, format(Signif))
      }
    }
    else signif.stars <- FALSE
  }
  else {
    if (has.Pvalue) {
      Cf <- Cf[, -p.ind, drop = FALSE]
    }
    signif.stars <- FALSE
  }

  print.default(Cf, quote = quote, right = right, na.print = na.print, ...)

  if (signif.stars) {
    arg::arg_flag(signif.legend)

    if (signif.legend) {
      w <- getOption("width")
      sleg <- .attr(Signif, "legend")

      if (w < nchar(sleg)) {
        sleg <- strwrap(sleg, width = w - 2L, prefix = space(2L))
      }

      cat0("---\nSignif. codes:  ", sleg, fill = w + 4L + max(nchar(sleg, "bytes") - nchar(sleg)))
    }
  }

  invisible(x)
}

# An `na.action` for weighted outcome models: like `na.fail()`, except that it
# tolerates missing values in units with a weight of 0 (e.g., censored units under
# IPCW), which contribute nothing to the fit or to its variance.
#
# No rows are ever dropped. This is required, not merely convenient:
# `.compute_vcov()` pairs the model's `x`/`y` with the full-length weights and
# `psi_treat` matrices taken from the `weightit` object, so dropping a row
# desynchronizes them. A censored unit also has a nonzero contribution to the
# treatment model's score even though its contribution to the outcome score is 0,
# so its row genuinely belongs in the meat matrix. Missing values cannot simply be
# left in place either: `glm.fit()` forms `x %*% start` over all rows before
# subsetting to those with positive weight, so `0 * NA` would propagate.
#
# Instead, each incomplete row is filled from a single fully observed donor row.
# Copying a whole row (rather than filling column by column) keeps factor levels
# valid and matrix columns from `poly()`, `ns()`, and `Surv()` internally
# consistent. The special model frame columns (`(weights)`, `(offset)`, ...) are
# never overwritten: filling `(weights)` would make the fabricated rows count
# toward `nobs()` and `df.residual()`, which is exactly what must not happen.
#
# Because no rows are dropped, no `na.action` attribute is set, so the fit passes
# the missing-data check in `.compute_vcov()`. The original contents of the filled
# rows are recorded so that `.process_fit()` can restore them in `fit$model`.
.na_zero_weight <- function(object, ...) {
  na_rows <- !stats::complete.cases(object)

  if (!any(na_rows)) {
    return(object)
  }

  w <- object[["(weights)"]]

  #No weights, every row incomplete, or a missing value in a row that is not
  #verifiably zero-weight: fail exactly as `na.fail()` would.
  if (is_null(w) || all(na_rows) ||
      any(na_rows & (is.na(w) | !check_if_zero(w)))) {
    return(stats::na.fail(object))
  }

  keep <- !startsWith(names(object), "(")

  donor <- which(!na_rows)[1L]

  attr(object, "na.zero.weight") <- list(rows = which(na_rows),
                                         orig = object[na_rows, keep, drop = FALSE])

  object[na_rows, keep] <- object[rep(donor, sum(na_rows)), keep]

  object
}

# Re-applies the placeholder fill of `.na_zero_weight()` to the model frame stored
# in a fitted model, whose filled rows `.process_fit()` restored to their original
# (missing) values. Any recomputation from the model frame (the model matrix and
# response used for a new variance matrix, `estfun()`, `bread()`, `hatvalues()`)
# must see the same complete rows the model was fit with; those rows have a weight
# of 0, so their values do not affect the results.
.fill_nzw_model <- function(fit) {
  mf <- fit[["model"]]
  rows <- .attr(mf, "na.zero.weight")

  if (is_null(rows)) {
    return(fit)
  }

  keep <- !startsWith(names(mf), "(")
  donor <- which(stats::complete.cases(mf[keep]))[1L]

  mf[rows, keep] <- mf[rep(donor, length(rows)), keep]

  fit[["model"]] <- mf

  fit
}

# The environment in which variables not found in `data` are looked up, as in
# `model.frame()`: that of the formula, or, when the formula has none (e.g., it was
# supplied as a string), that of the caller of the model fitting function
.formula_env <- function(formula) {
  env <- environment(formula)

  if (is.environment(env)) {
    return(env)
  }

  parent.frame(2L)
}

# Processes the `weights` argument of a model fitting function, given as the
# unevaluated expression. It is evaluated as `glm()` evaluates its `weights`
# argument, i.e., in `data` and then in `env` (the environment of the formula),
# and may also be the name of a variable in `data`. A `weightit` or `weightitMSM`
# object is treated as though it had been supplied to `weightit`, and the stored
# call is changed to match. Any other weights are fixed, so they are stored as the
# sampling weights of a placeholder `weightit` object with estimated weights of 1
# and no M-estimation components, which the variance computations and the
# bootstrap already treat as fixed. Returns the `weightit` object to use and the
# call to store.
.process_weights_arg <- function(weights, weightit, data, env, model_call) {
  w <- eval(weights, data, env)

  if (is_null(w)) {
    model_call[["weights"]] <- NULL

    return(list(weightit = weightit, model_call = model_call))
  }

  if (is_not_null(weightit)) {
    arg::err("only one of {.arg weights} and {.arg weightit} can be supplied")
  }

  if (inherits(w, c("weightit", "weightitMSM"))) {
    model_call[["weightit"]] <- model_call[["weights"]]
    model_call[["weights"]] <- NULL

    return(list(weightit = w, model_call = model_call))
  }

  if (rlang::is_string(w)) {
    if (is_null(data) || !utils::hasName(data, w)) {
      arg::err("when supplied as a string, {.arg weights} must be the name of a variable in {.arg data}")
    }

    w <- data[[w]]
  }

  arg::arg_numeric(w, .arg = "weights")
  arg::arg_no_NA(w, .arg = "weights")
  arg::arg_gte(w, 0, .arg = "weights")

  if (is_not_null(data) && length(w) != nrow(data)) {
    arg::err("{.arg weights} must have the same length as the number of rows in {.arg data}")
  }

  weightit <- list(s.weights = as.vector(w),
                   weights = rep_with(1, w),
                   method = NULL)

  class(weightit) <- c("weightit", "fake_weightit")

  list(weightit = weightit, model_call = model_call)
}

# Constructs a model call, used in .compute_vcov() to compute variance
.build_internal_model_call <- function(object = NULL, model = "glm", model_call,
                                       weightit = NULL, vcov = NULL, br = FALSE) {

  if (is_not_null(object)) {
    model <- {
      if (inherits(object, "coxph_weightit")) "coxph"
      else if (inherits(object, "multinom_weightit")) "multinom"
      else if (inherits(object, "ordinal_weightit")) "ordinal"
      else if (inherits(object, "glm_weightit")) "glm"
      else if (inherits(object, "lm_weightit")) "lm"
      else arg::err("can't build model call. This is probably a bug")
    }

    if (missing(model_call) || is_null(model_call)) {
      model_call <- object[["call"]]
    }

    if (is_null(weightit)) {
      weightit <- object[["weightit"]]
    }

    if (is_null(vcov)) {
      vcov <- object[["vcov_type"]]
    }

    br <- isTRUE(object[["br"]])
  }

  if (is_not_null(weightit)) {
    arg::arg_is(weightit, c("weightit", "weightitMSM"))

    #The weights and the weighting model's estimating functions cover the full
    #sample, so a model fit to a subset of it cannot be paired with them
    if (is_null(object) && utils::hasName(as.list(model_call), "subset")) {
      arg::err(c("{.arg subset} cannot be used when {.arg weightit} or {.arg weights} is supplied.",
                 i = "To estimate an effect within a subgroup, fit the model in the full sample (e.g., with the treatment interacted with the subgroup variable) and use the {.arg by} or {.arg newdata} arguments of {.pkg marginaleffects} functions."))
    }

    if (is_null(weightit[["s.weights"]])) {
      weightit[["s.weights"]] <- rep.int(1, nobs(weightit))
    }
  }

  if (model == "glm") {
    arg::arg_flag(br)

    model_call[[1L]] <- quote(stats::glm)

    if (is_not_null(weightit)) {
      model_call$weights <- weightit[["weights"]] * weightit[["s.weights"]]
    }
    model_call$x <- TRUE
    model_call$y <- TRUE
    model_call$model <- TRUE
    #Tolerates missing values in zero-weight units (e.g., censored units under
    #IPCW) while failing on any other missing value; see `.na_zero_weight()`.
    #The function itself rather than its name, because this call is re-evaluated
    #in the user's environment for `vcov = "BS"` and `"FWB"`, where the name
    #would not resolve.
    model_call$na.action <- .na_zero_weight

    if (br) {
      rlang::check_installed("brglm2")
      #The function itself rather than its name, for the same reason as `na.action`
      model_call$method <- .brglmFit
      ctrl <- brglm2::brglmControl
    }
    else {
      model_call$method <- quote(stats::glm.fit)
      ctrl <- stats::glm.control
    }

    model_call[setdiff(names(model_call), c(rlang::fn_fmls_names(stats::glm), rlang::fn_fmls_names(ctrl)))] <- NULL
  }
  else if (model == "lm") {
    model_call[[1L]] <- quote(stats::glm)

    if (is_not_null(weightit)) {
      model_call$weights <- weightit[["weights"]] * weightit[["s.weights"]]
    }
    model_call$x <- TRUE
    model_call$y <- TRUE
    model_call$model <- TRUE
    #Tolerates missing values in zero-weight units (e.g., censored units under
    #IPCW) while failing on any other missing value; see `.na_zero_weight()`.
    #The function itself rather than its name, because this call is re-evaluated
    #in the user's environment for `vcov = "BS"` and `"FWB"`, where the name
    #would not resolve.
    model_call$na.action <- .na_zero_weight
    model_call$family <- "gaussian"

    model_call[setdiff(names(model_call), c(rlang::fn_fmls_names(stats::glm),
                                            rlang::fn_fmls_names(stats::glm.control)))] <- NULL
  }
  else if (model == "ordinal") {
    arg::arg_flag(br)

    model_call[[1L]] <- .ordinal_weightit
    model_call <- .fold_control_args(model_call, .ordinal_weightit,
                                     c(.optim_control_names(), "br.maxit", "br.tol"))
    model_call[setdiff(names(model_call), rlang::fn_fmls_names(.ordinal_weightit))] <- NULL

    if (is_not_null(weightit)) {
      model_call$weights <- weightit[["weights"]] * weightit[["s.weights"]]
    }
    model_call$x <- TRUE
    model_call$y <- TRUE
    model_call$model <- TRUE
    model_call$hess <- .vcov_uses_hessian(vcov)
    model_call$na.action <- .na_zero_weight
    model_call$br <- br
  }
  else if (model == "multinom") {
    arg::arg_flag(br)

    model_call[[1L]] <- .multinom_weightit
    model_call <- .fold_control_args(model_call, .multinom_weightit,
                                     .optim_control_names())
    model_call[setdiff(names(model_call), rlang::fn_fmls_names(.multinom_weightit))] <- NULL

    if (is_not_null(weightit)) {
      model_call$weights <- weightit[["weights"]] * weightit[["s.weights"]]
    }
    model_call$x <- TRUE
    model_call$y <- TRUE
    model_call$model <- TRUE
    model_call$hess <- .vcov_uses_hessian(vcov)
    model_call$na.action <- .na_zero_weight
    model_call$br <- br
  }
  else if (model == "coxph") {
    arg::arg_flag(br)

    model_call[[1L]] <- .coxph_weightit
    model_call[setdiff(names(model_call), c(rlang::fn_fmls_names(.coxph_weightit),
                                            rlang::fn_fmls_names(survival::coxph.control)))] <- NULL

    if (is_not_null(weightit)) {
      model_call$weights <- weightit[["weights"]] * weightit[["s.weights"]]
    }

    model_call$x <- TRUE
    model_call$y <- TRUE
    model_call$model <- TRUE
    model_call$na.action <- .na_zero_weight
    model_call$br <- br
  }

  model_call
}

#Arguments to `optim()`'s `control` supplied loose in `...` to
#`ordinal_weightit()` or `multinom_weightit()` are collected into `control`, as
#`glm()` does with the arguments of `glm.control()`. As with `glm()`, they are
#ignored when `control` is supplied.
.optim_control_names <- function() {
  c("trace", "fnscale", "parscale", "ndeps", "maxit", "abstol", "reltol",
    "alpha", "beta", "gamma", "REPORT", "warn.1d.NelderMead", "type", "lmm",
    "factr", "pgtol", "temp", "tmax")
}

.fold_control_args <- function(model_call, fun, control_names) {
  loose <- intersect(setdiff(names(model_call), rlang::fn_fmls_names(fun)),
                     control_names)

  if (is_null(loose) || is_not_null(model_call[["control"]])) {
    return(model_call)
  }

  model_call[["control"]] <- as.call(c(list(quote(list)), as.list(model_call)[loose]))
  model_call[loose] <- NULL

  model_call
}

# Processes fit for output; used in glm_weightit()
.process_fit <- function(fit, weightit = NULL, vcov, model_call, x, y) {
  #Undo the placeholder fill applied by `.na_zero_weight()` so that the returned
  #model frame reports the data as it was supplied. Only `fit$model` is restored;
  #`fit$x` and `fit$y` keep the placeholders, since `.compute_vcov()` reads them
  #and `0 * NA` would propagate into the score contributions there.
  nzw <- .attr(fit[["model"]], "na.zero.weight")

  if (is_not_null(nzw)) {
    fit$model[nzw[["rows"]], colnames(nzw[["orig"]])] <- nzw[["orig"]]

    attr(fit$model, "na.zero.weight") <- nzw[["rows"]]
  }

  if (is_not_null(weightit) && is_not_null(fit[["model"]])) {
    #`weightit` objects from `as.weightit()` have no sampling weights unless they
    #were supplied
    SW <- weightit[["s.weights"]] %or% rep_with(1, weightit[["weights"]])

    #Weights supplied to `weights` are not sampling weights, though they are stored
    #as such in the placeholder `weightit` object
    if (!inherits(weightit, "fake_weightit")) {
      fit$model[["(s.weights)"]] <- SW
    }

    fit$model[["(weights)"]] <- weightit[["weights"]] * SW
  }

  fit[["vcov_type"]] <- .attr(fit[["vcov"]], "vcov_type")

  fit[["call"]] <- model_call

  if (is_not_null(weightit)) {
    fit[["weightit"]] <- weightit
  }

  if (isFALSE(x) && utils::hasName(fit, "x")) fit[["x"]] <- NULL
  if (isFALSE(y) && utils::hasName(fit, "y")) fit[["y"]] <- NULL

  attr(fit, "cluster") <- .attr(fit[["vcov"]], "cluster")

  fit[["vcov"]] <- .modify_vcov_info(fit[["vcov"]])

  fit
}

# Drops the columns of a model matrix belonging to aliased (collinear)
# coefficients. Prefers the fit's own record of which columns are aliased (the
# `"aliased"` attribute set by some fitters, or the `aliased` component set by
# `coxph_weightit()`), since that is authoritative. Failing that, a model with
# one coefficient per column of the model matrix (`glm`, `lm`, `coxph`)
# identifies its aliased columns through its `NA` coefficients. Only when
# neither applies (e.g., `ordinal_weightit()` and `multinom_weightit()`, which
# have several coefficients per column) are the columns identified from the
# model matrix itself.
.drop_aliased_cols <- function(Xout, fit) {
  aliased_cols <- .attr(fit[["qr"]][["qr"]], "aliased") %or% fit[["aliased"]]

  if (is_null(aliased_cols)) {
    aliased <- is.na(fit[["coefficients"]])

    if (length(aliased) == ncol(Xout)) {
      aliased_cols <- aliased
    }
  }

  if (is_null(aliased_cols)) {
    return(make_full_rank(Xout, with.intercept = FALSE))
  }

  Xout[, !aliased_cols, drop = FALSE]
}

# Warns when an `optim()`-based fit did not converge or, more importantly, when the
# estimating equations are not solved at the returned estimates. The latter catches
# the case where `optim()` reports success at a numerically flat point, which happens
# when it is started far from the solution: the coefficients are then not a solution
# of anything, and the score contributions do not sum to 0, so the sandwich variance
# is not valid either. `gradient` is the matrix of score contributions.
.check_solution <- function(convergence, gradient, weights, tol = 1e-5) {
  if (!identical(as.integer(convergence), 0L)) {
    arg::wrn("the optimization did not converge; estimates should not be trusted. Try increasing {.code maxit} in {.arg control}")
  }
  else if (max(abs(colSums(gradient))) > tol * max(1, sum(weights))) {
    arg::wrn("the optimization stopped at a point that does not solve the estimating equations, so the estimates and their standard errors should not be trusted. If {.arg start} was supplied, try omitting it or supplying values closer to 0")
  }
}

# Scales weights to have a mean of 1 among the units with a nonzero weight, as is
# done before every bias-reduced fit (Mukhopadhyay, 2020). The score grows with the
# weights but the bias-reducing adjustment does not, so without this, multiplying
# the weights by a constant would change the estimates. Units with a weight of 0
# are left out of the count so that the estimates also don't depend on whether
# such units are present. Scaling weights that already have a mean of 1 leaves them
# unchanged, so estimating functions can scale whatever weights they are given.
.scale_br_weights <- function(weights) {
  pos <- weights > 0

  if (!any(pos)) {
    return(weights)
  }

  weights * (sum(pos) / sum(weights))
}

# `brglm2::brglmFit()` with the weights scaled by `.scale_br_weights()`, for use as
# the `method` of `glm()`
.brglmFit <- function(x, y, weights = NULL, ...) {
  rlang::check_installed("brglm2")

  if (is_null(weights)) {
    weights <- rep.int(1, NROW(y))
  }

  brglm2::brglmFit(x = x, y = y, weights = .scale_br_weights(weights), ...)
}

# Inverts the expected information matrix used by the bias-reducing adjustment in
# `multinom_weightit()` and `ordinal_weightit()`
.solve_info <- function(info) {
  out <- try(solve(info), silent = TRUE)

  if (null_or_error(out)) {
    arg::err("the information matrix could not be inverted, which is required for bias-reduced estimation. This indicates an estimation failure, possibly due to a model that is too complex. Simplifying the model can sometimes help")
  }

  out
}

.solve_hessian <- function(h, ..., model = "out") {
  model <- arg::match_arg(model, c("out", "weights"))

  rlang::try_fetch({
    solve(h, ...)
  },
  warning = function(w) {
    arg::wrn(conditionMessage(w))
    tryInvokeRestart("muffleWarning")
  },
  error = function(e) {
    .e <- conditionMessage(e)

    if (cli::ansi_grepl("system is computationally singular", .e, fixed = TRUE) ||
        cli::ansi_grepl("Lapack routine dgesv: system is exactly singular", .e, fixed = TRUE)) {
      if (model == "out") {
        arg::err('the Hessian for the outcome model could not be inverted, which indicates an estimation failure, possibly due to perfect separation or a model that is too complex. Estimates from this model should not be trusted. Investigate the problem by refitting with {.code vcov = "none"}. Simplifying the model can sometimes help')
      }

      if (model == "weights") {
        arg::err('the Hessian for the weighting model could not be inverted, which indicates an estimation failure, possibly due to perfect separation or failure to converge. Consider treating the weights as fixed by setting {.code vcov = "HC0"}')
      }
    }

    arg::err(.e)
  })
}
