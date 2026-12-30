.method_to_proper_method <- function(method) {
  if (is_null(method)) {
    return(NULL)
  }

  if (!is.character(method)) {
    return(method)
  }

  method <- tolower(method)

  if (method %nin% unlist(grab(.weightit_methods, "alias"))) {
    return(method)
  }

  .allowable.methods <- unlist(lapply(names(.weightit_methods), function(m) {
    aliases <- .weightit_methods[[m]]$alias
    rep_with(m, aliases) |>
      setNames(aliases)
  }))

  unname(.allowable.methods[method])
}

.check_acceptable_method <- function(method, msm = FALSE, force = FALSE) {

  if (missing(method)) {
    method <- "glm"
  }
  else if (is_null(method)) {
    return(invisible(NULL))
  }

  if (identical(method, "twang")) {
    arg::err('{.val twang} is no longer an acceptable argument to {.arg method}. Please use {.val gbm} for generalized boosted modeling')
  }

  if (!is.function(method) &&
      (!rlang::is_string(method) || !utils::hasName(.weightit_methods, .method_to_proper_method(method)))) {
    arg::err(c("{.arg method} must be a string of length 1 containing the name of an acceptable weighting method or a function that produces weights.",
               "i" = "Allowable methods: {.val {names(.weightit_methods)}}."))
  }

  if (msm && !isTRUE(force) && rlang::is_string(method)) {
    m <- .method_to_proper_method(method)
    if (!.weightit_methods[[m]]$msm_valid) {
      arg::err("the use of {(.method_to_phrase(m))} with longitudinal treatments has not been validated. Set {.code weightit.force = TRUE} to bypass this error")
    }
  }
}

.check_method_treat.type <- function(method, treat.type) {
  if (rlang::is_string(method) &&
      utils::hasName(.weightit_methods, method) &&
      (treat.type %nin% .weightit_methods[[method]]$treat_type)) {
    if (treat.type == "censoring") {
      arg::err(c("Censoring weights cannot be estimated with {(.method_to_phrase(method))}.",
                 "i" = "See the {.field treat_type} component of {.code .weightit_methods} for the methods that can."))
    }

    #Censoring is not a treatment type from the user's point of view, so it is left
    #out of the list of allowable treatments here.
    allowable_treat_types <- setdiff(.weightit_methods[[method]]$treat_type, "censoring")

    arg::err("{(.method_to_phrase(method))} can only be used with a {.or {allowable_treat_types}} treatment")
  }
}

#When `covs` has no columns -- an empty model formula such as `A ~ 1` or
#`.cens(C) ~ 1` -- there is nothing for any method to model or balance, and every
#method's target is met by the same weights: the inverse of the marginal treatment
#probability. Many methods cannot run at all in that case, since the packages they
#call reject a zero-column `covs` with errors that say nothing about the cause.
#Fitting an intercept-only GLM is the simplest way to get those weights, so
#estimation is routed there, with no method-specific arguments (none of which can
#apply to covariates that do not exist). This is purely an implementation shortcut:
#the weights are what the requested method would have produced, and it is the
#requested method that is reported back.
#
#Three cases are left alone. `method = NULL` estimates nothing to begin with. A
#user-supplied function is the user's own to define, and may well handle a
#covariate-free problem deliberately. And a formula whose only terms are
#`lme4`-style random effects (e.g., `A ~ (1 | school)`) also has a zero-column
#fixed-effects `covs`, but is a real model; `.random` carries those terms.
.route_empty_covs <- function(method, covs, ps = NULL, A = list()) {
  is.character(method) && ncol(covs) == 0L &&
    is_null(ps) && is_null(A[[".random"]])
}

.check_required_packages <- function(method) {
  if (!rlang::is_string(method) ||
      !utils::hasName(.weightit_methods, method)) {
    return(invisible(NULL))
  }

  pkgs <- .weightit_methods[[method]]$packages_needed

  if (is_not_null(pkgs)) {
    versions_needed <- .weightit_methods[[method]]$package_versions_needed

    versions <- NULL
    if (is_not_null(versions_needed)) {
      versions <- rep_with(NA_character_, pkgs) |>
        setNames(pkgs)
      versions[names(versions_needed)] <- versions_needed
    }

    rlang::check_installed(pkgs, version = versions)
  }

  invisible(NULL)
}

.process.s.weights <- function(s.weights, data = NULL) {
  #Process s.weights
  if (is_null(s.weights)) {
    return(NULL)
  }

  if (is.numeric(s.weights)) {
    return(s.weights)
  }

  if (!rlang::is_string(s.weights)) {
    arg::err("the argument to {.arg s.weights} must be a vector or data frame of sampling weights or a string containing the name of the variable in {.arg data} that contains sampling weights")
  }

  if (is_null(data)) {
    arg::err("when {.arg s.weights} is supplied as a string, an argument must be supplied to {.arg data}")
  }

  if (!utils::hasName(data, s.weights)) {
    arg::err("when supplied as a string, {.arg s.weights} must be the name of a variable in {.arg data}")
  }

  s.weights <- data[[s.weights]]

  if (!is.numeric(s.weights)) {
    arg::err("the variable named in {.arg s.weights} must be numeric")
  }

  s.weights
}

.process_b.weights <- function(..., treat) {
  for (i in c("b.weights", "base.weights", "base.weight")) {
    bw <- ...get(i)

    if (is_not_null(bw)) {
      if (!is.numeric(bw) || length(bw) != length(treat)) {
        arg::err("the argument to {.arg {i}} must be a numeric vector with length equal to the number of units")
      }

      break
    }
  }

  if (is_null(bw)) {
    bw <- rep_with(1, treat)
  }

  bw
}

.check_method_s.weights <- function(method, s.weights) {
  if (rlang::is_string(method) &&
      !.weightit_methods[[method]]$s.weights_ok &&
      !all_the_same(s.weights)) {
    arg::err("sampling weights cannot be used with {(.method_to_phrase(method))}")
  }
}

.check_method_re <- function(method, re.bars) {
  if (is_null(re.bars)) {
    return(invisible(NULL))
  }

  if (rlang::is_string(method) &&
      !.weightit_methods[[method]]$re_ok) {
    arg::err("random effects terms in {.arg formula} (e.g., {.code (1 | group)}) cannot be used with {(.method_to_phrase(method))}")
  }

  invisible(NULL)
}

.method_to_phrase <- function(method) {

  if (is_null(method)) {
    return("no weighting")
  }

  if (is.function(method)) {
    return("a user-defined method")
  }

  method <- .method_to_proper_method(method)

  if (!utils::hasName(.weightit_methods, method)) {
    return("the chosen method of weighting")
  }

  .weightit_methods[[method]]$description
}

.process_estimand <- function(estimand, method, treat.type) {

  if (is.function(method)) {
    if (is_null(estimand)) {
      return(NULL)
    }

    arg::arg_string(estimand)
    return(toupper(estimand))
  }

  if (treat.type == "continuous") {
    if (is_not_null(estimand) && (!rlang::is_string(estimand) || !identical(toupper(estimand), "ATE"))) {
      arg::wrn("{.arg estimand} is ignored for continuous treatments")
    }

    return("ATE")
  }

  if (treat.type == "censoring") {
    if (is_not_null(estimand) && (!rlang::is_string(estimand) || !identical(toupper(estimand), "ATE"))) {
      arg::wrn("{.arg estimand} is ignored for censoring models")
    }

    return("ATE")
  }

  arg::arg_string(estimand)

  allowable_estimands <- {
    if (is_null(method)) unique(unlist(grab(.weightit_methods, "estimand")))
    else .weightit_methods[[method]]$estimand
  }

  if (treat.type %in% c("multinomial", "multi-category")) {
    allowable_estimands <- setdiff(allowable_estimands, "ATOS")
  }

  if (toupper(estimand) %nin% allowable_estimands) {
    arg::err(c("{.val {estimand}} is not an allowable estimand for {(.method_to_phrase(method))} with a {treat.type} treatment.",
               "i" = "Only {.val {allowable_estimands}} {?is/are} allowed."))
  }

  toupper(estimand)
}

.check_subclass <- function(subclass = NULL, method, treat.type) {
  if (is_not_null(subclass) && is_not_null(method) && !is.function(method)) {

    subclass_ok <- .weightit_methods[[method]]$subclass_ok

    if (treat.type == "censoring") {
      arg::err("subclasses are not compatible with censoring weights")
    }

    if (treat.type == "continuous" || !subclass_ok) {
      arg::err("subclasses are not compatible with {(.method_to_phrase(method))} with a {treat.type} treatment")
    }

    arg::when_not_null(subclass, arg::arg_count)
  }
}

.process_moments_int_quantile <- function(moments = NULL, int = FALSE, quantile = NULL, method = NULL, ...) {
  if (is.function(method)) {
    return(list(moments = moments,
                int = int,
                quantile = quantile))
  }

  if (is_null(method) || !.weightit_methods[[method]]$moments_int_ok) {
    if (is_not_null(method)) {
      mi0 <- c(is_not_null(moments),
               is_not_null(int) && !isFALSE(int),
               is_not_null(quantile))

      if (any(mi0)) {
        mi0_msg <- c("moments", "int", "quantile")[mi0]
        arg::wrn("{.arg {mi0_msg}} {?is/are} not compatible with {(.method_to_phrase(method))}. Ignoring {.arg {mi0_msg}}")
      }
    }

    return(list(moments = integer(),
                int = FALSE,
                quantile = list()))
  }

  if (is_null(int)) {
    int <- FALSE
  }
  else {
    arg::arg_flag(int)
  }

  if (is_not_null(quantile)) {
    .vld_qu <- function(x) {
      is.numeric(x) && all(x >= 0) && all(x <= 1)
    }

    bad.q <- FALSE
    if (.vld_qu(quantile)) {
      if (length(quantile) == 1L || (is_not_null(names(quantile)) && all(nzchar(names(quantile))))) {
        quantile <- as.list(quantile)
      }
      else if (is_null(names(quantile)) && anyDuplicated(quantile) == 0L) {
        quantile <- list(quantile)
      }
      else {
        bad.q <- TRUE
      }
    }
    else if (is.list(quantile)) {
      if ((length(quantile) > 1L && (is_null(names(quantile)) || !all(nzchar(names(quantile))))) ||
          !all_apply(quantile, .vld_qu)) {
        bad.q <- TRUE
      }
    }
    else {
      bad.q <- TRUE
    }

    if (bad.q) {
      arg::err("{.arg quantile} must be a number between 0 and 1, a named list or vector of such values, or a named list of vectors of such values")
    }
  }

  if (is_not_null(moments)) {
    arg::arg_whole_numeric(moments)

    if (length(moments) > 1L && (is_null(names(moments)) || !all(nzchar(names(moments))))) {
      arg::err("{.arg moments} must be an integer or a named vector of integers")
    }

    arg::arg_gte(moments,
                 if (is_null(quantile)) .weightit_methods[[method]]$moments_default
                 else 0)

    if (int && any(moments < 1)) {
      arg::err("when {.code int = TRUE}, {.arg moments} must be greater than or equal to 1")
    }

    moments[] <- as.integer(moments)
  }
  else {
    moments <- {
      if (int) 1L
      else .weightit_methods[[method]]$moments_default
    }
  }

  attr(moments, "moments_default") <- .weightit_methods[[method]]$moments_default

  list(moments = moments, int = int, quantile = quantile)
}

.process_MSM_method <- function(is.MSM.method, method) {
  if (is_null(method)) {
    return(FALSE)
  }

  if (is.function(method)) {
    if (isTRUE(is.MSM.method)) {
      arg::err("currently, only user-defined methods that work with {.code is.MSM.method = FALSE} are allowed")
    }

    return(FALSE)
  }

  if (.weightit_methods[[method]]$msm_method_available) {
    if (is_null(is.MSM.method)) {
      return(TRUE)
    }

    arg::arg_flag(is.MSM.method)

    if (!is.MSM.method) {
      arg::msg("{(.method_to_phrase(method))} can be used with a single model when multiple time points are present, but a separate model for each time point will be used instead. To use a single model, set {.arg is.MSM.method} to {.val {TRUE}}")
    }

    return(is.MSM.method)
  }

  if (is_not_null(is.MSM.method)) {

    arg::arg_flag(is.MSM.method)

    if (is.MSM.method) {
      arg::wrn("{(.method_to_phrase(method))} cannot be used with a single model when multiple time points are present. Using a separate model for each time point")
    }
  }

  FALSE
}

.process_missing <- function(missing, method) {
  if (is_null(method)) {
    return("")
  }

  if (is.function(method)) {
    return(missing %or% "ind")
  }

  allowable.missings <- .weightit_methods[[method]]$missing

  if (is_null(missing)) {
    arg::wrn("missing values are present in the covariates. See {.help [{.code ?method_{method}}](WeightIt::method_{method})} for information on how these are handled")
    return(allowable.missings[1L])
  }

  arg::arg_string(missing)

  if (missing %nin% allowable.missings) {
    arg::err("only {.val {allowable.missings}} {?is/are} allowed for {.arg missing} with {(.method_to_phrase(method))}")
  }

  missing
}

.process_missing2 <- function(missing, covs) {
  if (is_null(missing) || identical(missing, "") || !anyNA(covs)) {
    return("")
  }

  missing
}

.missing_to_phrase <- function(missing) {
  switch(missing,
         ind = "missingness indicators",
         saem = "SAEM",
         surr = "surrogate splitting",
         mia = "missingness incorporated in attributes",
         missing)
}

.process_osqp_settings <- function(verbose, ...) {
  A <- ...mget(rlang::fn_fmls_names(osqp::osqpSettings))

  eps <- ...get("eps", 1e-6)
  if (is_not_null(eps)) {
    arg::arg_number(eps)
    arg::arg_gt(eps, 0)
    if (is_null(A[["eps_abs"]])) A[["eps_abs"]] <- eps
    if (is_null(A[["eps_rel"]])) A[["eps_rel"]] <- eps
  }

  if (is_null(A[["max_iter"]])) A[["max_iter"]] <- 5e4L
  arg::arg_count(A[["max_iter"]], "max_iter")
  arg::arg_lt(A[["max_iter"]], Inf, "max_iter")

  if (is_null(A[["eps_abs"]])) A[["eps_abs"]] <- 1e-6
  arg::arg_number(A[["eps_abs"]], "eps_abs")
  arg::arg_gt(A[["eps_abs"]], 0, "eps_abs")

  if (is_null(A[["eps_rel"]])) A[["eps_rel"]] <- 1e-6
  arg::arg_number(A[["eps_rel"]], "eps_rel")
  arg::arg_gt(A[["eps_rel"]], 0, "eps_rel")

  if (is_not_null(A[["time_limit"]])) {
    arg::arg_number(A[["time_limit"]], "time_limit")
    arg::arg_gt(A[["time_limit"]], 0, "time_limit")
  }

  if (is_null(A[["adaptive_rho_interval"]])) A[["adaptive_rho_interval"]] <- 50L
  arg::arg_count(A[["adaptive_rho_interval"]], "adaptive_rho_interval")

  if (utils::packageVersion("osqp") >= "1.0.0") {
    A[["polishing"]] <- ...get("polishing") %or% ...get("polish") %or% TRUE
    arg::arg_flag(A[["polishing"]], "polishing")
    A["polish"] <- list(NULL)
  }
  else {
    A[["polish"]] <- ...get("polish") %or% ...get("polishing") %or% TRUE
    arg::arg_flag(A[["polish"]], "polish")
  }

  if (is_null(A[["polish_refine_iter"]])) A[["polish_refine_iter"]] <- 20L
  arg::arg_count(A[["polish_refine_iter"]], "polish_refine_iter")

  A[["verbose"]] <- verbose

  # do.call(osqp::osqpSettings, A)

  A
}

#The constraints for `osqp::solve_osqp()`. `Amat` has a column of coefficients
#for each constraint other than the bounds on the weights, and `lvec` and `uvec`
#hold their lower and upper limits. The bounds on the weights are added here, as
#a sparse identity matrix, which avoids the n x n dense matrix `diag(n)` (and its
#transpose): each weight is at least `min.w`, except those for which `fixed` is
#`TRUE`, which are fixed at 1. Rows with no finite limit are dropped.
.osqp_constraints <- function(Amat, lvec, uvec, min.w, fixed) {
  A <- rbind(Matrix::Diagonal(nrow(Amat)),
             Matrix::Matrix(t(Amat), sparse = TRUE))

  l <- c(ifelse(fixed, 1, min.w), lvec)
  u <- c(ifelse(fixed, 1, Inf), uvec)

  bounded <- l > -Inf | u < Inf

  list(A = A[bounded, , drop = FALSE],
       l = l[bounded],
       u = u[bounded])
}

#Converts `P` to the sparse upper-triangular matrix `osqp::solve_osqp()` would
#make from it. Doing so before the call lets the dense matrix be freed rather
#than kept alongside the copies made inside `osqp`.
.osqp_P <- function(P) {
  Matrix::.m2sparse(P, "dtCMatrix")
}

.process_osqp_output <- function(opt.out, options.list) {
  if (identical(opt.out$info$status, "maximum iterations reached")) {
    arg::wrn('the optimization failed to converge. Try increasing {.arg max_iter} (current value: {options.list[["max_iter"]]})')
  }
  else if (identical(opt.out$info$status, "run time limit reached")) {
    arg::wrn('the optimization failed to converge. Try increasing {.arg time_limit} (current value: {options.list[["time_limit"]]})')
  }
  else if (!startsWith(opt.out$info$status, "solved")) {
    arg::wrn("no feasible solution could be found that satisfies all constraints. Relax any constraints supplied")
  }

  opt.out
}

.check_user_method <- function(method) {
  #Check to make sure it accepts treat and covs
  if (all(c("covs", "treat") %in% rlang::fn_fmls_names(method))) {
  }
  # else if (all(c("covs.list", "treat.list") %in% rlang::fn_fmls_names(method))) {
  # }
  else {
    arg::err("the user-provided function to {.arg method} must contain {.arg covs} and {.arg treat} as named parameters")
  }
}

.process_ps <- function(ps, data = NULL, treat = NULL) {
  if (is_null(ps)) {
    return(NULL)
  }

  if (rlang::is_string(ps)) {
    if (is_null(data)) {
      arg::err("when {.arg ps} is supplied as a string, an argument must be supplied to {.arg data}")
    }

    if (!utils::hasName(data, ps)) {
      arg::err("when supplied as a string, {.arg ps} must be the name of a variable in {.arg data}")
    }

    ps <- data[[ps]]

    if (!is.numeric(ps)) {
      arg::err("when supplied as a string, {.arg ps} must be the name of a numeric variable in {.arg data}")
    }

    return(ps)
  }

  #A matrix or data frame with one column per treatment level is allowed too; see
  #`?method_ps`
  if (is.data.frame(ps)) {
    if (!all(vapply(ps, is.numeric, logical(1L)))) {
      arg::err("when supplied as a data frame, all columns of {.arg ps} must be numeric")
    }

    ps <- as.matrix(ps)
  }

  if (!is.numeric(ps)) {
    arg::err("the argument to {.arg ps} must be a vector of propensity scores or a string containing the name of a numeric variable in {.arg data} that contains propensity scores")
  }

  if (NROW(ps) != length(treat)) {
    arg::err("{.arg ps} must have the same number of units as the treatment")
  }

  ps
}

.process_focal_and_estimand <- function(focal, estimand, treat, treated = NULL) {
  reported.estimand <- estimand

  if (!has_treat_type(treat)) treat <- assign_treat_type(treat)
  treat.type <- get_treat_type(treat)

  if (treat.type %in% c("continuous", "censoring")) {
    #"ATE" rather than NULL: `weightit()` tests `reported.estimand %in%
    #c("ATT", "ATC")`, and `NULL %in% ...` is logical(0), which `if()` rejects.
    return(list(focal = NULL,
                estimand = "ATE",
                reported.estimand = "ATE"))
  }

  if (estimand %nin% c("ATT", "ATC") && is_not_null(focal)) {
    arg::wrn('{.code estimand = "{estimand}"} is not compatible with {.arg focal}. Setting {.arg estimand} to {.val ATT}')
    reported.estimand <- estimand <- "ATT"
  }

  if (treat.type == "binary") {
    ct <- .get_control_and_treated_levels(treat, estimand, focal, treated)

    focal <- switch(estimand,
                    ATT = ct["treated"],
                    ATC = ct["control"],
                    NULL)

    treated <- ct["treated"]
  }
  else {
    unique.vals <- {
      if (is.character(treat) || is.factor(treat))
        levels(factor(treat, nmax = ceiling(length(treat) / 4)))
      else
        sort(unique(treat, nmax = ceiling(length(treat) / 4)))
    }

    #Check focal
    if (is_not_null(focal) && (length(focal) > 1L || focal %nin% unique.vals)) {
      arg::err("the argument supplied to {.arg focal} must be the name of a level of treatment")
    }

    if (estimand == "ATT") {
      if (is_null(focal)) {
        if (is_null(treated) || treated %nin% unique.vals) {
          arg::err('when {.code estimand = "ATT"} for multi-category treatments, an argument must be supplied to {.arg focal}')
        }

        focal <- treated
      }
    }
    else if (estimand == "ATC") {
      if (is_null(focal)) {
        arg::err('when {.code estimand = "ATC"} for multi-category treatments, an argument must be supplied to {.arg focal}')
      }

      estimand <- "ATT"
    }
  }

  list(focal = unname(focal),
       estimand = estimand,
       reported.estimand = reported.estimand,
       treated = if (treat.type == "binary") unname(treated))
}

.get_control_and_treated_levels <- function(treat, estimand, focal = NULL, treated = NULL) {

  if (is_not_null(.attr(treat, "control")) &&
      is_not_null(.attr(treat, "treated"))) {
    return(setNames(c(.attr(treat, "control"), .attr(treat, "treated")),
                    c("control", "treated")))
  }

  control <- NULL
  throw_message <- FALSE

  unique.vals <- {
    if (is.character(treat) || is.factor(treat))
      levels(factor(treat, nmax = 2L))
    else
      sort(unique(treat, nmax = 2L))
  }

  if (is_not_null(focal)) {
    if (length(focal) > 1L || focal %nin% unique.vals) {
      arg::err("the argument supplied to {.arg focal} must be the name of a level of treatment")
    }

    if (estimand == "ATC") {
      control <- focal
      treated <- NULL
    }
    else {
      treated <- focal
    }
  }
  else if (is_not_null(.attr(treat, "treated"))) {
    treated <- .attr(treat, "treated")
  }
  else if (is_not_null(.attr(treat, "control"))) {
    control <- .attr(treat, "control")
  }
  else if (is_not_null(treated)) {
    if (length(treated) > 1L || treated %nin% unique.vals) {
      arg::err("the argument supplied to {.arg treated} must be the name of a level of treatment")
    }
  }
  else if (is.logical(treat)) {
    treated <- TRUE
    control <- FALSE
  }
  else if (is.numeric(unique.vals)) {
    control <- unique.vals[unique.vals == 0]

    if (is_null(control)) {
      control <- unique.vals[1L]

      throw_message <- TRUE
    }
  }
  else if (can_str2num(unique.vals)) {
    unique.vals.numeric <- str2num(unique.vals)

    control <- unique.vals[unique.vals.numeric == 0]

    if (is_null(control)) {
      control <- unique.vals[which.min(unique.vals.numeric)]

      throw_message <- TRUE
    }
  }
  else {
    treated_options <- c("t", "tr", "treat", "treated", "exposed")
    control_options <- c("c", "co", "ctrl", "control", "unexposed")

    t_match <- which(unique.vals %in% treated_options)
    c_match <- which(unique.vals %in% control_options)

    if (length(t_match) == 1L) {
      treated <- unique.vals[t_match]
    }
    else if (length(c_match) == 1L) {
      control <- unique.vals[c_match]
    }
  }

  if (is_null(control) && is_null(treated)) {
    control <- unique.vals[1L]
    treated <- unique.vals[2L]

    throw_message <- TRUE
  }
  else if (is_null(control)) {
    control <- setdiff(unique.vals, treated)
  }
  else if (is_null(treated)) {
    treated <- setdiff(unique.vals, control)
  }

  if (throw_message) {
    if (estimand == "ATT") {
      arg::msg("assuming {.val {treated}} is the treated level. If not, supply an argument to {.arg focal}")
    }
    else if (estimand == "ATC") {
      arg::msg("assuming {.val {control}} is the control level. If not, supply an argument to {.arg focal}")
    }
    else {
      arg::msg("assuming {.val {treated}} is the treated level. If not, recode the treatment so that 1 is treated and 0 is control")
    }
  }

  setNames(c(control, treated),
           c("control", "treated"))
}

.get_treated_level <- function(treat, estimand, focal = NULL) {
  ct <- .get_control_and_treated_levels(treat, estimand, focal)

  unname(ct["treated"])
}

#The treated level of a binary treatment as `weightit()` or `weightit.fit()` recorded it,
#read off the treatment before `subset` narrows it. `[` on a `treat` is cobalt's method
#(see `cobalt::treat-class`) and carries cobalt's own attributes, not this one, so a
#method that subsets `treat` first would have to resolve the level again -- and say so a
#second time, once per `by` level, whenever the coding is not one that speaks for itself.
#Returns `NULL` when nothing was recorded, leaving `.get_treated_level()` to do the work
#as before.
.recorded_treated_level <- function(treat) {
  .attr(treat, "treated")
}

.process_by <- function(by, data, treat, treat.name = NULL, by.arg = "by") {

  ##Process by
  bad.by <- FALSE
  n <- length(treat)

  if (!has_treat_type(treat)) treat <- assign_treat_type(treat)
  treat.type <- get_treat_type(treat)

  if (rlang::is_missing(by)) {
    bad.by <- TRUE
  }
  else if (is_null(by)) {
    by <- NULL
    by.name <- NULL
  }
  else if (rlang::is_string(by) && utils::hasName(data, by)) {
    by.name <- by
    by <- data[[by]]
  }
  else if (length(dim(by)) == 2L && len(by) == n) {
    by.name <- colnames(by)[1L]
    by <- drop(by[, 1L])
  }
  else if (rlang::is_formula(by, lhs = FALSE)) {
    t.c <- get_covs_and_treat_from_formula2(by, data)
    by <- t.c[["reported.covs"]]
    if (NCOL(by) != 1L) {
      arg::err("only one variable can be on the right-hand side of the formula for {.arg {by.arg}}")
    }
    by.name <- colnames(by)
  }
  else {
    bad.by <- TRUE
  }

  if (bad.by) {
    arg::err("{.arg {by.arg}} must be a string containing the name of the variable in data for which weighting is to occur within strata or a one-sided formula with the stratifying variable on the right-hand side")
  }

  if (anyNA(by)) {
    arg::err("the variable supplied to {.arg {by.arg}} cannot contain any missing ({.val {NA}}) values")
  }

  by.components <- data.frame(by)

  names(by.components) <- colnames(by) %or% by.name

  by.factor <- {
    if (is_null(by)) gl(1, n)
    else factor(by.components[[1L]], levels = sort(unique(by.components[[1L]])),
                labels = paste(names(by.components), "=",
                               add_quotes(sort(unique(by.components[[1L]])),
                                          is.character(by.components[[1L]]) ||
                                            is.factor(by.components[[1L]]))))
  }

  if (treat.type == "censoring") {
    #A censoring indicator need not take both values within each group, but a group
    #in which every unit is censored has no units left to weight. Only relevant when
    #grouping actually occurs; the all-censored sample as a whole is handled by the
    #weighting functions, which warn and return weights of 0.
    if (nlevels(by.factor) > 1L) {
      C <- .make_cens_treat(treat)

      if (any_apply(levels(by.factor), function(x) {
        all(C[by.factor == x] == 1, na.rm = TRUE)
      })) {
        arg::err("all units are censored in at least one of the groups formed by {.arg {by.arg}}. Consider coarsening {.arg {by.arg}}")
      }
    }
  }
  else if (treat.type != "continuous" &&
           any_apply(levels(by.factor), function(x) length(unique(treat)) != length(unique(treat[by.factor == x])))) {
    if (is_null(treat.name)) {
      arg::err("not all the groups formed by {.arg {by.arg}} contain all treatment levels. Consider coarsening {.arg {by.arg}}")
    }
    else {
      arg::err("not all the groups formed by {.arg {by.arg}} contain all treatment levels in {.var {treat.name}}. Consider coarsening {.arg {by.arg}}")
    }
  }

  attr(by.components, "by.factor") <- by.factor

  by.components
}

# Expand a single `by` group's Mparts (built on the group subset) to full-sample
# size so it can be stacked block-diagonally with the other groups' Mparts by the
# shared machinery in .compute_vcov(). Estimating weights separately within each
# `by` group is asymptotically equivalent to a single joint model in which the
# `by` variable is fully interacted with every predictor, and that joint model's
# stacked estimating equations are exactly block-diagonal across groups: each
# group's score/derivative contributes only for its own units and zero elsewhere,
# and each group's weight function is 1 outside the group (so the product across
# groups that .compute_vcov() forms reduces to each unit's own group weight).
.expand_Mparts_by <- function(Mparts, subset, treat) {
  if (is_null(Mparts)) {
    return(NULL)
  }

  sub <- which(subset)
  n <- length(treat)

  #The method-specific design (mod_covs/C/moment expansions/etc.) and treatment
  #are only available inside the per-group Mparts, so close over them; the
  #Xtreat/A the stacker passes in are ignored by these wrapped functions.
  Xg <- Mparts[["Xtreat"]]
  Ag <- Mparts[["A"]]
  psi_orig <- Mparts[["psi_treat"]]
  wfun_orig <- Mparts[["wfun"]]
  dw_orig <- Mparts[["dw_dBtreat"]]
  hess_orig <- Mparts[["hess_treat"]]

  Mparts[["psi_treat"]] <- function(Btreat, Xtreat, A, SW) {
    res <- psi_orig(Btreat, Xg, Ag, SW[sub])
    out <- matrix(0, nrow = n, ncol = ncol(res))
    out[sub, ] <- res
    out
  }

  Mparts[["wfun"]] <- function(Btreat, Xtreat, A) {
    out <- rep.int(1, n)
    out[sub] <- wfun_orig(Btreat, Xg, Ag)
    out
  }

  if (is_not_null(dw_orig)) {
    Mparts[["dw_dBtreat"]] <- function(Btreat, Xtreat, A, SW) {
      res <- dw_orig(Btreat, Xg, Ag, SW[sub])
      out <- matrix(0, nrow = n, ncol = ncol(res))
      out[sub, ] <- res
      out
    }
  }

  if (is_not_null(hess_orig)) {
    Mparts[["hess_treat"]] <- function(Btreat, Xtreat, A, SW) {
      hess_orig(Btreat, Xg, Ag, SW[sub]) #q x q, unaffected by n
    }
  }

  #Full-length placeholder so the stacker's rep_with(1, A.list[[1L]]) has length n
  Mparts[["A"]] <- treat

  Mparts
}

# Convert a stabilization-numerator Mpart for stacking: stabilization weights
# enter the final weights as 1/w_num, so invert wfun and apply the quotient rule
# to its derivative (d(1/w)/dB = -w'/w^2).
#
# A censoring numerator is a censoring model like any other, so its weights are
# \eqn{(1 - C)/(1 - p)}: exactly 0 for the units censored at that time point, whose
# reciprocal is `Inf` and would give `0 * Inf = NaN` once multiplied by the
# denominator's weight of 0. Those units are held at a factor of 1 instead (and their
# derivative at 0, since the factor is then constant in `Btreat`). Their value is
# arbitrary -- the denominator's weight and derivative are both exactly 0 there, so
# it cancels out of both the weights and the correction -- but it must be finite.
#
# The zeros are detected from `wfun` itself rather than from `A`, because a numerator
# fit on a risk set comes back already expanded by `.expand_Mparts_by()`, whose
# wrappers ignore the `A` they are passed in favor of the one they closed over. Every
# `.cens` method's weights are exactly 0 for the censored units, and an expanded
# `wfun` returns 1 (never 0) outside its subset, so the test is exact either way.
.invert_num_Mpart <- function(Mparts, censoring = FALSE) {
  if (is_null(Mparts)) {
    return(NULL)
  }

  .wfun <- Mparts[["wfun"]]
  .dw_dBtreat <- Mparts[["dw_dBtreat"]]

  if (censoring) {
    Mparts[["wfun"]] <- function(Btreat, Xtreat, A) {
      w <- .wfun(Btreat, Xtreat, A)

      1 / (w + (w == 0))
    }

    if (is_not_null(.dw_dBtreat)) {
      Mparts[["dw_dBtreat"]] <- function(Btreat, Xtreat, A, SW) {
        w <- .wfun(Btreat, Xtreat, A)

        out <- -.dw_dBtreat(Btreat, Xtreat, A, SW) / w^2
        out[w == 0, ] <- 0

        out
      }
    }
  }
  else {
    Mparts[["wfun"]] <- Invert(.wfun)

    if (is_not_null(.dw_dBtreat)) {
      Mparts[["dw_dBtreat"]] <- function(Btreat, Xtreat, A, SW) {
        -.dw_dBtreat(Btreat, Xtreat, A, SW) / .wfun(Btreat, Xtreat, A)^2
      }
    }
  }

  Mparts
}

# The weights to divide by in the stabilization step. Their reciprocal is the
# stabilization factor: \eqn{P(A = a | V)} for a treatment, and \eqn{P(C = 0 | V)}
# for the units still under observation under censoring. A censoring numerator gives
# weights of exactly 0 for the units censored at that time point; those are replaced
# by 1, holding their factor at 1 to match `.invert_num_Mpart()`, which is where the
# reasoning lives.
.num_stab_weights <- function(sw_obj, censoring = FALSE) {
  w <- sw_obj[["weights"]]

  if (censoring) {
    return(w + (w == 0))
  }

  w
}

#The language objects to be checked for existence in a numerator formula. Any
#lme4-style bar terms are replaced by the names of the variables that appear in
#them; evaluating a bar term itself would apply `|` to those variables (a spurious
#warning for factors, a silent success for anything else) rather than test whether
#they exist.
.num_formula_vars <- function(f) {
  bars <- .find_re_bars(f)

  fe.vars <- as.list(.attr(terms(if (is_null(bars)) f else .no_re_bars(f)),
                           "variables")[-1L])

  re.vars <- unique(unlist(lapply(bars, get_varnames)))

  c(fe.vars, lapply(re.vars, str2lang))
}

#Variables in a numerator formula are looked up in `data` and then in the
#formula's own environment, which is where the numerator model finds them too
#(see `.stab_formula_env()`).
.check_num.formula <- function(num.formula, data, formula.list, stab_arg = "num.formula") {
  if (rlang::is_formula(num.formula)) {
    if (!rlang::is_formula(num.formula, lhs = FALSE)) {
      arg::err("the argument to {.arg {stab_arg}} must have right hand side variables but not a response variable (e.g., {.code ~ V1 + V2})")
    }

    num.formula <- list(num.formula)
  }
  else if (is.list(num.formula)) {
    if (length(num.formula) != length(formula.list)) {
      arg::err("when supplied as a list, {.arg {stab_arg}} must have as many entries as {.arg formula.list}")
    }

    if (!all_apply(num.formula, rlang::is_formula, lhs = FALSE)) {
      arg::err("{.arg {stab_arg}} must be a single formula with no response variable and with the stabilization factors on the right hand side or a list thereof")
    }
  }
  else {
    arg::err("{.arg {stab_arg}} must be a single formula with no response variable and with the stabilization factors on the right hand side or a list thereof")
  }

  rhs.vars.failed <- unlist(lapply(num.formula, function(f) {
    vars <- .num_formula_vars(f)
    env <- rlang::f_env(f)

    failed <- vapply(vars, function(v) {
      null_or_error(try(eval(v, data, env), silent = TRUE))
    }, logical(1L))

    vapply(vars[failed], deparse1, character(1L))
  }))

  if (is_not_null(rhs.vars.failed)) {
    arg::err(c("All variables in {.arg {stab_arg}} must be variables in {.arg data} or objects in the environment in which {.arg {stab_arg}} was created.",
               "i" = "Missing variables: {.var {unique(rhs.vars.failed)}}.",
               "i" = "Supplying all variables in {.arg data} is safest."))
  }
}

#The environment of a numerator model formula built from `f`, the treatment (or
#censoring) formula, and `num.formula`, the user's numerator formula for this
#time point, if any. `update()` and `as.formula()` would give the new formula the
#environment of `f` or of the calling frame, so a variable found only where
#`num.formula` was created would not be found by the model, though it passed
#`.check_num.formula()`.
.stab_formula_env <- function(f, num.formula = NULL) {
  if (rlang::is_formula(num.formula)) rlang::f_env(num.formula)
  else rlang::f_env(f)
}

#Build the data.frame and model formula for a random-effects (lme4-style) PS
#model. `covs` is the processed fixed-effects design matrix (already subset);
#`bars` is the list of bar terms from `.find_re_bars()`. The random-effects
#variables (grouping factors and any random-slope variables) are pulled fresh
#from the original `.data` (subset to the current `by` group), because `covs`
#has already been expanded to a numeric model matrix. Fixed-effect columns are
#renamed to non-syntactic-safe placeholders (`.x1`, `.x2`, ...) for the fit; the
#coefficients are never interpreted, only the predictions.
.make_re_data_formula <- function(covs, treat, s.weights, bars, .data, subset) {
  re.vars <- unique(unlist(lapply(bars, get_varnames)))

  not.found <- setdiff(re.vars, names(.data))
  if (is_not_null(not.found)) {
    arg::err("the variable{?s} {.var {not.found}} in the random effects component of {.arg formula} {?was/were} not found in the dataset")
  }

  re.data <- as.data.frame(.data)[subset, re.vars, drop = FALSE]

  if (anyNA(re.data)) {
    arg::err("missing values are not allowed in the random effects grouping or slope variables")
  }

  if (ncol(covs) > 0L) {
    fe.data <- as.data.frame(covs)
    names(fe.data) <- paste0(".x", seq_col(covs))
    data <- cbind(data.frame(.treat = treat, .s.weights = s.weights),
                  fe.data, re.data)
    fe.string <- paste(names(fe.data), collapse = " + ")
  }
  else {
    data <- cbind(data.frame(.treat = treat, .s.weights = s.weights),
                  re.data)
    fe.string <- "1"
  }

  re.string <- paste(sprintf("(%s)", vapply(bars, deparse1, character(1L))),
                     collapse = " + ")

  formula <- stats::as.formula(sprintf(".treat ~ %s + %s", fe.string, re.string))

  list(data = data, formula = formula)
}

#Convert a list of lme4-style bar terms into the `random` argument accepted by
#mclogit::mblogit(): a one-sided formula `~ 1 | group` (or a list thereof).
.bars_to_mclogit_random <- function(bars) {
  out <- lapply(bars, function(b) stats::as.formula(call("~", b)))

  if (length(out) == 1L) out[[1L]] else out
}

.make_covs_full_rank <- function(covs, with.intercept = TRUE) {
  if (ncol(covs) <= 1L) {
    return(covs)
  }

  colinear.covs.to.remove <- setdiff(colnames(covs),
                                     colnames(make_full_rank(covs, with.intercept = with.intercept)))

  covs[, colnames(covs) %nin% colinear.covs.to.remove, drop = FALSE]
}

.make_closer_to_1 <- function(x) {
  if (is.character(x) || is.factor(x) || all_the_same(x)) {
    return(x)
  }

  if (is_binary(x)) {
    return(as.numeric(x == max(x, na.rm = TRUE)))
  }

  (x - mean_fast(x, TRUE)) / sd(x, na.rm = TRUE)
}

.make_covs_closer_to_1 <- function(covs) {
  for (i in seq_col(covs)) {
    covs[, i] <- .make_closer_to_1(covs[, i])
  }

  covs
}

.apply_moments_int_quantile <- function(d, moments = integer(), int = FALSE, quantile = list(),
                                        center = TRUE, orthogonal_poly = TRUE, s.weights = NULL,
                                        focal = NULL, treat = NULL, const = 2000) {

  if (is_null(d)) {
    return(d)
  }

  if (!is.numeric(d)) {
    arg::err("an error occurred, probably a bug")
  }

  binary.vars <- is_binary_col(d)

  if (center && (int || !orthogonal_poly) && !all(binary.vars)) {
    d[, !binary.vars] <- center_w(d[, !binary.vars, drop = FALSE],
                                  s.weights)
  }

  nd <- NCOL(d)

  # moments
  default_moments <- .attr(moments, "moments_default") %or% 1L
  poly <- setNames(rep.int(default_moments, nd),
                   colnames(d))

  if (length(moments) == 1L && (is_null(names(moments)) || !nzchar(names(moments)))) {
    poly[] <- moments
  }
  else {
    in_poly_and_moments <- intersect(names(poly), names(moments))
    poly[in_poly_and_moments] <- moments[in_poly_and_moments]
  }

  # Binary variables get no poly
  poly[binary.vars] <- pmin(poly[binary.vars], 1L)

  poly_terms <- poly_co.names <- make_list(colnames(d)[poly > 0L])

  for (i in names(poly_terms)) {
    if (poly[i] == 1L) {
      poly_terms[[i]] <- d[, i]
      poly_co.names[[i]] <- i
    }
    else {
      poly_terms[[i]] <- stats::poly(d[, i], degree = poly[i],
                                     raw = !orthogonal_poly, simple = TRUE)
      poly_co.names[[i]] <- sprintf("%s%s%s",
                                    if (orthogonal_poly) "orth_" else "",
                                    i,
                                    num_to_superscript(seq_len(poly[i])))
    }
  }

  # int
  if (int && nd > 1L) {
    ints_to_make <- utils::combn(colnames(d), 2L, simplify = FALSE)

    int_terms <- int_co.names <- make_list(length(ints_to_make))

    for (i in seq_along(ints_to_make)) {
      int_i <- d[, ints_to_make[[i]][1L]] * d[, ints_to_make[[i]][2L]]

      if (!all_the_same(int_i)) {
        int_terms[[i]] <- int_i
        int_co.names[[i]] <- sprintf("%s * %s",
                                     ints_to_make[[i]][1L],
                                     ints_to_make[[i]][2L])
      }
    }
  }
  else {
    int_terms <- int_co.names <- list()
  }

  # quantile
  if (all(binary.vars)) {
    qu <- list()
  }
  else {
    qu <- make_list(colnames(d)[!binary.vars])

    if (length(quantile) == 1L && (is_null(names(quantile)) || !nzchar(names(quantile)))) {
      qu[] <- quantile[rep.int(1L, sum(!binary.vars))]
    }
    else {
      if (any(names(quantile) %in% colnames(d)[binary.vars])) {
        arg::wrn("ignoring {.arg quantile} constraints on binary and categorical variables")
      }

      in_qu_and_quantile <- intersect(names(qu), names(quantile))
      qu[in_qu_and_quantile] <- quantile[in_qu_and_quantile]
    }

    qu <- clear_null(qu)
  }

  if (is_not_null(qu)) {
    if (is_not_null(focal) && is_not_null(s.weights)) {
      s.weights <- s.weights[treat == focal]
    }

    quantile_terms <- quantile_co.names <- make_list(names(qu))

    for (i in names(qu)) {
      target <- if (is_null(focal)) d[, i] else d[treat == focal, i]

      quantile_terms[[i]] <- do.call("cbind", lapply(qu[[i]], function(q) {
        plogis(const * (d[, i] - w.quantile(target, q, s.weights)))
      }))

      quantile_co.names[[i]] <- paste0(i, "_", qu[[i]])
    }
  }
  else {
    quantile_terms <- quantile_co.names <- list()
  }

  if (is_null(poly_terms) && is_null(int_terms) && is_null(quantile_terms)) {
    return(matrix(ncol = 0L, nrow = nrow(d), dimnames = list(rownames(d), NULL)))
  }

  out <- do.call("cbind", c(poly_terms, int_terms, quantile_terms))
  colnames(out) <- c(unlist(poly_co.names), unlist(int_co.names), unlist(quantile_co.names))

  # Remove single values
  single_value <- apply(out, 2L, all_the_same)

  if (!any(single_value)) {
    return(out)
  }

  out[, !single_value, drop = FALSE]
}

get.s.d.denom.weightit <- function(s.d.denom = NULL, estimand = NULL, weights = NULL, treat = NULL, focal = NULL) {
  s.d.denom.specified <- is_not_null(s.d.denom)
  estimand.specified <- is_not_null(estimand)
  if (!is.factor(treat)) treat <- factor(treat)

  if (s.d.denom.specified) {
    allowable.s.d.denoms <- c("treated", "control", "pooled", "all", "weighted", "hedges")

    try.s.d.denom <- try(arg::match_arg(s.d.denom, allowable.s.d.denoms), silent = TRUE)

    if (!null_or_error(try.s.d.denom)) {
      return(try.s.d.denom)
    }
  }

  if (estimand.specified) {
    allowable.estimands <- c("ATT", "ATC", "ATE", "ATO", "ATM")

    try.estimand <- try(arg::match_arg(estimand, allowable.estimands), silent = TRUE)

    if (!null_or_error(try.estimand) && try.estimand %nin% c("ATC", "ATT")) {
      s.d.denom <- switch(try.estimand,
                          ATO =, ATM = "weighted",
                          "pooled")
      return(s.d.denom)
    }
  }

  if (is_not_null(focal)) {
    return(focal)
  }

  if (is_null(weights) || all_the_same(weights)) {
    return("pooled")
  }

  for (tv in levels(treat)) {
    if (all_the_same(weights[treat == tv]) &&
        !all_the_same(weights[treat != tv])) {
      return(tv)
    }
  }

  "pooled"
}

.check_estimated_weights <- function(w, treat, treat.type, s.weights,
                                     covs.empty = FALSE) {

  tw <- w * s.weights

  extreme.warn <- FALSE
  if (all_the_same(w)) {
    #Some constant weights are correct by construction rather than a sign of
    #failure. A covariate-free model cannot fail, and its weights are constant
    #whenever they should be (e.g., for a continuous treatment, whose conditional
    #density is then its marginal density, or when the weights are stabilized by
    #the same marginal model). For censoring, 1 means no unit was censored and 0
    #means every unit was; the latter is already reported by the weighting
    #function itself.
    expected <- switch(treat.type,
                       censoring = c(0, 1),
                       numeric())

    if (!covs.empty && !any(check_if_zero(w[1L] - expected))) {
      arg::wrn("all weights are {.val {w[1L]}}, possibly indicating an estimation failure")
    }
  }
  else if (treat.type == "censoring") {
    #Censored units have a weight of 0 by construction, so judge extremeness
    #among the units still under observation only.
    keep <- !check_if_zero(w) & is.finite(tw)

    if (!any(keep)) {
      arg::wrn("all weights are {.val {0}}, indicating that all units are censored")
    }
    else if (sum(keep) > 1L) {
      w.cv <- sd(tw[keep], na.rm = TRUE) / mean(tw[keep], na.rm = TRUE)
      if (!is.finite(w.cv) || w.cv > 4) extreme.warn <- TRUE
    }
  }
  else if (treat.type == "continuous") {
    w.cv <- sd(tw, na.rm = TRUE) / mean(tw, na.rm = TRUE)
    if (!is.finite(w.cv) || w.cv > 4) extreme.warn <- TRUE
  }
  else {
    t.levels <- unique(treat)
    bad.treat.groups <- setNames(rep.int(FALSE, length(t.levels)), t.levels)
    for (i in t.levels) {
      ti <- which(treat == i)
      if (all(is.na(w[ti])) || all(check_if_zero(w[ti]))) {
        bad.treat.groups[as.character(i)] <- TRUE
      }
      else if (!extreme.warn && sum(is.finite(tw[ti])) > 1L) {
        w.cv <- sd(tw[ti], na.rm = TRUE) / mean(tw[ti], na.rm = TRUE)
        if (!is.finite(w.cv) || w.cv > 4) {
          extreme.warn <- TRUE
        }
      }
    }

    if (any(bad.treat.groups)) {
      arg::wrn("all weights are {.or {.val {c(NA, 0)}}} in treatment {cli::qty(sum(bad.treat.groups))} group{?s} {.val {t.levels[bad.treat.groups]}}")
    }
  }

  if (extreme.warn) {
    arg::wrn("some extreme weights were generated. Examine them with {.fun summary} and maybe trim them with {.fun trim}")
  }

  if (any(tw < 0)) {
    arg::wrn("some weights are negative; these cannot be used in most model fitting functions")
  }
}

.subclass_ps_multi <- function(ps_mat, treat, estimand = "ATE", focal = NULL, subclass) {
  arg::arg_count(subclass)
  subclass <- round(subclass)

  estimand <- toupper(estimand)

  if (estimand %nin% c("ATE", "ATT")) {
    arg::err("only the ATE, ATT, and ATC are compatible with stratification weights")
  }

  if (is_not_null(focal)) {
    ps_mat <- ps_mat[, c(focal, setdiff(colnames(ps_mat), focal)), drop = FALSE]
  }

  ps_sub <- sub_mat <- ps_mat * 0

  for (i in colnames(ps_mat)) {
    if (estimand == "ATE") {
      sub <- findInterval(ps_mat[, as.character(i)],
                          quantile(ps_mat[, as.character(i)],
                                   seq(0, 1, length.out = subclass + 1L)),
                          all.inside = TRUE) |>
        as.integer()
    }
    else if (estimand == "ATT") {
      if (i != focal) {
        ps_mat[, as.character(i)] <- 1 - ps_mat[, as.character(i)]
      }

      sub <- findInterval(ps_mat[, as.character(i)],
                          quantile(ps_mat[treat == focal, as.character(i)],
                                   seq(0, 1, length.out = subclass + 1L)),
                          all.inside = TRUE) |>
        as.integer()
    }

    sub_tab <- table(treat, sub)

    if (any(sub_tab == 0L)) {
      sub <- .subclass_scoot(sub, treat, ps_mat[, i])
      sub_tab <- table(treat, sub)
    }

    sub <- as.character(sub)

    sub_totals <- colSums(sub_tab)
    sub_ps <- setNames(sub_tab[as.character(i), ] / sub_totals,
                       colnames(sub_tab))

    ps_sub[, i] <- sub_ps[sub]
    sub_mat[, i] <- sub

    if (ncol(ps_sub) == 2L) {
      ps_sub[, colnames(ps_sub) != i] <- 1 - ps_sub[, i]
      sub_mat[, colnames(sub_mat) != i] <- sub
      break
    }
  }

  attr(ps_sub, "sub_mat") <- sub_mat

  ps_sub
}

.subclass_ps_bin <- function(ps, treat, estimand = "ATE", subclass) {
  subclass <- round(subclass)

  estimand <- toupper(estimand)

  if (estimand %nin% c("ATE", "ATT", "ATC")) {
    arg::err("only the ATE, ATT, and ATC are compatible with stratification weights")
  }

  sub <- findInterval(ps,
                      quantile(switch(estimand,
                                      ATE = ps,
                                      ATT = ps[treat == 1],
                                      ATC = ps[treat == 0]),
                               seq(0, 1, length.out = subclass + 1L)),
                      all.inside = TRUE) |>
    as.integer()

  max_sub <- max(sub)
  sub_tab1 <- tabulate(sub[treat == 1], max_sub)
  sub_tab0 <- tabulate(sub[treat == 0], max_sub)

  if (any(sub_tab1 == 0L) || any(sub_tab0 == 0L)) {
    sub <- .subclass_scoot(sub, treat, ps)
    sub_tab1 <- tabulate(sub[treat == 1], max_sub)
    sub_tab0 <- tabulate(sub[treat == 0], max_sub)
  }

  sub_totals <- sub_tab1 + sub_tab0
  sub1_prop <- sub_tab1 / sub_totals

  sub_ps <- sub1_prop[sub]

  attr(sub_ps, "sub") <- sub

  sub_ps
}

.subclass_scoot <- function(sub, treat, x, min.n = 1L) {
  #Reassigns subclasses so there are no empty subclasses
  #for each treatment group. min.n is the smallest a
  #subclass is allowed to be.
  treat <- as.character(treat)
  unique.treat <- unique(treat, nmax = 2L)

  names(x) <- seq_along(x)
  names(sub) <- seq_along(sub)
  original.order <- names(x)

  nsub <- nunique(sub)

  #Turn subs into a contiguous sequence
  sub <- setNames(seq_len(nsub), sort(unique(sub)))[as.character(sub)] |>
    setNames(original.order)

  if (any(table(treat) < nsub * min.n)) {
    arg::err("too many subclasses were requested")
  }

  for (t in unique.treat) {
    if (sum(treat == t) == nsub) {
      sub[treat == t] <- seq_len(nsub)
    }
  }

  sub_tab <- table(treat, sub)

  if (all(sub_tab > 0L)) {
    return(sub)
  }

  .soft_thresh <- function(x, minus = 1) {
    x <- x - minus
    x[x < 0] <- 0
    x
  }

  for (t in unique.treat) {
    for (n in seq_len(min.n)) {
      while (any(sub_tab[t, ] == 0L)) {
        first_0 <- which(sub_tab[t, ] == 0L)[1L]

        if (first_0 == nsub ||
            (first_0 != 1L &&
             sum(.soft_thresh(sub_tab[t, seq_len(first_0 - 1L)]) / abs(first_0 - seq_len(first_0 - 1L))) >=
             sum(.soft_thresh(sub_tab[t, seq(first_0 + 1L, nsub)]) / abs(first_0 - seq(first_0 + 1L, nsub))))) {
          #If there are more and closer nonzero subs to the left...
          first_non0_to_left <- max(seq_len(first_0 - 1L)[sub_tab[t, seq_len(first_0 - 1L)] > 0L])

          name_to_move <- names(sub)[which(x == max(x[treat == t & sub == first_non0_to_left]) &
                                             treat == t & sub == first_non0_to_left)[1L]]

          sub[name_to_move] <- first_0
          sub_tab[t, first_0] <- 1L
          sub_tab[t, first_non0_to_left] <- sub_tab[t, first_non0_to_left] - 1L

        }
        else {
          #If there are more and closer nonzero subs to the right...
          first_non0_to_right <- min(seq(first_0 + 1L, nsub)[sub_tab[t, seq(first_0 + 1L, nsub)] > 0L])
          name_to_move <- names(sub)[which(x == min(x[treat == t & sub == first_non0_to_right]) &
                                             treat == t & sub == first_non0_to_right)[1L]]
          sub[name_to_move] <- first_0
          sub_tab[t, first_0] <- 1L
          sub_tab[t, first_non0_to_right] <- sub_tab[t, first_non0_to_right] - 1L
        }
      }

      sub_tab[t, ] <- sub_tab[t, ] - 1L
    }
  }

  #Unsort
  sub[names(sub)]
}

stabilize_w <- function(weights, treat) {
  t.levels <- {
    if (is.factor(treat)) levels(treat)
    else unique(treat)
  }

  w.names <- names(weights)

  tab <- vapply(t.levels, function(x) mean_fast(treat == x), numeric(1L)) |>
    setNames(t.levels)

  setNames(weights * tab[as.character(treat)], w.names)
}

.get_make_dens_fun <- function(density = NULL, bw = NULL, adjust = NULL, kernel = NULL,
                               n = NULL, use.kernel = FALSE) {

  if (is_not_null(use.kernel) && !isFALSE(use.kernel)) {
    if (isTRUE(use.kernel)) {
      arg::wrn('{.arg use.kernel} is deprecated; use {.code density = "kernel"} instead. Setting {.code density = "kernel"}')
      density <- "kernel"
    }
    else {
      arg::wrn("{.arg use.kernel} is deprecated")
    }
  }

  if (is_null(density)) {
    density <- dnorm
  }

  arg::arg_or(density,
              arg::arg_string,
              arg::arg_function)

  #Marks the standard normal density, whose derivative is known in closed form
  #(see `.dw_dB_gaussian_ls()`)
  is_dnorm <- identical(density, dnorm) || identical(density, "dnorm")

  .check_density <- function(p) {
    if (is_null(p) || !is.numeric(p) || anyNA(p)) {
      arg::err("there was a problem with the output of {.arg density}. Try another density function or leave it blank to use the Gaussian density")
    }

    if (!all(is.finite(p)) || any(p < 0)) {
      arg::err("the input to {.arg density} may not accept the full range of standardized treatment values or residuals")
    }

    p
  }

  if (is.function(density)) {
    make_dens_fun <- function(mu, weights, grid) {
      function(r) {
        density(r) |> .check_density()
      }
    }

    attr(make_dens_fun, "is_dnorm") <- is_dnorm

    return(make_dens_fun)
  }

  if (density == "kernel") {
    if (is_null(n)) n <- 512L
    if (is_null(adjust)) adjust <- 1
    if (is_null(bw)) bw <- "nrd0"
    if (is_null(kernel)) kernel <- "gaussian"

    #`warnWbw` (R >= 4.3.0) silences the warning that the bandwidth ignores the weights;
    #older versions of R neither give that warning nor accept the argument
    .density <- stats::density

    if (getRversion() >= "4.3.0") {
      .density <- function(...) {
        stats::density(..., warnWbw = FALSE)
      }
    }

    make_dens_fun <- function(mu, weights, grid) {
      .d <- .density(mu,
                     weights = weights / sum(weights),
                     n = n,
                     give.Rkern = FALSE,
                     bw = bw,
                     adjust = adjust,
                     kernel = kernel,
                     from = min(grid),
                     to = max(grid))

      function(r) {
        approxfun(x = .d$x, y = .d$y)(r) |>
          .check_density()
      }
    }

    attr(make_dens_fun, "is_kernel") <- TRUE

    return(make_dens_fun)
  }

  if (density == "dlaplace") {
    density <- function(x) {
      exp(-abs(x)) / 2
    }
  }
  else {
    splitdens <- strsplit(density, "_", fixed = TRUE)[[1L]]

    splitdens1 <- get0(splitdens[1L], mode = "function", envir = parent.frame())

    if (is_null(splitdens1)) {
      arg::err("{.val {density}} is not an appropriate argument to {.arg density} because {.fun {splitdens[1L]}} is not an available function")
    }

    if (length(splitdens) > 1L && !can_str2num(splitdens[-1L])) {
      bad_str <- which(!vapply(splitdens[-1L], can_str2num, logical(1L)))
      arg::err("{.val {density}} is not an appropriate argument to {.arg density} because {.val {splitdens[-1L][bad_str]}} cannot be coerced to numeric")
    }

    .args <- as.list(str2num(splitdens[-1L]))

    density <- function(x) {
      rlang::try_fetch({
        do.call(splitdens1, c(list(x), .args))
      },
      error = function(e) {
        arg::err(c("An error occurred when applying {.arg density}.",
                   "!" = "{conditionMessage(e)}"))
      })
    }
  }

  make_dens_fun <- function(mu, weights, grid) {
    function(r) {
      density(r) |> .check_density()
    }
  }

  attr(make_dens_fun, "is_dnorm") <- is_dnorm

  make_dens_fun
}

#`sd` is one residual SD for all units or, for a location-scale model, one per
#unit; the latter is handled by `.get_w_from_gps_internal_cont_ls()`.
.get_w_from_gps_internal_cont <- function(mu, treat, sd = NULL, s.weights, make_dens_fun, n = 50L) {
  #Get weights
  r <- treat - mu

  if (is_null(sd)) {
    sd <- sqrt(w.m((r - w.m(r, s.weights))^2, s.weights))
  }

  if (length(sd) > 1L) {
    if (!all_the_same(sd)) {
      return(.get_w_from_gps_internal_cont_ls(mu, treat, sd, s.weights, make_dens_fun))
    }

    sd <- sd[1L]
  }

  t_grid <- seq(min(treat), max(treat), length.out = n)
  t_mu_grid <- outer(t_grid, mu, "-") / sd

  dens_fun <- make_dens_fun(mu = r / sd,
                            weights = s.weights,
                            grid = t_mu_grid)

  ## Conditional density
  dens_denom <- dens_fun(r / sd)

  ## Marginalize over conditional density to get marginal density
  dens_num <- dens_fun(as.vector(t_mu_grid)) |>
    matrix(ncol = n, byrow = TRUE) |>
    col.w.m(s.weights) |>
    # approx(x = t_grid, xout = treat) |> #linear
    spline(x = t_grid, xout = treat) |> #spline
    getElement("y")

  # d1 <- dens_fun(as.vector(t_mu_grid))
  # d2 <- d1 |> matrix(ncol = n, byrow = TRUE)
  # d3 <- d2 |> col.w.m(s.weights)
  # d4 <- d3 |> spline(x = t_grid, xout = treat)
  # dens_num <- d4 |> getElement("y")

  # plot(x = treat[order(treat)],
  #      y = dens_num[order(treat)],
  #      type = "l")

  dens_num / dens_denom
}

#Weights for a location-scale model, in which each unit has its own residual SD.
#The conditional density of the treatment is the density of the standardized
#residual divided by the SD, and the marginal density is its sampling-weighted
#average over units. That average is the sum of one narrow peak per unit with a
#small SD, which no interpolation through a grid captures (with 2000 units and
#log SDs with an SD of 1, a spline through 1000 grid points was off by 13% for
#some units), so it is computed exactly at each distinct treatment value, in
#chunks to bound memory. That costs O(n^2), about 1.5 seconds with 10,000 units;
#with more than 20,000 distinct values, it is computed exactly on a grid of 1000
#points and interpolated on the log scale instead.
.get_w_from_gps_internal_cont_ls <- function(mu, treat, sd, s.weights, make_dens_fun,
                                             max_exact = 2e4, n_grid = 1000L,
                                             chunk = 2e6) {
  r <- treat - mu

  dens_fun <- make_dens_fun(mu = r / sd,
                            weights = s.weights,
                            grid = c((min(treat) - mu) / sd, (max(treat) - mu) / sd))

  ## Conditional density
  dens_denom <- dens_fun(r / sd) / sd

  ## Marginal density at the points `pts`
  ut <- unique(treat)

  pts <- {
    if (length(ut) <= max_exact) ut
    else seq(min(treat), max(treat), length.out = n_grid)
  }

  sw <- s.weights / sum(s.weights)
  rows <- max(1L, floor(chunk / length(mu)))

  dens_pts <- numeric(length(pts))

  for (start in seq(1L, length(pts), by = rows)) {
    i <- start:min(length(pts), start + rows - 1L)
    sd_rep <- rep(sd, each = length(i))

    dens_pts[i] <- (dens_fun((outer(pts[i], mu, "-") / sd_rep)) / sd_rep) |>
      matrix(nrow = length(i)) |>
      tcrossprod(t(sw)) |>
      drop()
  }

  dens_num <- {
    if (length(ut) <= max_exact) dens_pts[match(treat, ut)]
    else exp(spline(x = pts, y = log(dens_pts), xout = treat)[["y"]])
  }

  dens_num / dens_denom
}

.get_w_from_ps_internal_bin <- function(ps, treat, estimand = "ATE",
                                        subclass = NULL) {

  estimand <- toupper(estimand)
  w <- rep_with(1, treat)

  #Assume treat is binary
  if (is_not_null(subclass)) {
    #Get MMW subclass propensity scores
    arg::arg_count(subclass)
    ps <- .subclass_ps_bin(ps, treat, estimand, subclass)
  }

  i0 <- which(treat == 0)

  if (estimand == "ATE") {
    w[i0] <- 1 / (1 - ps[i0])
    w[-i0] <- 1 / ps[-i0]
  }
  else if (estimand == "ATT") {
    w[i0] <- .p2o(ps[i0])
  }
  else if (estimand == "ATC") {
    w[-i0] <- .p2o(1 - ps[-i0])
  }
  else if (estimand == "ATO") {
    w[i0] <- ps[i0]
    w[-i0] <- 1 - ps[-i0]
  }
  else if (estimand == "ATM") {
    w[i0][ps[i0] < .5] <- .p2o(ps[i0][ps[i0] < .5])
    w[-i0][ps[-i0] > .5] <- .p2o(1 - ps[-i0][ps[-i0] > .5])
  }
  else if (estimand == "ATOS") {
    w[i0] <- 1 / (1 - ps[i0])
    w[-i0] <- 1 / ps[-i0]

    ps.sorted <- sort(c(ps, 1 - ps))
    z <- ps * (1 - ps)
    alpha.opt <- 0
    for (i in seq_len(sum(ps < .5))) {
      if (i == 1L || !check_if_zero(ps.sorted[i] - ps.sorted[i - 1L])) {
        alpha <- ps.sorted[i]
        a <- alpha * (1 - alpha)
        if (2 * a * sum(1 / z[z >= a]) / sum(z >= a) >= 1) {
          alpha.opt <- alpha
          break
        }
      }
    }
    w[!between(ps, c(alpha.opt, 1 - alpha.opt))] <- 0
  }

  names(w) <- names(treat) %or% NULL

  w
}

#Inverse probability of censoring weights: `ps` is the probability of being
#censored, P(C = 1 | X), and `treat` the 0/1 censoring indicator. Units still
#under observation receive 1 / P(C = 0 | X); censored units receive exactly 0.
.get_w_from_ps_internal_cens <- function(ps, treat) {
  w <- rep_with(0, treat)

  i0 <- which(treat == 0)

  w[i0] <- 1 / (1 - ps[i0])

  names(w) <- names(treat) %or% NULL

  w
}

#Vectorized version of `.get_w_from_ps_internal_cens()` over the columns of a
#matrix of censoring probabilities (one column per candidate tuning value). The
#censored rows are filled with 0 directly rather than computed and multiplied by
#an indicator, since `1 - ps` can be 0 for them under a saturated model, and
#`0 / 0` would give `NaN`.
.get_w_from_ps_internal_cens_array <- function(ps, treat) {
  w <- matrix(0, nrow = nrow(ps), ncol = ncol(ps),
              dimnames = dimnames(ps))

  i0 <- which(treat == 0)

  w[i0, ] <- 1 / (1 - ps[i0, , drop = FALSE])

  w
}

.get_w_from_ps_internal_multi <- function(ps, treat, estimand = "ATE", focal = NULL,
                                          subclass = NULL) {

  estimand <- toupper(estimand)
  w <- rep_with(0, treat)

  ps_mat <- ps

  if (is_not_null(subclass)) {
    #Get MMW subclass propensity scores
    arg::arg_count(subclass)
    ps_mat <- .subclass_ps_multi(ps_mat, treat, estimand, focal, subclass)
  }

  for (i in colnames(ps_mat)) {
    w[treat == i] <- 1 / ps_mat[treat == i, i]
  }

  if (estimand == "ATE") {
    # w <- w
  }
  else if (estimand %in% c("ATT", "ATC")) {
    in_f <- which(treat == focal)
    w[in_f] <- 1
    w[-in_f] <- w[-in_f] * ps_mat[-in_f, as.character(focal)]
  }
  else if (estimand == "ATO") {
    w <- w / rowSums(1 / ps_mat) #Li & Li (2019)
  }
  else if (estimand == "ATM") {
    w <- w * do.call("pmin", lapply(seq_col(ps_mat), function(x) ps_mat[, x]), quote = TRUE)
  }
  else if (estimand == "ATOS") {
    #Crump et al. (2009)
    ps.sorted <- sort(c(ps_mat[, 2L], 1 - ps_mat[, 2L]))
    z <- ps_mat[, 2L] * (1 - ps_mat[, 2L])
    alpha.opt <- 0
    for (i in seq_len(sum(ps_mat[, 2L] < .5))) {
      if (i == 1L || !check_if_zero(ps.sorted[i] - ps.sorted[i - 1L])) {
        alpha <- ps.sorted[i]
        a <- alpha * (1 - alpha)
        if (2 * a * sum(1 / z[z >= a]) / sum(z >= a) >= 1) {
          alpha.opt <- alpha
          break
        }
      }
    }
    w[!between(ps_mat[, 2L], c(alpha.opt, 1 - alpha.opt))] <- 0
  }
  else {
    return(numeric(0L))
  }

  names(w) <- rownames(ps_mat) %or% names(treat) %or% NULL

  w
}

.get_w_from_ps_internal_array <- function(ps, treat, estimand = "ATE", focal = NULL,
                                          subclass = NULL) {
  #Batch turn PS into weights; primarily for output of predict.gbm
  # Assumes a (0,1) treatment if binary
  if (length(dim(ps)) <= 1L) {
    ps <- matrix(ps, ncol = 1L)
  }

  eps <- 1e-8

  if (length(dim(ps)) == 2L) {
    #Binary treatment, vector ps

    w <- ps
    w[] <- 0

    if (is_not_null(subclass)) {
      #Get MMW subclass propensity scores
      arg::arg_count(subclass)
      for (p in seq_col(ps)) {
        ps[, p] <- .subclass_ps_bin(ps[, p], treat, estimand, subclass)
      }
    }

    t1 <- which(treat == 1)
    t0 <- which(treat == 0)

    if (estimand == "ATE") {
      ps[t1, ][ps[t1, ] < eps] <- eps
      ps[t0, ][ps[t0, ] > 1 - eps] <- 1 - eps

      w[t1, ] <- 1 / ps[t1, ]
      w[t0, ] <- 1 / (1 - ps[t0, ])
    }
    else if (estimand == "ATT") {
      ps[t0, ][ps[t0, ] > 1 - eps] <- 1 - eps

      w[t1, ] <- 1
      w[t0, ] <- .p2o(ps[t0, ])
    }
    else if (estimand == "ATC") {
      ps[t1, ][ps[t1, ] < eps] <- eps

      w[t1, ] <- .p2o(1 - ps[t1, ])
      w[t0, ] <- 1
    }
    else if (estimand == "ATO") {
      w[t1, ] <- 1 - ps[t1, ]
      w[t0, ] <- ps[t0, ]
    }
    else if (estimand == "ATM") {
      pslt.5 <- ps < .5
      w[t1, ][pslt.5[t1, ]] <- 1
      w[t1, ][!pslt.5[t1, ]] <- .p2o(1 - ps[t1, ][!pslt.5[t1, ]])

      w[t0, ][pslt.5[t0, ]] <- .p2o(ps[t0, ][pslt.5[t0, ]])
      w[t0, ][!pslt.5[t0, ]] <- 1
    }

  }
  else if (length(dim(ps)) == 3L) {
    #Multi-category treatment, matrix PS

    if (is_not_null(subclass)) {
      #Get MMW subclass propensity scores
      arg::arg_count(subclass)
      for (p in seq_len(last(dim(ps)))) {
        ps[, , p] <- .subclass_ps_multi(ps[, , p], treat, estimand, focal, subclass)
      }
    }

    ps <- squish(ps, eps)

    w <- matrix(0.0, ncol = dim(ps)[3L], nrow = dim(ps)[1L])
    t.levs <- unique(treat)

    for (i in t.levs) {
      w[treat == i, ] <- 1 / ps[treat == i, as.character(i), ]
    }

    if (estimand == "ATE") {
      #Do nothing
    }
    else if (estimand %in% c("ATT", "ATC")) {
      not_focal <- which(treat != focal)
      w[-not_focal, ] <- 1
      w[not_focal, ] <- w[not_focal, ] * ps[not_focal, as.character(focal), ]
    }
    else if (estimand == "ATO") {
      w <- w / colSums(aperm(1 / ps, c(2L, 1L, 3L)))
    }
    else if (estimand == "ATM") {
      #As in `.get_w_from_ps_internal_multi()`: the inverse probability weight times
      #the smallest generalized propensity score, which is 1 for a unit whose
      #observed level has the smallest one
      for (p in seq_len(dim(ps)[3L])) {
        w[, p] <- w[, p] * do.call("pmin", lapply(seq_len(dim(ps)[2L]), function(x) ps[, x, p]))
      }
    }

  }
  else {
    arg::err("don't know how to process more than 3 dims (likely a bug)")
  }

  w
}

#Derivative of weights wrt ps for different estimands
.dw_dp_bin <- function(p, treat, estimand = "ATE") {
  estimand <- toupper(estimand)

  dw <- rep_with(0, treat)

  i0 <- which(treat == 0)

  if (estimand == "ATE") {
    dw[i0] <- (1 - p[i0])^(-2)
    dw[-i0] <- -p[-i0]^(-2)
  }
  else if (estimand == "ATT") {
    dw[i0] <- (1 - p[i0])^(-2)
  }
  else if (estimand == "ATC") {
    dw[-i0] <- -p[-i0]^(-2)
  }
  else if (estimand == "ATO") {
    dw[i0] <- 1
    dw[-i0] <- -1
  }
  else if (estimand == "ATM") {
    dw[i0][p[i0] < .5] <- (1 - p[i0][p[i0] < .5])^(-2)
    dw[-i0][p[-i0] > .5] <- -p[-i0][p[-i0] > .5]^(-2)
  }

  dw
}

#Derivative of the IPCW weights wrt the probability of being censored. Since
#w = 1/(1 - p) for the units still under observation and is identically 0 for the
#censored units, this is the same as for the ATT.
.dw_dp_cens <- function(p, treat) {
  .dw_dp_bin(p, treat, estimand = "ATT")
}

#Handle the two degenerate censoring problems, returning the finished output when
#one applies and NULL when there is a model to fit. `C` must already be subset.
#
#These are not merely shortcuts. `binarize()` returns all 1s when its input takes
#a single value, and `.get_treated_level(treat, "ATT", focal = 1)` errors when 1 is
#not among the values present, so an all-uncensored problem must never reach a
#weighting function.
.cens_degenerate_out <- function(C) {
  #No unit was censored: every unit stays in the sample at full weight
  if (!any(C == 1)) {
    return(list(w = rep.int(1, length(C))))
  }

  #Every unit was censored: nothing is left to weight
  if (all(C == 1)) {
    arg::wrn("all units are censored, so all weights will be {.val {0}}")

    return(list(w = rep.int(0, length(C))))
  }

  NULL
}

#Convert the output of a binary weighting function fit with `estimand = "ATT"`
#and `focal = 1` (the censored units) into IPCW output.
#
#The ATT weights are the odds p/(1 - p) for the units still under observation and
#exactly 1 for the censored units, so
#
#  w_IPCW = (1 - C) * (w_ATT + 1) = (1 - C) / (1 - p)
#
#Delegating through the ATT rather than the ATE matters: the ATE weights are 1/p
#for the censored units, which is `Inf` under separation, and 0 * Inf would give
#`NaN` here and in `wfun()`.
#
#`psi_treat`, `hess_treat`, and `dw_dBtreat` need no adjustment. The censoring
#score is the negative of the ATT score, and the Wooldridge correction used in
#`.compute_vcov()` is invariant to that sign flip because the Hessian flips with
#it; and dw/dp is the same for both (see `.dw_dp_cens()`). Only `wfun()` changes.
.att_out_to_cens <- function(out, C) {
  out[["w"]] <- (1 - C) * (out[["w"]] + 1)

  if (is_not_null(out[["Mparts"]])) {
    .wfun <- out[["Mparts"]][["wfun"]]

    out[["Mparts"]][["wfun"]] <- function(Btreat, Xtreat, A) {
      (1 - A) * (.wfun(Btreat, Xtreat, A) + 1)
    }
  }

  out
}

#Derivative of weights wrt ps for different estimands
.dw_dp_multi <- function(p, treat, estimand = "ATE", focal = NULL) {
  estimand <- toupper(estimand)

  dw <- array(0, dim = dim(p), dimnames = dimnames(p))

  pA <- numeric(nrow(p))

  for (k in levels(treat)) {
    pA[treat == k] <- p[treat == k, k]
  }

  if (is_not_null(focal)) {
    pF <- p[, focal]

    for (i in setdiff(levels(treat), focal)) {
      dw[treat == i, focal] <- 1 / pA[treat == i]
      dw[treat == i, i] <- -pF[treat == i] / pA[treat == i]^2
    }
  }
  else if (estimand == "ATE") {
    for (k in levels(treat)) {
      dw[treat == k, k] <- -1 / pA[treat == k]^2
    }
  }
  else if (estimand == "ATO") {
    S <- 1 / rowSums(1 / p)
    for (k in levels(treat)) {
      dw[treat == k, k] <- (S[treat == k] / pA[treat == k]^2) * (S[treat == k] / pA[treat == k] - 1)

      for (j in setdiff(levels(treat), k)) {
        dw[treat == k, j] <- (1 / pA[treat == k]) * (S[treat == k] / p[treat == k, j])^2
      }
    }
  }
  else if (estimand == "ATM") {
    M <- do.call("pmin", as.data.frame(p))

    for (k in levels(treat)) {
      m1 <- p[, k] == M & treat != k
      dw[m1, k] <- 1 / pA[m1]

      m2 <- p[, k] != M & treat == k
      dw[m2, k] <- -M[m2] / pA[m2]^2
    }
  }

  dw
}

neg_ent <- function(w) {
  w <- w[w > 0]
  w <- w / mean_fast(w)
  mean(w * log(w))
}

replace_na_with <- function(covs, with = "median") {
  if (is.na(with) || !anyNA(covs)) {
    return(covs)
  }

  if (is.character(with)) {
    .with <- match.fun(with)
    for (i in colnames(covs)[anyNA_col(covs)]) {
      if (all(is.na(covs[, i]))) covs <- covs[, colnames(covs) != i, drop = FALSE]
      else covs[is.na(covs[, i]), i] <- .with(covs[, i], na.rm = TRUE)
    }
  }
  else {
    covs[is.na(covs)] <- with
  }

  covs
}

#Convert a data frame of covariates supplied to `weightit.fit()` into the model
#matrix `weightit()` would build from a formula naming each of its variables, and
#keep the covariates as they are (with character variables as factors) as
#`reported.covs`, which is passed to the method as `.covs`.
.process_covs_df <- function(covs) {
  if (ncol(covs) == 0L) {
    return(list(model.covs = matrix(numeric(0L), nrow = nrow(covs), ncol = 0L),
                reported.covs = covs))
  }

  get_covs_and_treat_from_formula2(~ ., covs)
}

#The covariates as a data frame for methods that can use them as they appear in
#the model formula (e.g., tree-based methods), with factors kept as factors so
#that a tree can split on subsets of their levels, rather than the model matrix
#`covs`, in which a factor is split into dummies and an interaction is its own
#column. `.covs` holds these; it is supplied by `weightit()` and `weightitMSM()`,
#and by `weightit.fit()` when `covs` is a data frame (see `.process_covs_df()`).
#Without it, the model matrix is used. Character variables become factors,
#unused levels are dropped, and logical variables become numeric. Missing values
#are left in place; see `.add_missing_indicators_df()` for missingness indicators.
.make_covs_df <- function(covs, .covs, subset) {
  X <- {
    if (is_null(.covs)) as.data.frame(covs)
    else as.data.frame(.covs)[subset, , drop = FALSE]
  }

  for (i in seq_col(X)) {
    if (is.character(X[[i]]) || is.factor(X[[i]])) {
      X[[i]] <- droplevels(factor(X[[i]]))
    }
    else if (is.logical(X[[i]])) {
      X[[i]] <- as.numeric(X[[i]])
    }
  }

  X
}

#Missingness indicators for a data frame of covariates: for a numeric covariate
#with missing values, an indicator for being missing is added and the missing
#values are replaced with the median, as `add_missing_indicators()` does for a
#matrix; for a factor, missing values become a category of their own.
.add_missing_indicators_df <- function(X) {
  for (v in names(X)[vapply(X, anyNA, logical(1L))]) {
    x <- X[[v]]

    if (is.factor(x)) {
      x <- factor(x, levels = c(levels(x), "<NA>"))
      x[is.na(x)] <- "<NA>"
    }
    else {
      X[[paste0(v, ":<NA>")]] <- as.numeric(is.na(x))
      x[is.na(x)] <- median(x, na.rm = TRUE)
    }

    X[[v]] <- x
  }

  X
}

add_missing_indicators <- function(covs, replace_with = "median") {
  covs_w_missing <- which(anyNA_col(covs))
  if (is_null(covs_w_missing)) {
    return(covs)
  }

  missing_ind <- apply(covs[, covs_w_missing, drop = FALSE], 2L, function(x) as.numeric(is.na(x)))

  colnames(missing_ind) <- paste0(colnames(missing_ind), ":<NA>")
  covs <- cbind(covs, missing_ind)

  if (is_null(replace_with) || is.na(replace_with)) {
    return(covs)
  }

  replace_na_with(covs, replace_with)
}

verbosely <- function(expr, verbose = TRUE) {
  if (verbose) {
    return(expr)
  }

  invisible(utils::capture.output({
    suppressMessages({
      out <- invisible(expr)
    })
  }))

  out
}

# Evaluates `expr`, which runs the replicates of a bootstrap, and raises each
# distinct warning it produces once afterward (or when it fails), along with the
# number of times it was raised. A warning raised in many replicates, e.g., about
# an infinite coefficient, would otherwise be repeated so often that R reports only
# that there were 50 or more warnings.
with_delayed_warnings <- function(expr) {
  msgs <- character(0L)

  on.exit({
    counts <- table(factor(msgs, levels = unique(msgs)))

    for (m in names(counts)) {
      if (counts[[m]] == 1L) {
        rlang::warn(m)
      }
      else {
        rlang::warn(c(m, i = sprintf("This warning was raised in %s bootstrap replicates.",
                                     counts[[m]])))
      }
    }
  }, add = TRUE)

  withCallingHandlers(expr, warning = function(w) {
    msgs <<- c(msgs, conditionMessage(w))
    tryInvokeRestart("muffleWarning")
  })
}

#Generalized matrix inverse (port of MASS::ginv)
#Moore-Penrose pseudoinverse of a symmetric positive semidefinite matrix (every
#caller supplies a covariance or `crossprod()` matrix), dropping directions whose
#eigenvalues are negligible relative to the largest. The symmetric eigendecomposition
#gives the same result as the SVD for such a matrix at a fraction of the cost.
generalized_inverse <- function(sigma) {
  e <- eigen(sigma, symmetric = TRUE)

  pos <- e$values > max(1e-9 * e$values[1L], 0)

  e$vectors[, pos, drop = FALSE] %*% (e$values[pos]^(-1) * t(e$vectors[, pos, drop = FALSE]))
}

#Compute gradient numerically using centered difference
.gradient <- function(.f, .x, .eps = 1e-8, .parm = NULL, .direction = "center", .method = "fd", ...) {
  .method <- arg::match_arg(.method, c("fd", "richardson"))

  if (.method == "fd") {
    .gradientFD(.f = .f, .x = .x, .eps = .eps, .parm = .parm, .direction = .direction, ...)
  }
  else if (.method == "richardson") {
    .gradientRich(.f = .f, .x = .x, .eps = .eps, .parm = .parm, .direction = .direction, ...)
  }
}

#Finite difference gradient
.gradientFD <- function(.f, .x, .eps = 1e-8, .parm = NULL, .direction = "center", ...) {

  .direction <- arg::match_arg(.direction, c("center", "left", "right"))

  if (is_null(.parm)) {
    .parm <- seq_along(.x)
  }

  .x0 <- .x

  .eps <- squish(abs(.x) * .eps, lo = .eps, hi = Inf)

  if (.direction != "center") {
    .f0 <- .f(.x0, ...)
  }

  for (jj in seq_along(.parm)) {
    j <- .parm[jj]

    if (.direction == "center") {
      .x[j] <- .x0[j] + .eps[j] / 2

      f_new_r <- .f(.x, ...)
    }
    else if (.direction == "left") {
      f_new_r <- .f0
    }
    else if (.direction == "right") {
      .x[j] <- .x0[j] + .eps[j]

      f_new_r <- .f(.x, ...)
    }

    #`jj`, the iteration index, not `j`, the parameter index: the Jacobian has to be
    #allocated on the first pass whatever the first requested parameter is.
    if (jj == 1L) {
      jacob <- matrix(0, nrow = length(f_new_r), ncol = length(.parm),
                      dimnames = list(names(f_new_r), names(.x)[.parm]))
    }

    if (.direction == "center") {
      .x[j] <- .x0[j] - .eps[j] / 2

      f_new_l <- .f(.x, ...)
    }
    else if (.direction == "left") {
      .x[j] <- .x0[j] - .eps[j]

      f_new_l <- .f(.x, ...)
    }
    else if (.direction == "right") {
      f_new_l <- .f0
    }

    jacob[, jj] <- (f_new_r - f_new_l) / .eps[j]

    .x[j] <- .x0[j]
  }

  jacob
}

#Using Richardson extrapolation
.gradientRich <- function(.f, .x, .eps = 1e-8, .parm = NULL, .direction = "center", ...) {

  .direction <- arg::match_arg(.direction, c("center", "left", "right"))

  if (is_null(.parm)) {
    .parm <- seq_along(.x)
  }

  if (.direction != "center") {
    .f0 <- .f(.x, ...)
  }

  d <- 1e-4
  r <- 4
  v <- 2
  a <- NULL
  h <- abs(d * .x) + .eps * (abs(.x) < 1e-5)

  for (k in seq_len(r)) {
    #Full-length, since it is indexed by `i` (a position in `.x`) and added to `.x`
    eps_i <- rep_with(0, .x)

    for (ii in seq_along(.parm)) {
      i <- .parm[ii]

      eps_i[i] <- h[i]

      a_k_ii <- switch(.direction,
                       center = (.f(.x + eps_i, ...) - .f(.x - eps_i, ...)) / (2 * h[i]),
                       right = (.f(.x + 2 * eps_i, ...) - .f0) / (2 * h[i]),
                       left = (.f0 - .f(.x - 2 * eps_i, ...)) / (2 * h[i]))

      if (is_null(a)) {
        #One slice per requested parameter, not per element of `.x`; the third
        #index below is `ii`, which runs over `.parm`.
        a <- array(NA_real_, dim = c(length(a_k_ii), r, length(.parm)))
      }

      a[, k, ii] <- a_k_ii

      eps_i[i] <- 0
    }

    h <- h / v
  }

  for (m in seq_len(r - 1L)) {
    a <- (a[, 1L + seq_len(r - m), , drop = FALSE] * (4^m) - a[, seq_len(r - m), , drop = FALSE]) / (4^m - 1)
  }

  array(a, dim = dim(a)[c(1L, 3L)],
        dimnames = list(names(a_k_ii), names(.x)[.parm]))
}

#Convert probability to odds
.p2o <- function(p) {
  p / (1 - p)
}

#Get psi function (individual contributions to gradient) from glm fit
.get_glm_psi <- function(fit) {
  fam <- fit$family

  if (is_null(fam) || identical(fam, gaussian(), ignore.environment = TRUE)) {
    psi <- function(B, X, y, weights, offset = 0) {
      p <- drop(X %*% B) + offset

      X * (weights * (y - p))
    }
  }
  else if (inherits(fit, "brglmFit") &&
           !identical(fit$type, "ML") &&
           !identical(fit$type, "correction")) {
    br_type <- fit$type

    if (is_null(fit$control[["a"]])) {
      rlang::check_installed("brglm2")
      fit$control[["a"]] <- eval(formals(brglm2::brglmControl)[["a"]])
    }

    br_psi <- function(X, W, d, p, XB, V) {
      DD <- fam$d2mu.deta(XB)
      Wt <- W * d^2 / V #"working weight"

      ## Compute hat values
      XWt <- sqrt(Wt) * X
      qrXWT <- qr(XWt)
      Q <- qr.Q(qrXWT)
      H <- rowSums(Q * Q)

      if (br_type %in% c("AS_mixed", "AS_mean")) {
        AA <- .5 * X * H * DD / d
        return(AA)
      }

      V1 <- fam$d1variance(p)

      if (br_type == "MPL_Jeffreys") {
        return(fit$control[["a"]] * X * H * (2 * DD / d - V1 * d / V))
      }

      #br_type == "AS_median"
      R_matrix <- qr.R(qrXWT)
      info_unscaled <- crossprod(R_matrix)
      inverse_info_unscaled <- chol2inv(R_matrix)

      b_vector <- vapply(seq_col(X), function(j) {
        inverse_info_unscaled_j <- inverse_info_unscaled[j, ]
        vcov_j <- tcrossprod(inverse_info_unscaled_j) / inverse_info_unscaled_j[j]
        hats_j <- rowSums((X %*% vcov_j) * X) * Wt

        inverse_info_unscaled_j %*% colSums(X * (hats_j * (d * V1 / (6 * V) - DD / (2 * d))))
      }, numeric(1L))

      AA <- .5 * X * H * DD / d
      sweep(AA, 2L, info_unscaled %*% b_vector / nrow(X), "+")
    }

    psi <-  function(B, X, y, weights, offset = 0) {
      XB <- drop(X %*% B) + offset
      p <- fam$linkinv(XB)
      d <- fam$mu.eta(XB)
      V <- fam$variance(p)

      .psi <- X * (weights * d * (y - p) / V)

      .psi + br_psi(X, weights, d, p, XB, V)
    }
  }
  else if (identical(fam, binomial(), ignore.environment = TRUE) ||
           identical(fam, quasibinomial(), ignore.environment = TRUE) ||
           identical(fam, poisson(), ignore.environment = TRUE) ||
           identical(fam, quasipoisson(), ignore.environment = TRUE)) {
    psi <- function(B, X, y, weights, offset = 0) {
      XB <- drop(X %*% B) + offset
      p <- fam$linkinv(XB)

      X * (weights * (y - p))
    }
  }
  else {
    psi <- function(B, X, y, weights, offset = 0) {
      XB <- drop(X %*% B) + offset
      p <- fam$linkinv(XB)
      d <- fam$mu.eta(XB)
      V <- fam$variance(p)

      X * (weights * d * (y - p) / V)
    }
  }

  #A bias-reduced fit is fit with its weights scaled (see `.brglmFit()`), whatever
  #its `type`, so the weights its estimating functions are given must be, too
  if (inherits(fit, "brglmFit")) {
    psi_unscaled <- psi

    psi <- function(B, X, y, weights, offset = 0) {
      psi_unscaled(B, X, y, .scale_br_weights(weights), offset)
    }
  }

  psi
}

.make_link <- function(link) {
  link0 <- try(make.link(link), silent = TRUE)

  if (!null_or_error(link0)) {
    return(link0)
  }

  if (!rlang::is_string(link)) {
    arg::err("link function not recognized")
  }

  if (link == "clog") {
    linkfun <- function(mu) -log(1 - mu)
    linkinv <- function(eta) (1 - exp(-eta)) |> squish(-Inf, 1 - .Machine$double.eps)
    mu.eta <- function(eta) exp(-eta) |> squish(.Machine$double.eps, Inf)
    valideta <- function(eta) TRUE
    name <- "clog"
  }
  else if (link == "loglog") {
    linkfun <- function(mu) -log(-log(mu))
    linkinv <- function(eta) exp(-exp(-eta)) |> squish(.Machine$double.eps, Inf)
    mu.eta <- function(eta) {
      #Bounded below as well as above; at `eta = -Inf` the unbounded expression
      #would be `exp(Inf - Inf)`, i.e., `NaN`
      eta <- squish(eta, -700, 700)
      exp(-eta - exp(-eta)) |> squish(.Machine$double.eps, Inf)
    }
    valideta <- function(eta) TRUE
    name <- "loglog"
  }
  else if (link == "softplus") {
    a <- 10
    linkfun <- function(mu) s_log(mu, a)
    linkinv <- function(eta) s_exp(eta, a)
    mu.eta <- function(eta) plogis(a * eta)
    valideta <- function(eta) TRUE
    name <- "softplus"
  }
  else {
    arg::err("link function not recognized")
  }

  out <- list(linkfun = linkfun,
              linkinv = linkinv,
              mu.eta = mu.eta,
              valideta = valideta,
              name = name)
  class(out) <- "link-glm"
  out
}

#Second derivative of the inverse link function, d2G(eta)/deta2. Needed for the
#bias-reducing adjustment in cumulative link models, which depends on the
#curvature of the inverse link (Kosmidis, 2014). `link` can be a string or a
#"link-glm" object; links not recognized by name are differentiated numerically.
.make_d2mu.deta <- function(link) {
  if (rlang::is_string(link)) {
    name <- link
    link <- .make_link(link)
  }
  else {
    name <- link[["name"]] %or% link[["link"]] %or% ""
  }

  #Linear predictors are bounded to keep intermediate quantities finite; beyond
  #these bounds the second derivative is 0 to machine precision for all links
  b <- function(eta) squish(eta, -700, 700)

  switch(name,
         logit = function(eta) {
           p <- plogis(eta)
           p * (1 - p) * (1 - 2 * p)
         },
         probit = function(eta) {
           eta <- b(eta)
           -eta * dnorm(eta)
         },
         cloglog = function(eta) {
           eta <- b(eta)
           #exp(-e) * e written as exp(-e + eta) to avoid overflow times underflow
           (1 - exp(eta)) * exp(eta - exp(eta))
         },
         loglog = function(eta) {
           eta <- b(eta)
           (exp(-eta) - 1) * exp(-eta - exp(-eta))
         },
         cauchit = function(eta) {
           eta <- b(eta)
           -2 * eta / (pi * (1 + eta^2)^2)
         },
         identity = function(eta) rep_with(0, eta),
         log = function(eta) exp(eta),
         {
           .mu.eta <- link[["mu.eta"]]

           if (!is.function(.mu.eta)) {
             arg::err("the supplied link must have a {.field mu.eta} component")
           }

           function(eta) {
             eta <- b(eta)
             eps <- squish(1e-6 * abs(eta), lo = 1e-6, hi = Inf)

             (.mu.eta(eta + eps) - .mu.eta(eta - eps)) / (2 * eps)
           }
         })
}

.get_glm_starting_values <- function(X, Y, w, family, offset = NULL) {

  if (is_null(w)) {
    w <- rep_with(1, Y)
  }

  if (is_null(offset)) {
    offset <- rep_with(0, Y)
  }

  mustart <- .25 + .5 * Y

  suppressWarnings({
    fit <- try(glm.fit(X, Y, weights = w, offset = offset, family = family,
                       mustart = mustart, control = list(maxit = 1e4L)),
               silent = TRUE)
  })

  if (!null_or_error(fit) && isTRUE(fit$converged)) {
    return(fit$coefficients)
  }

  coef_start <- c(family$linkfun(w.m(Y, w)), rep.int(0, ncol(X) - 1L))

  suppressWarnings({
    fit <- try(glm.fit(X, Y, weights = w, offset = offset, family = family,
                       start = coef_start, control = list(maxit = 1e4L)),
               silent = TRUE)
  })

  if (null_or_error(fit) || !isTRUE(fit$converged)) {
    return(coef_start)
  }

  fit$coefficients
}

came_from_weightit <- function(obj) {
  cl <- getCall(obj)

  if (is_null(cl) || !is.call(cl)) {
    return(FALSE)
  }

  env <- obj[["env"]] %or% globalenv()

  fn <- try(eval(cl[[1L]], envir = env), silent = TRUE)

  if (!is.function(fn)) {
    return(FALSE)
  }

  identical(fn, weightit, ignore.environment = TRUE) ||
    identical(fn, weightitMSM, ignore.environment = TRUE)
}

s_exp <- function(x, a = 10) {
  log1p(exp(a * x)) / a
}

s_log <- function(x, a = 10) {
  z <- numeric(length(x))
  .i <- x < log(2) / a
  z[.i] <- log(expm1(a * x[.i])) / a
  z[!.i] <- x[!.i] + log(-expm1(-a * x[!.i])) / a
  z
}
