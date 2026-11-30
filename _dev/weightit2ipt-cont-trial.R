# The trial implementation of `method = "ipt"` for continuous treatments (Lee, Ma, &
# De Luna, 2025), removed from R/weightit2ipt.R on 2026-11-30. See
# _dev/ipt-continuous-notes.md for the design and the simulation results. To restore,
# paste these over the error stub in R/weightit2ipt.R and add "continuous" to
# `.weightit_methods$ipt$treat_type` in R/weightit_methods.R.

#Covariate balancing for continuous treatments (Lee, Ma, & De Luna, 2025, Sec. 3).
#The conditional density of the treatment is a normal linear model whose parameters
#are chosen so that, at each evaluation point `a`, the kernel-localized weighted
#covariate sums match the full-sample ones:
#  sum_i SW_i {K_l(A_i - a) w_i - f(a)} C_i = 0,
#with `w_i = f(A_i) / pi(A_i | X_i)` and `f()` the kernel estimate of the marginal
#density of the treatment with the same bandwidth `l`. Dividing by `f(a)`, this is
#the paper's balance condition (their eq. 8), except that the density is evaluated
#at `A_i` rather than at `a` inside the kernel window, which changes it by O(l^2).
#Doing so means the balance targeted is that of the weights actually returned, and
#that the conditional density is evaluated only at the observed treatment values
#rather than at every (unit, evaluation point) pair. The conditions are
#overidentified, so, as in the paper (their eq. 9), the sum of their squares over
#the evaluation points, each weighted by `1/f(a)`, is minimized.
weightit2ipt.cont <- function(covs, treat, s.weights, subset, missing, verbose, ...) {

  covs <- covs[subset, , drop = FALSE]
  treat <- as.numeric(treat[subset])
  s.weights <- s.weights[subset]

  missing <- .process_missing2(missing, covs)

  if (missing == "ind") {
    covs <- add_missing_indicators(covs)
  }

  if (ncol(covs) == 0L) {
    return(list(w = rep_with(1, treat)))
  }

  covs <- covs |>
    .apply_moments_int_quantile(moments = ...get("moments"),
                                int = ...get("int")) |>
    .make_covs_full_rank()

  n <- length(treat)

  s.weights <- s.weights / mean_fast(s.weights)

  #The weights are invariant to the scale of the treatment, since both densities in
  #them scale by the same factor
  treat_sd <- sqrt(col.w.v(matrix(treat), s.weights))
  treat <- scale_w(treat, s.weights)

  for (i in seq_col(covs)) {
    covs[, i] <- scale_w(covs[, i], s.weights)
  }

  C <- cbind(`(Intercept)` = 1, scale(svd(covs)$u))

  bw <- ...get("bw")

  if (is_null(bw)) {
    #Undersmoothed relative to a density estimate, as required by the paper's
    #condition C2 (n * l^4 -> 0)
    iqr <- diff(w.quantile(treat, c(.25, .75), s.weights))
    bw <- .9 * min(1, iqr / 1.34) * n^(-1 / 3)
  }
  else {
    arg::arg_number(bw)
    arg::arg_gt(bw, 0)

    bw <- bw / treat_sd
  }

  n.grid <- ...get("n.grid", 1000L)
  arg::arg_count(n.grid)

  #Evaluation points: the observed treatment values, as in the paper, or with many
  #units, a grid of quantiles of the treatment, each standing for the same share of
  #the sample
  if (n <= n.grid) {
    a_eval <- treat
    v <- s.weights
  }
  else {
    a_eval <- w.quantile(treat, (seq_len(n.grid) - .5) / n.grid, s.weights)
    v <- rep.int(1, n.grid)
  }

  #`K[j, i]` is the kernel weight of unit `i` at evaluation point `j`
  K <- dnorm(outer(a_eval, treat, "-") / bw) / bw

  f_eval <- drop(K %*% s.weights) / n

  f_treat <- {
    if (n <= n.grid) f_eval
    else .gauss_kde(treat, treat, bw, s.weights)
  }

  log_f_treat <- log(f_treat)

  v <- v / mean_fast(v) / f_eval / length(v)

  C_bar <- colSums(s.weights * C) / n

  squish_tol <- 50

  get_w <- function(B) {
    s2 <- exp(B[1L])
    mu <- drop(C %*% B[-1L])

    log_dens <- squish(dnorm(treat, mu, sqrt(s2), log = TRUE),
                       lo = -squish_tol, hi = Inf)

    exp(log_f_treat - log_dens)
  }

  get_M <- function(w) {
    (K %*% (s.weights * w * C)) / n - tcrossprod(f_eval, C_bar)
  }

  obj <- function(B) {
    M <- get_M(get_w(B))

    sum(v * rowSums(M^2))
  }

  grad <- function(B) {
    s2 <- exp(B[1L])
    r <- treat - drop(C %*% B[-1L])

    w <- get_w(B)
    M <- get_M(w)

    #d log(pi_i) / dB
    dlogpi <- cbind(r^2 / (2 * s2) - .5,
                    C * (r / s2))

    #Contribution of each unit's weight to the gradient
    c_i <- rowSums(C * crossprod(K, v * M))

    -2 * colSums((s.weights * w * c_i / n) * dlogpi)
  }

  init.fit <- lm.wfit(C, treat, w = s.weights)
  par_init <- c(`log(s_r^2)` = log(w.m(init.fit$residuals^2, s.weights)),
                init.fit$coefficients)

  reltol <- ...get("reltol", 1e-10)
  arg::arg_number(reltol)

  maxit <- ...get("maxit", 1e4L)
  arg::arg_count(maxit)

  out <- optim(par = par_init,
               fn = obj,
               gr = grad,
               method = "BFGS",
               control = list(maxit = maxit,
                              reltol = reltol,
                              trace = as.integer(verbose)))

  if (!isTRUE(all.equal(out$convergence, 0))) {
    arg::wrn("the optimization failed to converge; try again with a higher value of {.arg maxit}")
  }

  out$bw <- bw * treat_sd
  out$par_init <- par_init

  list(w = get_w(out$par), fit.obj = out,
       Mparts = NULL)
}

#Gaussian kernel density estimate of `x` (with weights `w`) evaluated at `at`, in
#chunks to bound memory
.gauss_kde <- function(at, x, bw, w = NULL, chunk = 1e6) {
  if (is_null(w)) {
    w <- rep.int(1, length(x))
  }

  w <- w / sum(w)

  rows_per_chunk <- max(1L, floor(chunk / length(x)))
  ind <- split(seq_along(at), ceiling(seq_along(at) / rows_per_chunk))

  out <- numeric(length(at))

  for (i in ind) {
    out[i] <- drop(dnorm(outer(at[i], x, "-") / bw) %*% w) / bw
  }

  out
}
