# Prototype: just-identified CBPS for a continuous treatment with a Gaussian
# location-scale model, with marginal balance. See _dev/cbps-ls-notes.md.
#
# The treatment model is A | X ~ N(mu(x), sigma^2(x)) with mu(x) = x*'b and
# log sigma^2(x) = x*'d, x* = (1, x). The weights are
#   w = phi(A; m, s2) / phi(A; mu(x), sigma^2(x)),
# with m and s2 the sample mean and variance of A. Each coefficient is paired with
# one condition, so the system is just identified:
#   b (p + 1):      sum w (A - m) x* = 0         mean of A kept; A decorrelated from X
#   d_0 (1):        sum w {(A - m)^2 - s2} = 0   variance of A kept
#   d_1:p (p):      pair = "marginal":     sum w (x - xbar) = 0
#                   pair = "association":  sum w x {(A - m)^2 / s2 - 1} = 0
#                   (Yiu & Su, 2018, eq. 10: no association between X and the
#                   variance of A)
# `variance = "constant"` drops d_1:p, which gives Yiu & Su's eq. (9), i.e., the
# Fong et al. (2018) conditions with the residual variance paired with the
# weighted marginal variance of A.
#
# The weights are invariant to affine transformations of A and of the covariates,
# so both are standardized first and the standardizing constants treated as fixed.
# m, s2, and xbar are estimated with their own (exactly identified) estimating
# equations, which are stacked with the balance conditions in `Mparts` so that
# glm_weightit() accounts for them.

cbps_ls <- function(formula, data, variance = c("ls", "constant"),
                    pair = c("marginal", "association"),
                    reltol = 1e-10, squish_tol = 50) {
  variance <- match.arg(variance)
  pair <- match.arg(pair)

  mf <- model.frame(formula, data)
  A <- model.response(mf)
  X <- model.matrix(formula, mf)[, -1L, drop = FALSE]

  A <- (A - mean(A)) / sd(A)
  X <- scale(X)
  attributes(X)[c("scaled:center", "scaled:scale")] <- NULL

  n <- length(A)
  p <- ncol(X)
  Xs <- cbind(1, X)

  k_d <- if (variance == "ls") p + 1L else 1L

  # Parameter vector: m, s2, xbar (p), b (p + 1), d (k_d)
  ind_m <- 1L
  ind_s2 <- 2L
  ind_xbar <- 2L + seq_len(p)
  ind_b <- 2L + p + seq_len(p + 1L)
  ind_d <- 2L + p + p + 1L + seq_len(k_d)

  get_w <- function(B, X, A) {
    m <- B[ind_m]
    s2 <- B[ind_s2]
    Xs <- cbind(1, X)
    mu <- drop(Xs %*% B[ind_b])
    log_s2 <- {
      if (variance == "ls") drop(Xs %*% B[ind_d])
      else rep(B[ind_d], length(A))
    }

    log_num <- dnorm(A, m, sqrt(s2), log = TRUE)
    log_den <- pmax(dnorm(A, mu, sqrt(exp(log_s2)), log = TRUE), -squish_tol)

    exp(log_num - log_den)
  }

  # Balance conditions only (the parameters being solved for are b and d)
  psi_bal <- function(B, X, A, SW, w = get_w(B, X, A)) {
    m <- B[ind_m]
    s2 <- B[ind_s2]
    xbar <- B[ind_xbar]
    Xs <- cbind(1, X)

    out <- cbind(SW * w * (A - m) * Xs,
                 SW * w * ((A - m)^2 - s2))

    if (variance == "ls") {
      out <- cbind(out, {
        if (pair == "marginal") SW * w * sweep(X, 2L, xbar)
        else SW * w * X * ((A - m)^2 / s2 - 1)
      })
    }

    out
  }

  # Full stacked system, including the estimating equations for m, s2, and xbar
  psi_treat <- function(Btreat, Xtreat, A, SW) {
    m <- Btreat[ind_m]
    s2 <- Btreat[ind_s2]
    xbar <- Btreat[ind_xbar]

    cbind(SW * (A - m),
          SW * ((A - m)^2 - s2),
          SW * sweep(Xtreat, 2L, xbar),
          psi_bal(Btreat, Xtreat, A, SW))
  }

  SW <- rep(1, n)

  nuis <- c(mean(A), mean((A - mean(A))^2), colMeans(X))

  # Starting values: OLS for the mean; for the log variance, a regression of the
  # log squared residuals (with its bias for a chi-square(1) corrected)
  fit0 <- lm.fit(Xs, A)
  b0 <- fit0$coefficients
  d0 <- {
    if (variance == "ls") {
      dd <- lm.fit(Xs, log(fit0$residuals^2 + 1e-8))$coefficients
      dd[1L] <- dd[1L] + 1.27
      dd
    }
    else log(mean(fit0$residuals^2))
  }

  f_root <- function(par) {
    colMeans(psi_bal(c(nuis, par), X, A, SW))
  }

  obj <- function(par) {
    sum(f_root(par)^2)
  }

  start <- c(b0, d0)

  # Newton steps with a double-dogleg trust region (nleqslv). BFGS on the squared
  # norm stalls around 1e-5 near a root, so it is only used to move the starting
  # point when Newton fails from the first start.
  newton <- function(s) {
    r <- try(nleqslv::nleqslv(s, f_root, method = "Newton", global = "dbldog",
                              control = list(maxit = 500, ftol = 1e-12,
                                             xtol = 1e-14)),
             silent = TRUE)

    if (inherits(r, "try-error") || !all(is.finite(r$x))) s
    else r$x
  }

  cond <- function(par) max(abs(f_root(par)))

  par <- newton(start)

  if (cond(par) > 1e-8) {
    bfgs <- optim(start, obj, method = "BFGS",
                  control = list(maxit = 1e4, reltol = reltol))$par
    cands <- list(par, bfgs, newton(bfgs))
    par <- cands[[which.min(vapply(cands, cond, numeric(1L)))]]
  }

  Btreat <- c(nuis, par)
  w <- get_w(Btreat, X, A)
  max_cond <- max(abs(f_root(par)))

  list(weights = w,
       solved = max_cond < 1e-6,
       max_cond = max_cond,
       par = par,
       start = start,
       # The Jacobian of this system is not symmetric, so M-estimation needs a
       # version of WeightIt after the fix to `glm_weightit()` (2026-11-30); the
       # simulation in _dev/cbps-ls-sim.R ran before it, with the transposed
       # Jacobian supplied as `hess_treat` to work around the bug
       Mparts = list(psi_treat = psi_treat,
                     wfun = function(Btreat, Xtreat, A) get_w(Btreat, Xtreat, A),
                     Xtreat = X,
                     A = A,
                     btreat = Btreat))
}

# Wrap the prototype's weights in a `weightit` object so glm_weightit() can use
# them with M-estimation. Any continuous weightit fit supplies the object's
# structure; its weights and M-estimation parts are replaced.
as_weightit_cbps_ls <- function(fit, formula, data) {
  W <- weightit(formula, data = data, method = "glm")
  W$weights <- fit$weights
  attr(W, "Mparts") <- fit$Mparts
  W
}
