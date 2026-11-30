# Trial of `method = "ipt"` for continuous treatments, implementing the balancing
# estimator of Lee, Ma, and De Luna (2025, Sec. 3); see _dev/ipt-continuous-notes.md.
#
# Methods compared, all with a normal linear model for the conditional density of
# the treatment:
#   glm        maximum likelihood (method = "glm")
#   cbps       just-identified CBPS (method = "cbps")
#   ipt        the package implementation, default bandwidth
#   ipt_bw2    the same with twice the default bandwidth
#   paper      the paper's objective (their eq. 9) taken literally, with the GPS
#              evaluated at (A_j, X_i) for every pair, then the same stabilized
#              weights as `ipt`
#
# Designs (four or five covariates, outcome at each fixed treatment value linear in
# the covariates, so the balancing estimators are consistent by the paper's
# Theorem 3 whether or not the treatment model is right):
#   normal  treatment model correct
#   hetero  treatment variance depends on X1, so the homoskedastic model is wrong
#   beta    the paper's own design (A/20 is beta, the Kennedy et al. 2017 setup,
#           with their linear outcome m2), so the normal model is wrong
#
# The dose-response function is estimated with a weighted regression of Y on a
# natural spline of A (4 df) and compared to the truth on a grid between the 10th
# and 90th percentiles of A, as in the paper. Reported: integrated absolute bias
# and RMSE (x 100), ESS, the largest absolute weighted treatment-covariate
# correlation, and the residual variance parameter relative to the MLE.
#
# Run from the package root with the development version installed in the
# library given by WEIGHTIT_LIB:
#   WEIGHTIT_LIB=<lib> Rscript _dev/ipt-continuous-sim.R
# Results: _dev/ipt-continuous-sim.rds (checkpointed while running).

source("~/.claude/skills/live-progress/assets/progress.R")

lib <- Sys.getenv("WEIGHTIT_LIB")
reps <- as.integer(Sys.getenv("SIM_REPS", "200"))
workers <- Sys.getenv("SIM_WORKERS", "")
workers <- if (nzchar(workers)) as.integer(workers) else NULL
out_file <- Sys.getenv("SIM_OUT", "_dev/ipt-continuous-sim.rds")

set.seed(20261130)

designs <- c("normal", "hetero", "beta")
ns <- c(500L, 1000L)

gen_data <- function(design, n) {
  if (design %in% c("normal", "hetero")) {
    X <- matrix(rnorm(n * 4L), n, dimnames = list(NULL, paste0("X", 1:4)))
    mu <- drop(1 + X %*% c(.6, -.4, .3, .5))

    s <- {
      if (design == "normal") 1
      else exp(.5 * X[, 1L])
    }

    A <- mu + s * rnorm(n)
    Y <- drop(1 + A - .1 * A^2 + X %*% c(1, .5, -.5, .3) + .3 * A * X[, 1L]) + rnorm(n)
  }
  else {
    X <- matrix(rnorm(n * 4L), n, dimnames = list(NULL, paste0("X", 2:5)))
    lambda <- plogis(drop(-.8 + X %*% c(.1, .1, -.1, .2)))
    A <- 20 * rbeta(n, 15 * lambda, 15 * (1 - lambda))
    mu <- drop(1 + X %*% c(.2, .2, .3, -.1) + A * (.1 + X %*% c(-.1, 0, .1, 0)) - .13^3 * A^3)
    Y <- (mu + 15) / 20 + rnorm(n, 0, .4)
  }

  data.frame(A, Y, X)
}

truth <- function(design, a) {
  if (design %in% c("normal", "hetero")) 1 + a - .1 * a^2
  else (16 + .1 * a - .13^3 * a^3) / 20
}

#Grid on which the dose-response function is compared to the truth
a_grids <- lapply(setNames(designs, designs), function(d) {
  A <- gen_data(d, 1e5)$A
  seq(quantile(A, .1), quantile(A, .9), length.out = 25)
})

#The paper's objective (their eq. 9) for a normal linear treatment model, with
#the GPS evaluated at (A_j, X_i) for every pair of units. `C` is the intercept and
#the standardized covariates, `A` the standardized treatment.
fit_paper <- function(C, A, bw, start) {
  n <- length(A)
  K <- dnorm(outer(A, A, "-") / bw) / bw #K[j, i] = K_l(A_i - A_j)
  g <- rowSums(K) / n

  get_parts <- function(B) {
    s2 <- exp(B[1L])
    mu <- drop(C %*% B[-1L])
    E <- outer(A, mu, "-") #E[j, i] = A_j - mu_i
    R <- K / (dnorm(E / sqrt(s2)) / sqrt(s2)) #K_l(A_i - A_j) / pi(A_j, X_i)
    M <- (R - 1) %*% C / n
    list(s2 = s2, E = E, R = R, M = M)
  }

  obj <- function(B) {
    p <- get_parts(B)
    sum(g * rowSums(p$M^2))
  }

  grad <- function(B) {
    p <- get_parts(B)
    S <- g * p$R * tcrossprod(p$M, C)
    c(-2 / n * sum(S * (p$E^2 / (2 * p$s2) - .5)),
      -2 / n * drop(crossprod(C, colSums(S * p$E))) / p$s2)
  }

  optim(start, obj, grad, method = "BFGS",
        control = list(maxit = 1e4, reltol = 1e-10))
}

#Fit the paper's objective using the same preprocessing as the package and the
#same stabilized weights
weights_paper <- function(d, bw) {
  n <- nrow(d)
  covs <- as.matrix(d[startsWith(names(d), "X")])
  A <- (d$A - mean(d$A)) / sd(d$A)
  C <- cbind(1, scale(svd(scale(covs))$u))
  init <- lm.fit(C, A)
  start <- c(log(mean(init$residuals^2)), init$coefficients)

  if (is.null(bw)) {
    iqr <- diff(quantile(A, c(.25, .75), names = FALSE))
    bw <- .9 * min(1, iqr / 1.34) * n^(-1 / 3)
  }

  out <- fit_paper(C, A, bw, start)

  s2 <- exp(out$par[1L])
  mu <- drop(C %*% out$par[-1L])
  f <- rowSums(dnorm(outer(A, A, "-") / bw) / bw) / n

  list(w = f / (dnorm(A, mu, sqrt(s2))),
       s2_ratio = s2 / exp(start[1L]),
       convergence = out$convergence)
}

one_unit <- function(i) {
  suppressPackageStartupMessages(library(WeightIt, lib.loc = lib))

  cell <- cells[i, ]
  d <- gen_data(cell$design, cell$n)
  f <- reformulate(grep("^X", names(d), value = TRUE), "A")

  #Extreme-weight and unmet-balance warnings are expected in some designs
  suppressWarnings({
    fits <- list(
      glm = weightit(f, data = d, method = "glm"),
      cbps = weightit(f, data = d, method = "cbps"),
      ipt = weightit(f, data = d, method = "ipt", include.obj = TRUE)
    )

    fits$ipt_bw2 <- weightit(f, data = d, method = "ipt", include.obj = TRUE,
                             bw = 2 * fits$ipt$obj$bw)
  })

  w <- lapply(fits, `[[`, "weights")

  paper <- weights_paper(d, NULL)
  w$paper <- paper$w

  mle_s2 <- exp(fits$ipt$obj$par_init[[1L]])

  s2_ratio <- c(glm = 1, cbps = NA,
                ipt = exp(fits$ipt$obj$par[[1L]]) / mle_s2,
                ipt_bw2 = exp(fits$ipt_bw2$obj$par[[1L]]) / mle_s2,
                paper = unname(paper$s2_ratio))

  converged <- c(glm = TRUE, cbps = TRUE,
                 ipt = fits$ipt$obj$convergence == 0,
                 ipt_bw2 = fits$ipt_bw2$obj$convergence == 0,
                 paper = paper$convergence == 0)

  covs <- as.matrix(d[startsWith(names(d), "X")])
  a_grid <- a_grids[[cell$design]]

  do.call(rbind, lapply(names(w), function(m) {
    wm <- w[[m]]
    fit <- lm(Y ~ splines::ns(A, df = 4), data = d, weights = wm)
    est <- predict(fit, newdata = data.frame(A = a_grid))

    max_cor <- max(abs(cov.wt(cbind(d$A, covs), wt = wm / sum(wm), cor = TRUE)$cor[1L, -1L]))

    data.frame(design = cell$design, n = cell$n, rep = cell$rep, method = m,
               ess = sum(wm)^2 / sum(wm^2),
               max_cor = max_cor,
               s2_ratio = s2_ratio[[m]],
               converged = converged[[m]],
               err = I(list(est - truth(cell$design, a_grid))))
  }))
}

cells <- expand.grid(rep = seq_len(reps), n = ns, design = designs,
                     stringsAsFactors = FALSE)

pr <- prog_init(total = nrow(cells), title = "ipt continuous: trial",
                unit = "replicate", kind = "simulation")
on.exit(prog_end(pr, "failed"), add = TRUE)

res <- prog_parallel(pr, seq_len(nrow(cells)), one_unit, workers = workers,
                     label = function(i) paste(cells$design[i], cells$n[i], cells$rep[i]),
                     checkpoint = sub("\\.rds$", "-parts/sim", out_file))

on.exit()
prog_end(pr, "done")

res <- do.call(rbind, res)
saveRDS(list(res = res, a_grids = a_grids, complete = TRUE), out_file)

#Summaries
summ <- do.call(rbind, lapply(split(res, ~ design + n + method, drop = TRUE), function(r) {
  E <- do.call(rbind, r$err)
  data.frame(design = r$design[1L], n = r$n[1L], method = r$method[1L],
             bias = 100 * mean(abs(colMeans(E))),
             rmse = 100 * mean(sqrt(colMeans(E^2))),
             ess = mean(r$ess),
             max_cor = mean(r$max_cor),
             s2_ratio = mean(r$s2_ratio),
             conv = mean(r$converged))
}))

print(summ[order(summ$design, summ$n, summ$method), ], digits = 3, row.names = FALSE)
