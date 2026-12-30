# Simulation: binary-treatment analogue of _dev/hsic-cont-sim.R, comparing CFD
# balancing with the Gaussian, Matern, and Laplace kernels against energy
# balancing (ATE). The question (see _dev/hsic-cont-notes.md): is the Gaussian
# kernel competitive with the energy kernel when the treatment is binary, so
# that its poor showing for continuous treatments is specific to the HSIC
# objective, or does it do as badly here?
#
# Same covariates (n = 500, 6 standard normal) and the same confounding
# functions as the continuous designs, entering a logistic propensity score:
#   linear:  f = X b
#   nonlin:  f = x1 + x2^2/2 - 1/2 + sin(2 x3) + x4 x5 / 2
#   freq:    f = sin(3 x1) + sin(3 x2) + x3 / 2
#   bump:    f = 3 exp{-2 (x1^2 + x2^2)} - 3/5 + x3 / 2
# Outcome: Y = T + T x1 / 2 + g(x) + u, with g the covariate part of the
# continuous designs' outcome (2 h(x) + x3 + x6 for freq and bump), so the ATE
# is 1. The estimate is the weighted
# difference in means.
#
# Run with:
#   script -q /dev/null Rscript _dev/cfd-binary-sim.R < /dev/null

root <- "/Users/NoahGreifer/Dropbox/Research/R/WeightIt"
SK <- "/Users/NoahGreifer/.config/agents/skills/live-progress/assets"

source(file.path(SK, "progress.R"))

n_rep <- as.integer(Sys.getenv("CFD_NREP", "200"))
n <- 500L
p <- 6L
out <- file.path(root, "_dev", Sys.getenv("CFD_OUT", "cfd-binary-sim.rds"))
ckpt <- file.path(root, "_dev", "hsic-cont-sim-parts",
                  sub("\\.rds$", "", basename(out)))
dir.create(dirname(ckpt), showWarnings = FALSE)

methods <- list(
  unweighted = NULL,
  energy = list(method = "energy"),
  cfd_energy = list(method = "cfd", kernel = "energy"),
  cfd_gaussian = list(method = "cfd", kernel = "gaussian"),
  cfd_matern = list(method = "cfd", kernel = "matern"),
  cfd_laplace = list(method = "cfd", kernel = "laplace")
)

grid <- expand.grid(rep = seq_len(n_rep),
                    dgp = c("linear", "nonlin", "freq", "bump"),
                    stringsAsFactors = FALSE)

# Squared MMD between the weighted treated and weighted control samples
mmd2 <- function(K, w, t) {
  d <- ifelse(t == 1, w / sum(w[t == 1]), -w / sum(w[t == 0]))
  drop(d %*% K %*% d)
}

one_unit <- function(k) {
  if (!isTRUE(getOption("cfd_sim_loaded"))) {
    suppressMessages(pkgload::load_all(root, quiet = TRUE, export_all = TRUE,
                                       attach = TRUE))
    options(cfd_sim_loaded = TRUE)
  }

  dgp <- grid$dgp[k]

  X <- matrix(rnorm(n * p), n)
  colnames(X) <- paste0("x", seq_len(p))

  h <- switch(dgp,
              freq = sin(3 * X[, 1]) + sin(3 * X[, 2]),
              bump = 3 * exp(-2 * (X[, 1]^2 + X[, 2]^2)),
              NULL)

  f <- switch(dgp,
              linear = drop(X %*% c(.6, .5, .4, .3, .2, .1)),
              nonlin = X[, 1] + X[, 2]^2 / 2 - 1 / 2 + sin(2 * X[, 3]) +
                X[, 4] * X[, 5] / 2,
              freq = h + X[, 3] / 2,
              bump = h - 3 / 5 + X[, 3] / 2)

  t <- rbinom(n, 1, plogis(f))

  g <- {
    if (is.null(h)) X[, 1] + X[, 2]^2 / 2 + sin(2 * X[, 3]) +
      X[, 4] * X[, 5] / 2 + X[, 6]
    else 2 * h + X[, 3] + X[, 6]
  }

  Y <- t + t * X[, 1] / 2 + g + rnorm(n)

  Xs <- scale(X)
  D <- as.matrix(dist(Xs))
  KG <- exp(-D^2 / median(D[lower.tri(D)])^2)

  F <- {
    if (is.null(h)) cbind(X, X^2, sin(2 * X[, 3]), X[, 4] * X[, 5])
    else if (dgp == "freq") cbind(X, X^2, sin(3 * X[, 1]), sin(3 * X[, 2]))
    else cbind(X, X^2, h)
  }

  smd_max <- function(Z, w) {
    sds <- sqrt((apply(Z[t == 1, , drop = FALSE], 2, var) +
                   apply(Z[t == 0, , drop = FALSE], 2, var)) / 2)
    m1 <- colSums(Z[t == 1, , drop = FALSE] * w[t == 1]) / sum(w[t == 1])
    m0 <- colSums(Z[t == 0, , drop = FALSE] * w[t == 0]) / sum(w[t == 0])
    max(abs(m1 - m0) / sds)
  }

  ess_g <- function(w) sum(w)^2 / sum(w^2)

  res <- lapply(names(methods), function(m) {
    t0 <- proc.time()[["elapsed"]]
    status <- "solved"

    w <- {
      if (is.null(methods[[m]])) rep.int(1, n)
      else {
        W <- do.call(weightit, c(list(t ~ ., data = data.frame(t, X),
                                      estimand = "ATE"), methods[[m]]))
        status <- W$obj$info$status %||% "solved"
        W$weights
      }
    }

    est <- sum((w * Y)[t == 1]) / sum(w[t == 1]) -
      sum((w * Y)[t == 0]) / sum(w[t == 0])

    data.frame(dgp = dgp, rep = grid$rep[k], method = m, status = status,
               secs = proc.time()[["elapsed"]] - t0,
               ess1 = ess_g(w[t == 1]), ess0 = ess_g(w[t == 0]),
               zero_w = mean(w < 1e-6 * mean(w)),
               smd_X = smd_max(X, w), smd_F = smd_max(F, w),
               smd_g = smd_max(cbind(g), w),
               ed = mmd2(-D, w, t), mmd_g = mmd2(KG, w, t),
               est = est)
  })

  do.call(rbind, res)
}

set.seed(20261231)

pr <- prog_init(total = nrow(grid), title = "Binary CFD kernels vs energy",
                unit = "replicate", kind = "simulation")
on.exit(prog_end(pr, "failed"), add = TRUE)

res <- prog_parallel(pr, seq_len(nrow(grid)), one_unit,
                     label = function(k) paste(grid$dgp[k], grid$rep[k]),
                     checkpoint = ckpt,
                     packages = c("osqp", "pkgload"),
                     # A count fixed before chained runs are queued; see the
                     # live-progress skill on chained runs
                     workers = {
                       if (nzchar(Sys.getenv("PROGRESS_WORKERS")))
                         as.integer(Sys.getenv("PROGRESS_WORKERS"))
                     })

on.exit()
prog_end(pr, "done")

res <- do.call(rbind, res)
saveRDS(list(res = res, complete = TRUE, n = n, n_rep = n_rep), out)
