# Simulation: HSIC-based CFD weights for a continuous treatment vs. DCOWs.
# See _dev/hsic-cont-notes.md and the prototype in _dev/hsic-cont-trial.R.
#
# Three treatment models, n = 500, 6 standard normal covariates:
#   linear:  A = X b + e
#   nonlin:  A = x1 + x2^2/2 + sin(2 x3) + x4 x5 / 2 + e
#   hetero:  A = x1 + x2 + exp(x3 / 2) e                (variance depends on X)
# Outcome: Y = A + A x1 / 2 + x1 + x2^2/2 + sin(2 x3) + x4 x5 / 2 + x6 + u,
# whose average derivative in A is 1 under independence of A and X. The estimate
# is the slope of a weighted linear regression of Y on A.
#
# A second outcome, Y2 = A^2 / 4 + g(x) + u, has a quadratic dose-response
# function; its estimate is the quadratic coefficient of a weighted regression
# of Y2 on A and A^2 (truth 1/4), which balance on A alone does not protect.
#
# HSIC_SET = "mixed" runs all five designs with the distance (energy) kernel on
# one side and a bounded kernel on the other, to see whether the treatment
# kernel is what separates DCOWs from the HSIC versions.
#
# HSIC_SET = "local" runs two designs with local confounding instead, i.e.,
# through features of the covariates that are nearly uncorrelated with the
# covariates and their squares:
#   freq:  h(x) = sin(3 x1) + sin(3 x2)
#   bump:  h(x) = 3 exp{-2 (x1^2 + x2^2)}
# with A = h(x) + x3 / 2 + e and Y = A + A x1 / 2 + 2 h(x) + x3 + x6 + u.
#
# Run with:
#   pueue add -- script -q /dev/null Rscript _dev/hsic-cont-sim.R < /dev/null

root <- "/Users/NoahGreifer/Dropbox/Research/R/WeightIt"
SK <- "/Users/NoahGreifer/.config/agents/skills/live-progress/assets"

source(file.path(SK, "progress.R"))

n_rep <- as.integer(Sys.getenv("HSIC_NREP", "100"))
n <- as.integer(Sys.getenv("HSIC_N", "500"))
p <- 6L
out <- file.path(root, "_dev", Sys.getenv("HSIC_OUT", "hsic-cont-sim.rds"))
ckpt <- file.path(root, "_dev", "hsic-cont-sim-parts",
                  sub("\\.rds$", "", basename(out)))
dir.create(dirname(ckpt), showWarnings = FALSE)

methods <- list(
  unweighted = NULL,
  dcow = "dcow",
  gauss = list(kernel = "gaussian"),
  gauss_norm = list(kernel = "gaussian", normalize = TRUE),
  gauss_norm_g.1 = list(kernel = "gaussian", normalize = TRUE, gamma = .1),
  matern_norm = list(kernel = "matern", normalize = TRUE),
  laplace_norm = list(kernel = "laplace", normalize = TRUE),
  energy_norm = list(kernel = "energy", normalize = TRUE)
)

# HSIC_SET = "tune": bandwidth and ridge variants of the normalized Gaussian
if (Sys.getenv("HSIC_SET", "main") == "tune") {
  methods <- list(
    dcow = "dcow",
    gauss_norm = list(kernel = "gaussian", normalize = TRUE),
    gauss_norm_bw.5 = list(kernel = "gaussian", normalize = TRUE, bw_scale = .5),
    gauss_norm_bw2 = list(kernel = "gaussian", normalize = TRUE, bw_scale = 2),
    gauss_norm_bw4 = list(kernel = "gaussian", normalize = TRUE, bw_scale = 4),
    gauss_norm_bw2_g.1 = list(kernel = "gaussian", normalize = TRUE,
                              bw_scale = 2, gamma = .1),
    gauss_norm_lam1 = list(kernel = "gaussian", normalize = TRUE, lambda = 1),
    gauss_norm_lam10 = list(kernel = "gaussian", normalize = TRUE, lambda = 10),
    dcow_lam10 = list(kernel = "energy", lambda = 10)
  )
}

dgps <- c("linear", "nonlin", "hetero")

# HSIC_SET = "local": designs with local confounding, with narrower bandwidths
# and a smaller penalty weight, and DCOWs with the same penalty weight
if (Sys.getenv("HSIC_SET", "main") == "local") {
  dgps <- c("freq", "bump")
  methods <- list(
    unweighted = NULL,
    dcow = "dcow",
    energy_norm_g.1 = list(kernel = "energy", normalize = TRUE, gamma = .1),
    gauss_norm = list(kernel = "gaussian", normalize = TRUE),
    gauss_norm_g.1 = list(kernel = "gaussian", normalize = TRUE, gamma = .1),
    gauss_norm_bw.5 = list(kernel = "gaussian", normalize = TRUE, bw_scale = .5),
    gauss_norm_bw.5_g.1 = list(kernel = "gaussian", normalize = TRUE,
                               bw_scale = .5, gamma = .1),
    gauss_norm_bw.25_g.1 = list(kernel = "gaussian", normalize = TRUE,
                                bw_scale = .25, gamma = .1),
    matern_norm_g.1 = list(kernel = "matern", normalize = TRUE, gamma = .1),
    laplace_norm = list(kernel = "laplace", normalize = TRUE),
    laplace_norm_g.1 = list(kernel = "laplace", normalize = TRUE, gamma = .1)
  )
}

if (Sys.getenv("HSIC_SET", "main") == "mixed") {
  dgps <- c("linear", "nonlin", "hetero", "freq", "bump")
  methods <- list(
    unweighted = NULL,
    dcow = "dcow",
    energy_norm = list(kernel = "energy", normalize = TRUE),
    gauss_norm = list(kernel = "gaussian", normalize = TRUE),
    gaussX_energyA = list(kernel = "gaussian", treat.kernel = "energy",
                          normalize = TRUE),
    energyX_gaussA = list(kernel = "energy", treat.kernel = "gaussian",
                          normalize = TRUE),
    laplace_norm = list(kernel = "laplace", normalize = TRUE),
    laplaceX_energyA = list(kernel = "laplace", treat.kernel = "energy",
                            normalize = TRUE),
    maternX_energyA = list(kernel = "matern", treat.kernel = "energy",
                           normalize = TRUE),
    gaussX_energyA_g.1 = list(kernel = "gaussian", treat.kernel = "energy",
                              normalize = TRUE, gamma = .1),
    laplaceX_energyA_g.1 = list(kernel = "laplace", treat.kernel = "energy",
                                normalize = TRUE, gamma = .1)
  )
}

grid <- expand.grid(rep = seq_len(n_rep), dgp = dgps,
                    stringsAsFactors = FALSE)

one_unit <- function(k) {
  # Load the development package once per worker; future may clear objects
  # assigned to a worker's global environment between units, so the prototype
  # is sourced into a local environment every unit (it is cheap)
  if (!isTRUE(getOption("hsic_sim_loaded"))) {
    suppressMessages(pkgload::load_all(root, quiet = TRUE, export_all = TRUE,
                                       attach = TRUE))
    options(hsic_sim_loaded = TRUE)
  }

  proto <- new.env(parent = as.environment("package:WeightIt"))
  sys.source(file.path(root, "_dev", "hsic-cont-trial.R"), envir = proto)

  for (f in ls(proto)) assign(f, get(f, proto))

  dgp <- grid$dgp[k]

  X <- matrix(rnorm(n * p), n)
  colnames(X) <- paste0("x", seq_len(p))
  e <- rnorm(n)

  h <- switch(dgp,
              freq = sin(3 * X[, 1]) + sin(3 * X[, 2]),
              bump = 3 * exp(-2 * (X[, 1]^2 + X[, 2]^2)),
              NULL)

  A <- switch(dgp,
              linear = drop(X %*% c(.6, .5, .4, .3, .2, .1)) + e,
              nonlin = X[, 1] + X[, 2]^2 / 2 + sin(2 * X[, 3]) +
                X[, 4] * X[, 5] / 2 + e,
              hetero = X[, 1] + X[, 2] + exp(X[, 3] / 2) * e,
              h + X[, 3] / 2 + e)

  # The part of the outcome that depends on the covariates alone
  g <- {
    if (is.null(h)) X[, 1] + X[, 2]^2 / 2 + sin(2 * X[, 3]) +
      X[, 4] * X[, 5] / 2 + X[, 6]
    else 2 * h + X[, 3] + X[, 6]
  }

  Y <- A + A * X[, 1] / 2 + g + rnorm(n)
  Y2 <- A^2 / 4 + g + rnorm(n)

  KX <- gauss_K(X)
  KA <- gauss_K(A)
  DX <- dist_K(X)
  DA <- dist_K(A)

  # Features beyond the covariates themselves, for a fuller correlation check
  F <- {
    if (is.null(h)) cbind(X, X^2, sin(2 * X[, 3]), X[, 4] * X[, 5])
    else if (dgp == "freq") cbind(X, X^2, sin(3 * X[, 1]), sin(3 * X[, 2]))
    else cbind(X, X^2, h)
  }

  res <- lapply(names(methods), function(m) {
    t0 <- proc.time()[["elapsed"]]
    status <- "solved"

    w <- {
      if (is.null(methods[[m]])) rep.int(1, n)
      else if (identical(methods[[m]], "dcow")) {
        W <- weightit(A ~ ., data = data.frame(A, X), method = "energy")
        status <- W$obj$info$status %||% "solved"
        W$weights
      }
      else {
        ww <- do.call(hsic_weights, c(list(covs = X, treat = A), methods[[m]]))
        status <- attr(ww, "status")
        as.numeric(ww)
      }
    }

    est <- unname(coef(lm(Y ~ A, weights = w))[2])
    est2 <- unname(coef(lm(Y2 ~ A + I(A^2), weights = w))[3])

    data.frame(dgp = dgp, rep = grid$rep[k], method = m, status = status,
               secs = proc.time()[["elapsed"]] - t0,
               ess = ess(w), max_w = max(w) / mean(w),
               maxcor_X = wcor_max(X, A, w),
               maxcor_F = wcor_max(F, A, w),
               cor_g = wcor_max(cbind(g), A, w),
               dcor2 = wkcor(DX, DA, w),
               hsiccor = wkcor(KX, KA, w),
               mmdA_g = wmmd(KA, w), mmdX_g = wmmd(KX, w),
               edA = wmmd(DA, w), edX = wmmd(DX, w),
               zero_w = mean(w < 1e-6 * mean(w)),
               est = est, est2 = est2)
  })

  do.call(rbind, res)
}

set.seed(20261230)

pr <- prog_init(total = nrow(grid), title = "HSIC CFD weights vs DCOW",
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
