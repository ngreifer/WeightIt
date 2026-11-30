# Simulation for the location-scale CBPS prototype (_dev/cbps-ls-trial.R); see
# _dev/cbps-ls-notes.md.
#
# Four covariates, X ~ N(0, I). Designs for the treatment:
#   normal  A = 1 + X b + e                         (location-scale model correct)
#   hetero  A = 1 + X b + exp(.35 X1) e            (location-scale model correct)
#   nonlin  A = 1 + X b + .4 (X1^2 - 1) + .3 X2 X3 + e   (model wrong)
#   beta    A / 20 ~ Beta, Lee et al. (2025) / Kennedy et al. (2017)   (model wrong)
# with b = (.6, -.4, .3, .5). Outcome in every design:
#   Y = 1 + .5 A + X g + .3 A X1 + N(0, 1),  g = (1, .5, -.5, .3)
# so E[Y(a)] = 1 + .5 a and the slope of the weighted regression of Y on A
# targets .5. That slope is unbiased only if the weights give E_w[X1] = 0 (which
# the marginal conditions guarantee) and Cov_w(A^2, X1) = 0 (which Yiu & Su's
# variance-association conditions guarantee), along with Cov_w(A, X) = 0.
#
# Methods: glm (normal ML), glm_ls (location-scale ML), cbps (current WeightIt),
# ebal2 (entropy balancing, d.moments = 2), and the prototype: cbps_ls (marginal
# pairing), cbps_ls_assoc (Yiu & Su eq. 10 pairing), cbps_ys9 (Yiu & Su eq. 9).
# Standard errors are M-estimation where the method supports it (HC0 for the
# current CBPS, which does not).
#
# Run from the package root with the development version installed in the
# library given by WEIGHTIT_LIB:
#   WEIGHTIT_LIB=<lib> Rscript _dev/cbps-ls-sim.R
# Results: _dev/cbps-ls-sim.rds (checkpointed while running).

source("~/.claude/skills/live-progress/assets/progress.R")

lib <- Sys.getenv("WEIGHTIT_LIB")
reps <- as.integer(Sys.getenv("SIM_REPS", "300"))
workers <- Sys.getenv("SIM_WORKERS", "")
workers <- if (nzchar(workers)) as.integer(workers) else NULL
out_file <- Sys.getenv("SIM_OUT", "_dev/cbps-ls-sim.rds")

set.seed(20261130)

designs <- c("normal", "hetero", "nonlin", "beta")
ns <- c(500L, 1000L)
tau <- .5

gen_data <- function(design, n) {
  X <- matrix(rnorm(n * 4L), n, dimnames = list(NULL, paste0("X", 1:4)))
  lin <- drop(1 + X %*% c(.6, -.4, .3, .5))

  A <- switch(design,
              normal = lin + rnorm(n),
              hetero = lin + exp(.35 * X[, 1L]) * rnorm(n),
              nonlin = lin + .4 * (X[, 1L]^2 - 1) + .3 * X[, 2L] * X[, 3L] + rnorm(n),
              beta = {
                lambda <- plogis(drop(-.8 + X %*% c(.1, .1, -.1, .2)))
                20 * rbeta(n, 15 * lambda, 15 * (1 - lambda))
              })

  Y <- drop(1 + tau * A + X %*% c(1, .5, -.5, .3) + .3 * A * X[, 1L]) + rnorm(n)

  data.frame(A, Y, X)
}

f <- A ~ X1 + X2 + X3 + X4

one_unit <- function(i) {
  suppressPackageStartupMessages(library(WeightIt, lib.loc = lib))
  source("_dev/cbps-ls-trial.R", local = TRUE)

  cell <- cells[i, ]
  d <- gen_data(cell$design, cell$n)

  solved <- list()
  fits <- list()

  suppressWarnings({
    fits$glm <- weightit(f, data = d, method = "glm")
    fits$glm_ls <- weightit(f, data = d, method = "glm", family = "gaussian_ls")

    W <- weightit(f, data = d, method = "cbps", include.obj = TRUE)
    solved$cbps <- W$obj$value < 1e-5
    fits$cbps <- W

    fits$ebal2 <- weightit(f, data = d, method = "ebal", d.moments = 2)

    for (v in list(c("cbps_ls", "ls", "marginal"),
                   c("cbps_ls_assoc", "ls", "association"),
                   c("cbps_ys9", "constant", "marginal"))) {
      ft <- cbps_ls(f, d, variance = v[2L], pair = v[3L])
      solved[[v[1L]]] <- ft$solved
      fits[[v[1L]]] <- as_weightit_cbps_ls(ft, f, d)
    }
  })

  X <- as.matrix(d[paste0("X", 1:4)])

  do.call(rbind, lapply(names(fits), function(m) {
    W <- fits[[m]]
    w <- W$weights / mean(W$weights)

    vc <- if (m == "cbps") "HC0" else "asympt"
    est <- try(suppressWarnings({
      fit <- glm_weightit(Y ~ A, data = d, weightit = W, vcov = vc)
      c(coef(fit)[["A"]], sqrt(vcov(fit)["A", "A"]))
    }), silent = TRUE)
    if (inherits(est, "try-error")) est <- c(NA_real_, NA_real_)

    wcor <- function(v) {
      abs(cov.wt(cbind(v, X), wt = w / sum(w), cor = TRUE)$cor[1L, -1L])
    }

    data.frame(design = cell$design, n = cell$n, rep = cell$rep, method = m,
               solved = if (is.null(solved[[m]])) NA else solved[[m]],
               est = est[1L], se = est[2L],
               ess = sum(w)^2 / sum(w^2),
               cor_A = max(wcor(d$A)),
               cor_A2 = max(wcor((d$A - weighted.mean(d$A, w))^2)),
               x_shift = max(abs(colMeans(w * scale(X)))))
  }))
}

cells <- expand.grid(rep = seq_len(reps), n = ns, design = designs,
                     stringsAsFactors = FALSE)

pr <- prog_init(total = nrow(cells), title = "location-scale CBPS",
                unit = "replicate", kind = "simulation")
on.exit(prog_end(pr, "failed"), add = TRUE)

res <- prog_parallel(pr, seq_len(nrow(cells)), one_unit, workers = workers,
                     label = function(i) paste(cells$design[i], cells$n[i], cells$rep[i]),
                     checkpoint = sub("\\.rds$", "-parts/sim", out_file))

on.exit()
prog_end(pr, "done")

res <- do.call(rbind, res)
saveRDS(list(res = res, complete = TRUE), out_file)

summ <- do.call(rbind, lapply(split(res, ~ design + n + method, drop = TRUE), function(r) {
  ok <- is.finite(r$est)
  data.frame(design = r$design[1L], n = r$n[1L], method = r$method[1L],
             solved = mean(r$solved),
             bias = mean(r$est[ok]) - tau,
             rmse = sqrt(mean((r$est[ok] - tau)^2)),
             cover = mean(abs(r$est[ok] - tau) <= qnorm(.975) * r$se[ok]),
             se_sd = mean(r$se[ok]) / sd(r$est[ok]),
             ess = mean(r$ess), cor_A = median(r$cor_A),
             cor_A2 = median(r$cor_A2), x_shift = median(r$x_shift))
}))

print(summ[order(summ$design, summ$n, summ$method), ], digits = 3, row.names = FALSE)
