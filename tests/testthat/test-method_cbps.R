test_that("Binary treatment", {
  skip_on_cran()
  skip_if_not_installed("rootSolve")
  skip_if_not_installed("cobalt")
  skip_if_not_installed("patrick")

  eps <- if (capabilities("long.double")) 1e-5 else 1e-3

  test_data <- readRDS(test_path("fixtures", "test_data.rds"))

  expect_no_condition({
    W0 <- weightit(A ~ X1 + X2 + X3 + X4 + X5 + X6 + X7 + X8 + X9,
                   data = test_data, method = "cbps", estimand = "ATE",
                   include.obj = TRUE, solver = "optim")
  })

  # The full link grid is only crossed with the cheap "exact" solver,
  # since link doesn't affect the (expensive) over-identified GMM machinery
  # exercised by "twostep"/"cont"; those use a single representative link.
  grid <- rbind(expand.grid(link = c("logit", "probit", "loglog", "cauchit", "softplus"),
                            estimand = c("ATE", "ATT", "ATC", "ATO"),
                            over = "exact",
                            sw = c(FALSE, TRUE),
                            stringsAsFactors = FALSE),
                expand.grid(link = "logit",
                            estimand = c("ATE", "ATT", "ATC", "ATO"),
                            over = c("twostep", "cont"),
                            sw = c(FALSE, TRUE),
                            stringsAsFactors = FALSE))

  # Weights and settings from the configurations already run, so each new one can be
  # checked against all of them
  seen <- new.env()

  patrick::with_parameters_test_that(
    "CBPS: sw = {sw}, over = {over}, estimand = {estimand}, link = {link}",
    {
      suppressWarnings({
        W <- weightit(A ~ X1 + X2 + X3 + X4 + X5 + X6 + X7 + X8 + X9,
                      data = test_data, method = "cbps", estimand = estimand,
                      over = over != "exact", twostep = if (over == "exact") NULL else over == "twostep",
                      link = link,
                      s.weights = if (sw) "SW" else NULL,
                      include.obj = TRUE, solver = "multiroot")
      })

      # A logit ATO falls back to the just-identified CBPS whatever `over` is, so it
      # gets the same checks as `over = FALSE`
      if (over == "exact" || (link == "logit" && estimand == "ATO")) {
        expect_M_parts_okay(W, tolerance = eps)
        expect_equal(cobalt::col_w_smd(W$covs, W$treat, W$weights,
                                       s.weights = W$s.weights),
                     0 * cobalt::col_w_smd(W$covs, W$treat,
                                           s.weights = W$s.weights),
                     expected.label = "all 0s",
                     tolerance = eps)
      }

      expect_true(is.numeric(W$ps))
      expect_false(is_null(W$obj))

      if (estimand %in% c("ATT", "ATC")) {
        expect_ATT_weights_okay(W, tolerance = eps)
      }

      for (i in 0:1) {
        e <- {
          if (estimand == "ATT" && i == 1) expect_equal
          else if (estimand == "ATC" && i == 0) expect_equal
          else expect_not_equal
        }

        e(unname(W$weights[W$treat == i]),
          rep(1, sum(W$treat == i)),
          label = sprintf("%s weights", i),
          expected.label = "all 1s",
          tolerance = eps)
      }

      for (other in ls(seen)) {
        # With the logit link, the ATO balance conditions, sum(SW * (A - p) * X) = 0, are
        # the logistic regression score equations, so the over-identified CBPS would only
        # stack two copies of them and `weightit()` fits the just-identified one instead.
        # The logit-ATO weights are therefore the same across `over` for the same `sw`,
        # and only those pairs are exempt.
        if (link == "logit" && estimand == "ATO" &&
            seen[[other]]$link == "logit" && seen[[other]]$estimand == "ATO" &&
            seen[[other]]$sw == sw) {
          next
        }

        expect_not_equal(unname(W$weights), seen[[other]]$weights,
                         expected.label = sprintf("weights for %s", other),
                         tolerance = min(1e-8, eps))
      }

      key <- sprintf("sw = %s, over = %s, estimand = %s, link = %s", sw, over, estimand, link)
      seen[[key]] <- list(sw = sw, estimand = estimand, link = link, weights = unname(W$weights))
    },
    .cases = grid[order(grid$sw), ]
  )

  # Estimands
  expect_error({
    W <- weightit(A ~ X1 + X2 + X3 + X4 + X5 + X6 + X7 + X8 + X9,
                  data = test_data, method = "cbps", estimand = "ATM")
  }, "not an allowable estimand", ignore.case = TRUE)

  #Non-full rank
  W <- expect_no_condition({
    weightit(A ~ X1 + X2 + X3 + X4 + X5 + X6 + X7 + X8 + X9 +
               I(1 - X5) + I(X9 * 2),
             data = test_data, method = "cbps", estimand = "ATE",
             include.obj = TRUE)
  })

  expect_equal(W$weights, W0$weights, tolerance = eps)
})

test_that("Multi-category treatment", {
  skip_on_cran()
  skip_if_not_installed("rootSolve")
  skip_if_not_installed("cobalt")
  skip_if_not_installed("patrick")

  eps <- if (capabilities("long.double")) 1e-5 else 1e-3

  test_data <- readRDS(test_path("fixtures", "test_data.rds"))

  expect_no_condition({
    W0 <- weightit(Am ~ X1 + X2 + X3 + X4 + X5 + X6 + X7 + X8 + X9,
                   data = test_data, method = "cbps", estimand = "ATE",
                   include.obj = TRUE, solver = "optim")
  })

  # Weights from the configurations already run, so each new one can be checked
  # against all of them
  seen <- new.env()

  patrick::with_parameters_test_that(
    "CBPS: sw = {sw}, over = {over}, estimand = {estimand}",
    {
      suppressWarnings({
        W <- weightit(Am ~ X1 + X2 + X3 + X4 + X5,
                      data = test_data, method = "cbps", estimand = estimand,
                      over = over != "exact", twostep = if (over == "exact") NULL else over == "twostep",
                      focal = if (estimand == "ATT") "T" else NULL,
                      s.weights = if (sw) "SW" else NULL,
                      include.obj = TRUE, solver = "multiroot")
      })

      if (over == "exact") {
        expect_M_parts_okay(W, tolerance = eps)
        for (tt in combn(levels(W$treat), 2, simplify = FALSE)) {
          in_tt <- W$treat %in% tt
          expect_equal(cobalt::col_w_smd(W$covs[in_tt,], W$treat[in_tt], W$weights[in_tt],
                                         s.weights = W$s.weights[in_tt]),
                       0 * cobalt::col_w_smd(W$covs[in_tt,], W$treat[in_tt],
                                             s.weights = W$s.weights[in_tt]),
                       label = sprintf("SMDs for %s", paste(tt, collapse = " vs. ")),
                       expected.label = "all 0s",
                       tolerance = eps)
        }
      }

      expect_true(is_null(W$ps))
      expect_false(is_null(W$obj))

      if (estimand %in% c("ATT", "ATC")) {
        expect_ATT_weights_okay(W, tolerance = eps)
      }

      for (i in levels(W$treat)) {
        e <- {
          if (estimand == "ATT" && i == W$focal) expect_equal
          else expect_not_equal
        }

        e(unname(W$weights[W$treat == i]),
          rep(1, sum(W$treat == i)),
          label = sprintf("%s weights", i),
          expected.label = "all 1s",
          tolerance = eps)
      }

      for (other in ls(seen)) {
        expect_not_equal(unname(W$weights), seen[[other]],
                         expected.label = sprintf("weights for %s", other),
                         tolerance = min(1e-8, eps))
      }

      seen[[sprintf("sw = %s, over = %s, estimand = %s", sw, over, estimand)]] <- unname(W$weights)
    },
    .cases = expand.grid(estimand = c("ATE", "ATT", "ATO"),
                         over = c("exact", "twostep", "cont"),
                         sw = c(FALSE, TRUE),
                         stringsAsFactors = FALSE)
  )
})

test_that("Continuous treatment", {
  skip_on_cran()
  skip_if_not_installed("rootSolve")
  skip_if_not_installed("cobalt")
  skip_if_not_installed("patrick")

  eps <- if (capabilities("long.double")) 1e-5 else 1e-3

  test_data <- readRDS(test_path("fixtures", "test_data.rds"))

  W0 <- expect_no_unexpected_warning(
    weightit(Ac ~ X1 + X2 + X3 + X4 + X5 + X6 + X7 + X8 + X9,
             data = test_data, method = "cbps",
             include.obj = TRUE, solver = "optim")
  )

  # Weights from the configurations already run, so each new one can be checked
  # against all of them
  seen <- new.env()

  patrick::with_parameters_test_that(
    "CBPS: sw = {sw}, over = {over}",
    {
      suppressWarnings({
        W <- weightit(Ac ~ X1 + X2 + X3 + X4 + X5 + X6 + X7 + X8 + X9,
                      data = test_data, method = "cbps",
                      over = over != "exact", twostep = if (over == "exact") NULL else over == "twostep",
                      s.weights = if (sw) "SW" else NULL,
                      include.obj = TRUE, solver = "multiroot")
      })

      if (over == "exact") {
        # For a continuous treatment the balance conditions cannot always be solved:
        # at some samples the estimating equations have no root, the optimizer settles
        # at a stationary point where the objective (the norm of the mean estimating
        # function) is far from 0, and the weighted covariances are not exact. Whether
        # that happens depends on the sample and the specification -- with this
        # generator the full-covariate spec solves at n = 900 and n = 1000 but not at
        # n = 750 or n = 1200 -- so the exact-balance assertion is conditional on the
        # objective saying the conditions were actually met. `weightit()` warns in the
        # other branch; see `.check_cbps_converged()`.
        if (W$obj$value < 1e-8) {
          expect_equal(cobalt::col_w_cov(W$covs, W$treat, W$weights, std = TRUE,
                                         s.weights = W$s.weights),
                       0 * cobalt::col_w_cov(W$covs, W$treat, std = TRUE,
                                             s.weights = W$s.weights),
                       expected.label = "all 0s",
                       tolerance = eps)
        }
        else {
          # Unsolved, but the weights must still be usable and must improve on the
          # unweighted covariances
          expect_true(all(is.finite(W$weights) & W$weights > 0))
          expect_lt(max(abs(cobalt::col_w_cov(W$covs, W$treat, W$weights, std = TRUE,
                                              s.weights = W$s.weights))),
                    max(abs(cobalt::col_w_cov(W$covs, W$treat, std = TRUE,
                                              s.weights = W$s.weights))))
        }
      }

      expect_true(is_null(W$ps))
      expect_false(is_null(W$obj))

      for (other in ls(seen)) {
        expect_not_equal(unname(W$weights), seen[[other]],
                         expected.label = sprintf("weights for %s", other),
                         tolerance = min(1e-8, eps))
      }

      seen[[sprintf("sw = %s, over = %s", sw, over)]] <- unname(W$weights)
    },
    .cases = expand.grid(over = c("exact", "twostep", "cont"),
                         sw = c(FALSE, TRUE),
                         stringsAsFactors = FALSE)
  )

  #Non-full rank
  W <- expect_no_unexpected_warning(
    weightit(Ac ~ X1 + X2 + X3 + X4 + X5 + X6 + X7 + X8 + X9 +
               I(1 - X5) + I(X9 * 2),
             data = test_data, method = "cbps",
             include.obj = TRUE, solver = "optim")
  )

  expect_equal(W$weights, W0$weights, tolerance = eps)
})

test_that("unsolved balance conditions are reported rather than silently returned", {
  skip_on_cran()
  skip_if_not_installed("cobalt")

  eps <- if (capabilities("long.double")) 1e-5 else 1e-3

  test_data <- readRDS(test_path("fixtures", "test_data.rds"))

  # With `over = FALSE` the system is exactly identified, so the objective -- the norm of
  # the mean estimating function -- has to reach ~0 for the conditions to be solved.
  # `optim()` reports `convergence == 0` whether or not it got there, so the objective is
  # the only signal, and it used to be ignored. Regression test for that: whenever the
  # objective says the conditions were not met, there must be a warning saying so.
  obj_value <- function(W) W$obj$value

  specs <- list(
    full = Ac ~ X1 + X2 + X3 + X4 + X5 + X6 + X7 + X8 + X9,
    small = Ac ~ X1 + X2 + X3,
    binary = A ~ X1 + X2 + X3 + X4 + X5 + X6 + X7 + X8 + X9,
    multi = Am ~ X1 + X2 + X3 + X4 + X5
  )

  # `over = TRUE` is over-identified, so a non-zero objective is expected and must not
  # warn
  expect_no_warning(weightit(specs$full, data = test_data, method = "cbps",
                             over = TRUE, include.obj = TRUE))

  # Hitting the iteration limit is still reported separately, with its own message
  expect_warning(weightit(specs$full, data = test_data, method = "cbps",
                          maxit = 1L, solver = "optim"),
                 "higher value of")

  skip_if_not_installed("patrick")

  n_warned <- 0L

  patrick::with_parameters_test_that(
    "Unsolved balance conditions are reported: spec = {nm}",
    {
      ws <- character()
      W <- withCallingHandlers(
        weightit(specs[[nm]], data = test_data, method = "cbps", include.obj = TRUE),
        warning = function(w) {
          ws <<- c(ws, conditionMessage(w))
          invokeRestart("muffleWarning")
        })

      warned <- any(grepl("could not be solved", ws, fixed = TRUE))
      stalled <- obj_value(W) > 1e-5

      expect_identical(warned, stalled,
                       label = sprintf("warning matches the objective for %s (obj = %.2e)",
                                       nm, obj_value(W)))

      if (stalled) {
        n_warned <<- n_warned + 1L
      }

      # The objective is not just a solver diagnostic: it tracks the balance actually
      # achieved. Checked on the continuous specs, where `col_w_cov()` is the relevant
      # statistic (binary and multi-category use standardized mean differences instead).
      if (nm %in% c("full", "small")) {
        achieved <- max(abs(cobalt::col_w_cov(W$covs, W$treat, W$weights, std = TRUE,
                                              s.weights = W$s.weights)))

        if (stalled) expect_gt(achieved, eps)
        else expect_lt(achieved, eps)
      }
    },
    nm = names(specs)
  )

  # The continuous full-covariate spec is the case that motivated this check, so at least
  # one of the four above must exercise the warning path; otherwise this test is vacuous
  expect_gt(n_warned, 0L)
})

test_that("unsolvable conditions do not collapse continuous weights", {
  skip_on_cran()
  skip_if_not_installed("cobalt")

  # With a heteroskedastic treatment, the homoskedastic model's balance conditions
  # often have no solution. The marginal mean and variance of the treatment (the
  # numerator of the weights) used to be optimized over along with the coefficients,
  # and in some such samples the optimizer shrank the marginal variance until every
  # weight was 0, which satisfies the balance conditions trivially. Both samples below
  # gave all-zero weights before the numerator was fixed at its sample values.
  set.seed(167)
  n <- 1000
  X <- matrix(rnorm(n * 4L), n, dimnames = list(NULL, paste0("X", 1:4)))
  A <- drop(1 + X %*% c(.6, -.4, .3, .5)) + exp(.5 * X[, 1L]) * rnorm(n)
  d <- data.frame(A, X)

  expect_warning({
    W <- weightit(A ~ X1 + X2 + X3 + X4, data = d, method = "cbps")
  }, "could not be solved")

  expect_true(all(is.finite(W$weights) & W$weights > 0))
  expect_gt(ESS(W$weights), n / 10)
  expect_lt(max(abs(cobalt::col_w_cov(W$covs, W$treat, W$weights, std = TRUE))),
            max(abs(cobalt::col_w_cov(W$covs, W$treat, std = TRUE))))

  set.seed(7)
  n <- 500
  d <- data.frame(X1 = rnorm(n), X2 = rnorm(n))
  d$A1 <- .5 * d$X1 - .4 * d$X2 + exp(.5 * d$X1) * rnorm(n)
  d$L <- .5 * d$A1 + rnorm(n)
  d$A2 <- .4 * d$L + .3 * d$X1 + .3 * d$A1 + exp(.5 * d$L) * rnorm(n)

  expect_warning({
    W <- weightitMSM(list(A1 ~ X1 + X2, A2 ~ X1 + X2 + A1 + L), data = d,
                     method = "cbps")
  }, "could not be solved")

  expect_true(all(is.finite(W$weights) & W$weights > 0))
  expect_gt(ESS(W$weights), n / 10)
})
