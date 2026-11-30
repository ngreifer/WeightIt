test_that("No weights", {
  skip_on_cran()
  skip_if_not_installed("sandwich")
  skip_if_not_installed("brglm2")

  eps <- if (capabilities("long.double")) 1e-5 else 1e-3

  test_data <- readRDS(test_path("fixtures", "test_data.rds"))

  fit0 <- expect_no_condition({
    glm_weightit(Y_B ~ A * (X1 + X2 + X3 + X4 + X5 + X6 + X7 + X8 + X9),
                 data = test_data, family = binomial)
  })

  #M-estimation for glm
  fit <- expect_no_condition({
    glm_weightit(Y_B ~ A * (X1 + X2 + X3 + X4 + X5 + X6 + X7 + X8 + X9),
                 data = test_data, family = binomial, vcov = "HC0")
  })

  expect_equal(coef(fit0), coef(fit), tolerance = eps)
  expect_equal(vcov(fit0), vcov(fit), tolerance = eps)

  #`sandwich()` takes the bread of a `glm()` fit from the working weights of its last
  #iteration, which are computed from the previous coefficients, so the reference
  #models are fit to a tighter convergence criterion than the `glm()` default for the
  #comparison to hold to `eps`
  fit_g <- glm(Y_B ~ A * (X1 + X2 + X3 + X4 + X5 + X6 + X7 + X8 + X9),
               data = test_data, family = binomial,
               control = list(epsilon = 1e-12))
  expect_equal(coef(fit0), coef(fit_g), tolerance = eps)
  expect_equal(vcov(fit0), sandwich::sandwich(fit_g),
               tolerance = eps)

  #Offset
  set.seed(123)
  off <- runif(nrow(test_data))

  fit <- expect_no_condition({
    glm_weightit(Y_B ~ A * (X1 + X2 + X3 + X4 + X5 + X6 + X7 + X8 + X9) + offset(off),
                 data = test_data, family = binomial)
  })

  expect_not_equal(coef(fit0), coef(fit), tolerance = eps)

  fit_g <- glm(Y_B ~ A * (X1 + X2 + X3 + X4 + X5 + X6 + X7 + X8 + X9) + offset(off),
               data = test_data, family = binomial,
               control = list(epsilon = 1e-12))
  expect_equal(coef(fit), coef(fit_g), tolerance = eps)
  expect_equal(vcov(fit), sandwich::sandwich(fit_g),
               tolerance = eps)

  #Cluster-robust SEs
  clus <- sample(1:50, nrow(test_data), replace = TRUE)

  fit <- expect_no_condition({
    glm_weightit(Y_B ~ A * (X1 + X2 + X3 + X4 + X5 + X6 + X7 + X8 + X9),
                 data = test_data, family = binomial, cluster = clus)
  })

  expect_equal(coef(fit0), coef(fit), tolerance = eps)

  fit_g <- glm(Y_B ~ A * (X1 + X2 + X3 + X4 + X5 + X6 + X7 + X8 + X9),
               data = test_data, family = binomial,
               control = list(epsilon = 1e-12))
  expect_equal(coef(fit), coef(fit_g), tolerance = eps)
  expect_equal(vcov(fit), sandwich::vcovCL(fit_g, cluster = clus, type = "HC0"),
               tolerance = eps)

  #BR
  fit <- expect_no_condition({
    glm_weightit(Y_B ~ A * (X1 + X2 + X3 + X4 + X5 + X6 + X7 + X8 + X9),
                 data = test_data, family = binomial("probit"), br = TRUE)
  })

  fit_g <- glm(Y_B ~ A * (X1 + X2 + X3 + X4 + X5 + X6 + X7 + X8 + X9),
               data = test_data, family = binomial("probit"),
               method = brglm2::brglmFit)

  expect_equal(coef(fit), coef(fit_g), tolerance = eps)

  #`vcov()` uses the adjusted score that the bias-reduced estimates solve, whereas
  #`sandwich()` and `vcovCL()` use the score of the likelihood, so the two agree only
  #approximately (to within about 2% and 4% here)
  expect_equal(vcov(fit), sandwich::sandwich(fit_g),
               tolerance = .05)

  expect_equal(vcov(fit, cluster = clus),
               sandwich::vcovCL(fit_g, cluster = clus, type = "HC0"),
               tolerance = .1)

  #Test error for missingness
  expect_error({
    fit0 <- glm_weightit(Y_B ~ A * (X1 + X2 + X3 + X4 + X5 + X6 + X7 + X8 + X9),
                         data = transform(test_data, Y_B = c(NA, Y_B[-1L])),
                         family = binomial)
  }, "missing values", ignore.case = TRUE)

  expect_error({
    fit0 <- glm_weightit(Y_B ~ A * (X1 + X2 + X3 + X4 + X5 + X6 + X7 + X8 + X9),
                         data = transform(test_data, X1 = c(NA, X1[-1L])),
                         family = binomial)
  }, "missing values", ignore.case = TRUE)

  #Test using sandwich functions
  fit0 <- expect_no_condition({
    glm_weightit(Y_B ~ A * (X1 + X2 + X3 + X4 + X5 + X6 + X7 + X8 + X9),
                 data = test_data, family = binomial)
  })

  expect_equal(vcov(fit0), sandwich::sandwich(fit0),
               tolerance = eps)
})

test_that("Binary treatment", {
  skip_on_cran()
  skip_if_not_installed("fwb")

  eps <- if (capabilities("long.double")) 1e-5 else 1e-3

  test_data <- readRDS(test_path("fixtures", "test_data.rds"))

  expect_no_condition({
    W <- weightit(A ~ X1 + X2 + X3 + X4 + X5 + X6 + X7 + X8 + X9,
                   data = test_data, method = "glm", estimand = "ATE",
                   include.obj = TRUE)
  })

  fit0 <- expect_no_condition({
    glm_weightit(Y_C ~ A * (X1 + X2 + X3 + X4 + X5 + X6 + X7 + X8 + X9),
                data = test_data, weightit = W)
  })

  #M-estimation for glm
  fit <- expect_no_condition({
    glm_weightit(Y_C ~ A * (X1 + X2 + X3 + X4 + X5 + X6 + X7 + X8 + X9),
                 data = test_data, weightit = W,
                 vcov = "asympt")
  })

  expect_equal(coef(fit0), coef(fit), tolerance = eps)
  expect_equal(vcov(fit0), vcov(fit), tolerance = eps)

  fit <- expect_no_condition({
    glm_weightit(Y_C ~ A * (X1 + X2 + X3 + X4 + X5 + X6 + X7 + X8 + X9),
                 data = test_data, weightit = W,
                 vcov = "HC0")
  })

  expect_equal(coef(fit0), coef(fit), tolerance = eps)
  expect_not_equal(vcov(fit0), vcov(fit), tolerance = eps)

  set.seed(123)
  fit <- expect_no_condition({
    glm_weightit(Y_C ~ A * (X1 + X2 + X3 + X4 + X5 + X6 + X7 + X8 + X9),
                 data = test_data, weightit = W,
                 vcov = "FWB", R = 50)
  })

  expect_equal(coef(fit0), coef(fit), tolerance = eps)
  expect_not_equal(vcov(fit0), vcov(fit), tolerance = eps)

  set.seed(123)
  expect_no_condition({
    fit_ <- glm_weightit(Y_C ~ A * (X1 + X2 + X3 + X4 + X5 + X6 + X7 + X8 + X9),
                        data = test_data, weightit = W,
                        vcov = "FWB", R = 50,
                        fwb.args = list(wtype = "mammen"))
  })

  expect_equal(coef(fit), coef(fit_), tolerance = eps)
  expect_not_equal(vcov(fit), vcov(fit_), tolerance = eps)

  fit <- expect_no_condition({
    glm_weightit(Y_C ~ A * (X1 + X2 + X3 + X4 + X5 + X6 + X7 + X8 + X9),
                 data = test_data, weightit = W,
                 vcov = "BS", R = 50)
  })

  expect_equal(coef(fit0), coef(fit), tolerance = eps)
  expect_not_equal(vcov(fit0), vcov(fit), tolerance = eps)

  #Test error for missingness
  expect_error({
    fit0 <- glm_weightit(Y_B ~ A * (X1 + X2 + X3 + X4 + X5 + X6 + X7 + X8 + X9),
                         data = transform(test_data, Y_B = c(NA, Y_B[-1L])),
                         family = binomial)
  }, "missing values", ignore.case = TRUE)

  expect_error({
    fit0 <- glm_weightit(Y_B ~ A * (X1 + X2 + X3 + X4 + X5 + X6 + X7 + X8 + X9),
                         data = transform(test_data, X1 = c(NA, X1[-1L])),
                         family = binomial)
  }, "missing values", ignore.case = TRUE)

  #Test using sandwich functions
  fit0 <- expect_no_condition({
    glm_weightit(Y_B ~ A * (X1 + X2 + X3 + X4 + X5 + X6 + X7 + X8 + X9),
                 data = test_data, weightit = W, family = binomial)
  })

  expect_equal(vcov(fit0),
               sandwich::sandwich(fit0),
               tolerance = eps)

  expect_equal(vcov(fit0, type = "HC0"),
               sandwich::sandwich(fit0, asympt = FALSE),
               tolerance = eps)

  # The bias-reducing adjustment is not linear in the weights, so `estfun()` must
  # differentiate it with respect to the weighting model's coefficients the same
  # way `.compute_vcov()` does
  skip_if_not_installed("brglm2")

  fit_br <- expect_no_condition({
    glm_weightit(Y_B ~ A * (X1 + X2 + X3 + X4 + X5 + X6 + X7 + X8 + X9),
                 data = test_data, weightit = W, family = binomial, br = TRUE)
  })

  expect_equal(vcov(fit_br), sandwich::sandwich(fit_br))
})

test_that("Gaussian and Poisson families", {
  skip_on_cran()
  skip_if_not_installed("sandwich")

  eps <- if (capabilities("long.double")) 1e-5 else 1e-3

  test_data <- readRDS(test_path("fixtures", "test_data.rds"))

  #Count outcome constructed locally for this test only (not part of the fixture)
  set.seed(123)
  test_data$Y_P <- rpois(nrow(test_data), lambda = exp(.3 + .05 * test_data$X1))

  expect_no_condition({
    W <- weightit(A ~ X1 + X2 + X3 + X4 + X5 + X6 + X7 + X8 + X9,
                  data = test_data, method = "glm", estimand = "ATE",
                  include.obj = TRUE)
  })

  skip_if_not_installed("patrick")

  patrick::with_parameters_test_that(
    "family = {family}, weighted = {weighted}",
    {
      f <- reformulate("A * (X1 + X2 + X3 + X4 + X5 + X6 + X7 + X8 + X9)",
                       response = outcome)
      fam <- match.fun(family)()

      if (weighted) {
        ##With a weightit object
        #M-estimation vs. HC0 (should differ but agree on coefficients)
        expect_no_condition({
          fit <- glm_weightit(f, data = test_data, weightit = W, family = fam)
        })

        expect_no_condition({
          fit_hc0 <- glm_weightit(f, data = test_data, weightit = W, family = fam,
                                  vcov = "HC0")
        })

        expect_equal(coef(fit), coef(fit_hc0), tolerance = eps)
        expect_not_equal(vcov(fit), vcov(fit_hc0), tolerance = eps)
        expect_equal(vcov(fit_hc0), sandwich::sandwich(fit_hc0, asympt = FALSE), tolerance = eps)
      }
      else {
        ##No weightit object
        expect_no_condition({
          fit0 <- glm_weightit(f, data = test_data, family = fam)
        })

        fit_g <- glm(f, data = test_data, family = fam)

        expect_equal(coef(fit0), coef(fit_g), tolerance = eps)
        expect_equal(vcov(fit0), sandwich::sandwich(fit_g), tolerance = eps)
      }
    },
    .cases = merge(data.frame(family = c("gaussian", "poisson"),
                              outcome = c("Y_C", "Y_P")),
                   data.frame(weighted = c(FALSE, TRUE)),
                   by = NULL)
  )
})

test_that("family = 'multinomial' is rejected", {
  skip_on_cran()

  test_data <- readRDS(test_path("fixtures", "test_data.rds"))
  test_data$Y_M <- factor(test_data$Y_O, ordered = FALSE)

  #Previously this warned and routed the input to multinom_weightit()
  expect_error(glm_weightit(Y_M ~ A + X1 + X2, data = test_data,
                            family = "multinomial"),
               "not allowed")

  expect_error(glm_weightit(Y_M ~ A + X1 + X2, data = test_data,
                            family = "multinomial"),
               "multinom_weightit")
})

test_that("collinear covariates give NA for the aliased coefficients", {
  skip_on_cran()
  skip_if_not_installed("sandwich")

  eps <- if (capabilities("long.double")) 1e-5 else 1e-3

  test_data <- readRDS(test_path("fixtures", "test_data.rds"))

  #An exact duplicate of an existing covariate
  test_data$X1b <- test_data$X1

  expect_no_condition({
    fit <- glm_weightit(Y_C ~ A + X1 + X1b + X2, data = test_data)
  })

  fit_g <- glm(Y_C ~ A + X1 + X1b + X2, data = test_data)

  #stats::glm() also returns NA for the redundant coefficient
  expect_equal(coef(fit), coef(fit_g), tolerance = eps)
  expect_identical(is.na(coef(fit)),
                   c("(Intercept)" = FALSE, A = FALSE, X1 = FALSE,
                     X1b = TRUE, X2 = FALSE))

  #`complete = TRUE` (the default) expands the variance to the full set of
  #coefficients with NAs; `complete = FALSE` covers the estimable ones only
  V <- vcov(fit)
  expect_identical(dim(V), c(5L, 5L))
  expect_true(all(is.na(V["X1b", ])))

  V_est <- vcov(fit, complete = FALSE)
  expect_identical(dim(V_est), c(4L, 4L))
  expect_false(anyNA(V_est))
  expect_identical(colnames(V_est), c("(Intercept)", "A", "X1", "X2"))

  #The default HC0 variance matches the sandwich variance of the glm() fit
  expect_equal(unname(V_est), unname(sandwich::sandwich(fit_g)), tolerance = eps)

  #print() and summary() report only the estimable coefficients, with standard
  #errors aligned to them
  expect_no_condition(invisible(capture.output(print(fit))))
  expect_no_condition(s <- summary(fit))
  expect_identical(rownames(s$coefficients), c("(Intercept)", "A", "X1", "X2"))
  expect_false(anyNA(s$coefficients))
  expect_equal(unname(s$coefficients[, "Std. Error"]),
               unname(sqrt(diag(sandwich::sandwich(fit_g)))), tolerance = eps)

  #sandwich's estfun()/bread() are also restricted to the estimable coefficients
  expect_identical(ncol(sandwich::estfun(fit)), 4L)
  expect_identical(dim(sandwich::bread(fit)), c(4L, 4L))
  expect_equal(unname(sandwich::sandwich(fit)), unname(V_est), tolerance = eps)

  #vcov = "const" is the model-based variance over the estimable coefficients
  expect_no_condition({
    fit_const <- glm_weightit(Y_C ~ A + X1 + X1b + X2, data = test_data,
                              vcov = "const")
  })

  expect_equal(unname(vcov(fit_const, complete = FALSE)),
               unname(vcov(fit_g, complete = FALSE)), tolerance = eps)

  #lm_weightit() behaves the same way
  expect_no_condition({
    fit_lm <- lm_weightit(Y_C ~ A + X1 + X1b + X2, data = test_data)
  })

  expect_equal(coef(fit_lm), coef(fit), tolerance = eps)
  expect_equal(vcov(fit_lm, complete = FALSE), V_est, tolerance = eps)

  #A redundant factor: two aliased coefficients at once
  test_data$G <- factor(rep(c("a", "b", "c"), length.out = nrow(test_data)))
  test_data$Gb <- test_data$G

  expect_no_condition({
    fit_f <- glm_weightit(Y_B ~ A + G + Gb, data = test_data, family = binomial)
  })

  fit_f_g <- glm(Y_B ~ A + G + Gb, data = test_data, family = binomial)

  expect_equal(coef(fit_f), coef(fit_f_g), tolerance = eps)
  expect_identical(sum(is.na(coef(fit_f))), 2L)
  expect_equal(unname(vcov(fit_f, complete = FALSE)),
               unname(sandwich::sandwich(fit_f_g)), tolerance = eps)
})

test_that("dropping a collinear covariate doesn't change the estimable results", {
  skip_on_cran()

  eps <- if (capabilities("long.double")) 1e-5 else 1e-3

  test_data <- readRDS(test_path("fixtures", "test_data.rds"))
  test_data$X1b <- test_data$X1

  expect_no_condition({
    W <- weightit(A ~ X1 + X2 + X3, data = test_data, method = "glm",
                  estimand = "ATE")
  })

  #M-estimation still yields smaller SEs than treating the weights as fixed
  fit_asympt <- glm_weightit(Y_B ~ A + X1 + X1b + X2, data = test_data,
                             family = binomial, weightit = W, vcov = "asympt")
  fit_hc0 <- glm_weightit(Y_B ~ A + X1 + X1b + X2, data = test_data,
                          family = binomial, weightit = W, vcov = "HC0")

  expect_true(all(diag(vcov(fit_asympt, complete = FALSE)) <=
                    diag(vcov(fit_hc0, complete = FALSE))))

  #A perfectly collinear column carries no information, so fitting with it must
  #give exactly what fitting without it does. This covers the M-estimation
  #(`asympt`) path, where the aliased columns must be dropped from the model
  #matrix consistently with the NA coefficients.
  skip_if_not_installed("patrick")

  patrick::with_parameters_test_that(
    "weighted = {weighted}, vcov = {v}",
    {
      fit_full <- glm_weightit(Y_B ~ A + X1 + X1b + X2, data = test_data,
                               family = binomial, weightit = if (weighted) W,
                               vcov = v)
      fit_red <- glm_weightit(Y_B ~ A + X1 + X2, data = test_data,
                              family = binomial, weightit = if (weighted) W,
                              vcov = v)

      if (weighted) {
        expect_identical(fit_full$vcov_type, v)
      }

      expect_equal(coef(fit_full)[!is.na(coef(fit_full))], coef(fit_red),
                   tolerance = eps)
      expect_equal(vcov(fit_full, complete = FALSE), vcov(fit_red),
                   ignore_attr = TRUE, tolerance = eps)
    },
    .cases = rbind(expand.grid(v = c("const", "HC0"), weighted = FALSE,
                               stringsAsFactors = FALSE),
                   expand.grid(v = c("asympt", "HC0"), weighted = TRUE,
                               stringsAsFactors = FALSE))
  )
})

# Whether `estfun()` accounts for estimation of the weights follows the variance the
# model was fit with, so the sandwich functions agree with `vcov()` for both types.
# `vcovHC()` cannot recover working residuals from adjusted estimating functions, so
# it has a method of its own.
test_that("sandwich functions follow the fit's vcov", {
  skip_on_cran()
  skip_if_not_installed("sandwich")

  eps <- if (capabilities("long.double")) 1e-5 else 1e-3

  test_data <- readRDS(test_path("fixtures", "test_data.rds"))

  W <- weightit(A ~ X1 + X2 + X3 + X5, data = test_data, method = "glm")

  fit_a <- glm_weightit(Y_C ~ A * X5, data = test_data, weightit = W,
                        vcov = "asympt")
  fit_h <- glm_weightit(Y_C ~ A * X5, data = test_data, weightit = W,
                        vcov = "HC0")
  fit_g <- glm(Y_C ~ A * X5, data = test_data, weights = W$weights)

  n <- nrow(test_data)
  k <- length(coef(fit_a))

  expect_equal(sandwich::sandwich(fit_a), vcov(fit_a), tolerance = eps)
  expect_equal(sandwich::sandwich(fit_h), vcov(fit_h), tolerance = eps)
  expect_equal(sandwich::sandwich(fit_h, asympt = TRUE), vcov(fit_a), tolerance = eps)
  expect_equal(sandwich::sandwich(fit_a, asympt = FALSE), vcov(fit_h), tolerance = eps)

  expect_equal(sandwich::vcovCL(fit_h, cluster = test_data$cluster, type = "HC0"),
               vcov(fit_h, cluster = ~cluster), tolerance = eps)
  expect_equal(sandwich::vcovCL(fit_a, cluster = test_data$cluster, type = "HC0"),
               vcov(fit_a, cluster = ~cluster), tolerance = eps)

  #With the adjustment, only HC0 and HC1
  expect_equal(sandwich::vcovHC(fit_a, type = "HC0"), vcov(fit_a), tolerance = eps)
  expect_equal(sandwich::vcovHC(fit_a, type = "HC1"), vcov(fit_a) * n / (n - k),
               tolerance = eps)
  expect_false(anyNA(sandwich::vcovHC(fit_a, type = "HC0")))

  expect_error(sandwich::vcovHC(fit_a), "cannot account for estimation of the weights")
  expect_error(sandwich::vcovHC(fit_a, type = "HC0", omega = function(...) 1),
               "cannot be supplied")

  #Without it, every type matches `glm()`
  for (type in c("HC0", "HC1", "HC2", "HC3")) {
    expect_equal(sandwich::vcovHC(fit_h, type = type),
                 sandwich::vcovHC(fit_g, type = type),
                 tolerance = eps, ignore_attr = TRUE)
    expect_equal(sandwich::vcovHC(fit_a, type = type, asympt = FALSE),
                 sandwich::vcovHC(fit_g, type = type),
                 tolerance = eps, ignore_attr = TRUE)
  }

  #The ordinal and multinomial methods follow the fit too
  fit_o <- ordinal_weightit(Y_O ~ A + X5, data = test_data, weightit = W,
                            vcov = "HC0")
  expect_equal(sandwich::sandwich(fit_o), vcov(fit_o), tolerance = eps)

  fit_m <- multinom_weightit(Y_O ~ A + X5, data = test_data, weightit = W,
                             vcov = "HC0")
  expect_equal(sandwich::sandwich(fit_m), vcov(fit_m), tolerance = eps)
})

test_that("M-estimation is correct when the weighting model's Jacobian is asymmetric", {
  skip_on_cran()
  skip_if_not_installed("sandwich")

  eps <- if (capabilities("long.double")) 1e-5 else 1e-3

  test_data <- readRDS(test_path("fixtures", "test_data.rds"))

  # The balance conditions of multi-category CBPS for the ATE have a Jacobian that
  # is not symmetric. The correction for estimating the weights used to invert the
  # Jacobian where its transpose belongs, which is only right for a symmetric one
  # (e.g., a maximum likelihood Hessian), so the standard errors were wrong.
  W <- weightit(Am ~ X1 + X2 + X3 + X4 + X5, data = test_data, method = "cbps")

  M <- attr(W, "Mparts")
  SW <- W$s.weights
  bt <- M$btreat

  J <- .gradient(function(b) colSums(M$psi_treat(b, M$Xtreat, M$A, SW)), .x = bt)

  # Otherwise this test could not detect the bug
  expect_gt(max(abs(J - t(J))) / max(abs(J)), .01)

  fit <- glm_weightit(Y_C ~ Am, data = test_data, weightit = W)

  # The sandwich over the full stacked system of treatment and outcome equations
  Xo <- model.matrix(fit)
  Y <- test_data$Y_C
  k <- length(bt)

  psi_all <- function(theta) {
    w <- M$wfun(theta[seq_len(k)], M$Xtreat, M$A)
    cbind(M$psi_treat(theta[seq_len(k)], M$Xtreat, M$A, SW),
          w * SW * (Y - drop(Xo %*% theta[-seq_len(k)])) * Xo)
  }

  theta <- c(bt, coef(fit))

  bread_inv <- solve(.gradient(function(t) colSums(psi_all(t)), .x = theta))
  V <- bread_inv %*% crossprod(psi_all(theta)) %*% t(bread_inv)
  V_out <- V[-seq_len(k), -seq_len(k)]

  expect_equal(vcov(fit), V_out, tolerance = eps, ignore_attr = TRUE)
  expect_equal(sandwich::sandwich(fit), V_out, tolerance = eps, ignore_attr = TRUE)
})
