# Prototype: CFD (kernel) balancing for a continuous treatment via the HSIC,
# the kernel analogue of distance covariance optimal weights (DCOWs; Huling,
# Greifer, and Chen, 2024). See _dev/hsic-cont-notes.md.
#
# With K the covariate kernel, L the treatment kernel, and H = I - 11'/n, the
# objective in w (with sum(w) = n, w >= 0) is
#
#   w' (HKH o HLH) w / n^2                    weighted HSIC, centered by the
#                                             unweighted sample (as in DCOWs)
#   + c_A (w - 1)' L (w - 1) / n^2            CFD between weighted and
#   + c_X (w - 1)' K (w - 1) / n^2            unweighted treatment / covariates
#
# With the distance-induced kernel k = -d (`kernel = "energy"`), HKH = -HDH, so
# the first term is the weighted squared distance covariance and the other two
# are the energy distances, i.e., this is exactly DCOWs (Sejdinovic et al., 2013).
# For a positive definite kernel, HKH o HLH is PSD (Schur product theorem), so the
# problem is convex without the double-centering trick needed for the energy
# kernel.
#
# Uses package internals, so run after devtools::load_all().

hsic_weights <- function(covs, treat, s.weights = NULL,
                         kernel = "gaussian", treat.kernel = kernel,
                         bw_scale = 1, treat.bw_scale = bw_scale,
                         gamma = 1, dimension.adj = TRUE, normalize = FALSE,
                         lambda = 1e-4, min.w = 1e-8,
                         eps = 1e-8, max_iter = 2e5L) {
  n <- length(treat)

  if (is.null(s.weights)) {
    s.weights <- rep.int(1, n)
  }

  s.weights <- s.weights * n / sum(s.weights)
  subset <- rep.int(TRUE, n)

  K <- .process_kernel(covs, s.weights, subset, kernel = kernel,
                       bw_scale = bw_scale)
  L <- .process_kernel(matrix(treat, ncol = 1L, dimnames = list(NULL, "treat")),
                       s.weights, subset, kernel = treat.kernel,
                       bw_scale = treat.bw_scale)

  # Double-centering: required for the HSIC term; for the energy kernel, also
  # used in the CFD terms to make them convex (it does not change the solution
  # because sum(w) is fixed)
  Kc <- .double_center(K)
  Lc <- .double_center(L)

  if (kernel == "energy") K <- Kc
  if (treat.kernel == "energy") L <- Lc

  # Optionally rescale each kernel by the norm of its centered version (the
  # "distance variance" analogue), which makes the objective invariant to
  # rescaling either kernel. The energy kernel has a natural unit (the scaled
  # covariates); the bounded kernels do not, and their centered versions are
  # much smaller, which shrinks the HSIC term relative to the CFD terms.
  if (normalize) {
    sK <- norm(Kc, "F") / n
    sL <- norm(Lc, "F") / n
    K <- K / sK
    Kc <- Kc / sK
    L <- L / sL
    Lc <- Lc / sL
  }

  c_A <- if (dimension.adj) 1 / (1 + sqrt(ncol(covs))) else .5
  c_X <- 1 - c_A

  c_A <- gamma * c_A
  c_X <- gamma * c_X

  sw_n <- s.weights / n

  P <- (Kc * Lc + c_A * L + c_X * K) * tcrossprod(sw_n)
  q <- -2 * (c_A * drop(s.weights %*% L) + c_X * drop(s.weights %*% K)) *
    s.weights / n^2

  diag(P) <- diag(P) + lambda * sw_n^2 / 2

  Amat <- cbind(diag(n), s.weights)
  lvec <- c(rep.int(min.w, n), n)
  uvec <- c(rep.int(Inf, n), n)

  opt <- osqp::solve_osqp(P = 2 * P, q = q, A = t(Amat), l = lvec, u = uvec,
                          pars = osqp::osqpSettings(verbose = FALSE,
                                                    eps_abs = eps,
                                                    eps_rel = eps,
                                                    max_iter = max_iter,
                                                    adaptive_rho_interval = 50L))

  w <- pmax(opt$x, 0)
  w[w < 1e-10] <- 0

  attr(w, "status") <- opt$info$status
  w
}

# ---- Balance diagnostics -----------------------------------------------------

# Weighted V-statistic HSIC with the centering done under the *weighted*
# distribution, i.e., the actual dependence in the weighted sample
whsic <- function(K, L, w) {
  p <- w / sum(w)
  Kp <- drop(K %*% p)
  Lp <- drop(L %*% p)
  Kc <- K - outer(Kp, rep(1, length(p))) - outer(rep(1, length(p)), Kp) +
    drop(p %*% Kp)
  Lc <- L - outer(Lp, rep(1, length(p))) - outer(rep(1, length(p)), Lp) +
    drop(p %*% Lp)
  drop(p %*% (Kc * Lc) %*% p)
}

# Normalized versions (a "kernel correlation" in [0, 1]); with K = -D and L = -D,
# this is the weighted distance correlation squared
wkcor <- function(K, L, w) {
  whsic(K, L, w) / sqrt(whsic(K, K, w) * whsic(L, L, w))
}

# MMD^2 between weighted and unweighted samples
wmmd <- function(K, w) {
  d <- w / sum(w) - 1 / length(w)
  drop(d %*% K %*% d)
}

gauss_K <- function(X) {
  X <- scale(as.matrix(X))
  D <- as.matrix(dist(X))
  exp(-D^2 / median(D[lower.tri(D)])^2)
}

dist_K <- function(X) {
  -as.matrix(dist(scale(as.matrix(X))))
}

ess <- function(w) sum(w)^2 / sum(w^2)

wcor_max <- function(covs, treat, w) {
  covs <- as.matrix(covs)
  max(abs(apply(covs, 2, function(x) cov.wt(cbind(x, treat), wt = w,
                                            cor = TRUE)$cor[1, 2])))
}
