# IPT for continuous treatments (Lee, Ma, & De Luna, 2025): trial notes

Status: trial implementation, 2026-11-30, **removed from the package source the same
day** after the simulation below (the user's decision). It lived in
`weightit2ipt.cont()` in `R/weightit2ipt.R`, reachable as
`weightit(A ~ X, method = "ipt")` with `"continuous"` added to
`.weightit_methods$ipt$treat_type`. The removed code is kept in
`_dev/weightit2ipt-cont-trial.R` (it was never committed). The sim script below still describes it, and it will not
run against the package without it. Simulation: `_dev/ipt-continuous-sim.R`, results in
`_dev/ipt-continuous-sim.rds`.

Paper: Lee, S., Ma, Y., & De Luna, X. (2025). Covariate balancing for causal inference
on categorical and continuous treatments. *Econometrics and Statistics*, 33, 304–329.
doi:10.1016/j.ecosta.2022.01.007 (Zotero `FH2PYPN5`; arXiv 2103.00527, read from the
LaTeX source). Equation numbers below are the arXiv source's.

## What the paper proposes for continuous treatments (Sec. 3)

A parametric model $\pi(a, x; \beta)$ for the conditional density of the treatment, and
basis functions $B(a, x)$ meant to span the outcome regression $m(a, x)$. $\beta$ is
chosen so that, at every $a$,

$$
\sum_i \left\{\frac{K_l(A_i - a)}{\pi(a, X_i; \beta)} - 1\right\} B(a, X_i) = 0
\qquad \text{(eq. 8)}
$$

which is overidentified (n x q equations at the observed $a = A_j$), so they minimize

$$
\sum_j \left\lVert \sum_i \left\{\frac{K_l(A_i - A_j)}{\pi(A_j, X_i; \beta)} - 1\right\} B(A_j, X_i) \right\rVert^2 \sum_i K_l(A_i - A_j)
\qquad \text{(eq. 9)}
$$

with $l \propto n^{-1/3}$ (condition C2 needs $n l^4 \to 0$, $n l^2 \to \infty$). The
dose-response function is then a kernel-weighted (local constant or local linear) IPW
estimator with a second bandwidth $h$. The robustness result (Theorem 3) is that the
estimator is consistent if either the GPS model is right or $m(a, \cdot)$ is in the span
of $B(a, \cdot)$ *and* the GPS model is rich enough for eq. 8 to have a solution
(condition C0). With a fixed-dimension parametric model C0 generally fails, so in
practice the second half of the double robustness is approximate.

Two things that simplify the WeightIt version:

- Any $B(a, x) = \sum_k g_k(a) h_k(x)$ gives, at a fixed $a$, conditions that are linear
  in the $h_k(X)$, so terms that depend only on $a$ (their $a, a^2, a^3$) or that
  interact $a$ with a covariate add nothing to the span at each $a$; they only reweight
  the evaluation points in eq. 9. So $B = (1, X)$, with `moments` and `int` as in the
  other balancing methods, covers it.
- The factor $\sum_i K_l(A_i - A_j)$ in eq. 9 is $n \hat f_A(A_j)$, a kernel estimate of
  the marginal density. That is the stabilization factor.

## What was implemented

The weights returned are $w_i = \hat f_A(A_i) / \pi(A_i, X_i; \hat\beta)$, with
$\hat f_A$ the Gaussian-kernel density estimate with the balancing bandwidth $l$, and
$\pi$ a normal linear model with parameters $(\log\sigma^2, \gamma)$, started at OLS.
$\hat\beta$ minimizes

$$
\sum_j \frac{v_j}{\hat f_A(a_j)} \left\lVert \frac1n \sum_i s_i \left\{K_l(A_i - a_j)\, w_i(\beta) - \hat f_A(a_j)\right\} C_i \right\rVert^2
$$

where $C_i$ is the intercept plus the standardized, SVD-rotated covariates (as in
`weightit2cbps.cont()`), $s_i$ are sampling weights, and the $a_j$ are the observed
treatment values ($v_j = s_j$) or, with more than `n.grid` (1000) units, a grid of
treatment quantiles ($v_j = 1$). Analytic gradient, BFGS; the gradient was checked
against `numDeriv::grad()` (max abs difference 6e-11).

Dividing each moment by $\hat f_A(a_j)$ gives the paper's eq. 8 except that the density
ratio is evaluated at $A_i$ instead of $a_j$ inside the kernel window. The difference is
$O(l^2)$, which is $o(n^{-1/2})$ under C2. Two reasons for the change:

- The balance that is targeted is that of the weights actually returned. At each $a$,
  the kernel-local weighted mean of the covariates is pushed to the full-sample mean,
  and the local mean weight to 1. At the true GPS the condition holds exactly in
  expectation (the paper's version has an $O(l^2)$ smoothing bias).
- $\pi$ is evaluated only at the $n$ observed pairs, not at all $n^2$ pairs
  $(A_j, X_i)$. The kernel matrix is fixed, so each objective evaluation is one
  $(m \times n)(n \times q)$ product. Any treatment model with a density and a score
  could be dropped in (e.g., the location-scale and count families in
  `R/glm_cont_families.R`).

The simulation fits the paper's eq. 9 literally (`fit_paper()` in the sim script) to
check that the change does not matter in practice.

Arguments: `moments`, `int`, `bw` (on the treatment's scale; default
$.9 \min(1, \text{IQR}/1.34)\, n^{-1/3}$ in SD units, Silverman's constant with the
undersmoothed rate), `n.grid`, `reltol`, `maxit`. `fit.obj` (with `include.obj = TRUE`)
is the `optim()` output plus `bw` and the OLS starting values `par_init`.

The multi-category half of the paper needed no code: the ATE branch of
`weightit2ipt.multi()` solves `SW * (A / p - 1) * X = 0` for each group, which is the
paper's eq. 4 with $B(k, X) = X$. The citation was added to `?method_ipt`.

## Simulation (`_dev/ipt-continuous-sim.R`, 200 replicates per cell)

Three designs, each with the outcome at a fixed treatment value linear in the
covariates (so $m(a, \cdot)$ is in the span of $B$):

- `normal`: the normal linear treatment model is correct.
- `hetero`: the treatment's residual SD is $\exp(.5 X_1)$, so the homoskedastic model
  is wrong.
- `beta`: the paper's own design ($A/20$ beta, the Kennedy et al. 2017 setup, with their
  linear outcome $m_2$), so the normal model is wrong.

The dose-response function is a weighted regression of Y on `ns(A, 4)`, compared to the
truth between the 10th and 90th percentiles of A. bias and rmse are integrated absolute
bias and RMSE, x 100, as in the paper. max_cor is the median over replicates of the
largest absolute weighted treatment-covariate correlation. s2_ratio is the fitted
residual variance over the MLE. `paper` is eq. 9 fit literally; `ipt_bw2` doubles the
default bandwidth.

| design | n | method | bias | rmse | ESS | max_cor | s2_ratio |
|---|---|---|---|---|---|---|---|
| normal | 500 | glm | 3.1 | 32.8 | 171 | .15 | 1 |
| normal | 500 | cbps | 3.1 | 32.9 | 126 | .03 | |
| normal | 500 | ipt | 12.4 | 21.6 | 355 | .21 | 1.24 |
| normal | 500 | paper | 12.6 | 21.6 | 358 | .22 | 1.24 |
| normal | 500 | ipt_bw2 | 9.1 | 21.1 | 285 | .17 | 1.13 |
| normal | 1000 | glm | 2.9 | 23.6 | 290 | .13 | 1 |
| normal | 1000 | cbps | 2.6 | 24.0 | 200 | .01 | |
| normal | 1000 | ipt | 11.4 | 17.7 | 647 | .19 | 1.20 |
| normal | 1000 | paper | 11.5 | 17.7 | 653 | .19 | 1.20 |
| normal | 1000 | ipt_bw2 | 7.8 | 16.4 | 506 | .14 | 1.11 |
| hetero | 500 | glm | 35.9 | 49.1 | 22 | .62 | 1 |
| hetero | 500 | cbps | 31.6 | 43.9 | 198 | .00 | |
| hetero | 500 | ipt | 28.4 | 34.0 | 384 | .23 | 2.00 |
| hetero | 500 | paper | 28.4 | 33.9 | 384 | .23 | 2.00 |
| hetero | 1000 | glm | 37.6 | 53.4 | 15 | .71 | 1 |
| hetero | 1000 | cbps | (one blowup) | | 327 | .00 | |
| hetero | 1000 | ipt | 29.4 | 33.5 | 727 | .22 | 2.24 |
| hetero | 1000 | paper | 29.4 | 33.5 | 727 | .23 | 2.24 |
| beta | 500 | glm | .18 | 3.99 | 342 | .06 | 1 |
| beta | 500 | cbps | .21 | 4.00 | 348 | .00 | |
| beta | 500 | ipt | .25 | 3.66 | 424 | .13 | 1.24 |
| beta | 1000 | glm | .40 | 2.87 | 687 | .05 | 1 |
| beta | 1000 | cbps | .45 | 2.89 | 701 | .00 | |
| beta | 1000 | ipt | .20 | 2.61 | 834 | .11 | 1.23 |
| beta | 1000 | paper | .20 | 2.61 | 835 | .11 | 1.23 |

(`ipt_bw2` rows for `hetero` and `beta` omitted; they sit between `ipt` and `glm`.)
1198 of 1200 replicates ran. The two failures (`hetero`, n = 500 rep 91 and n = 1000
rep 78) were CBPS returning all-zero weights, reproduced from the seeds; both IPT
fits in those replicates were fine. In `hetero`, n = 1000, CBPS also had one replicate
whose estimates blew up (mean bias 2.3e4 against a median-based 34), so its row is
dominated by that one.

### What the results say

- **The package version and the paper's literal eq. 9 are the same estimator in
  practice.** Across all 1198 replicates the largest pointwise difference between their
  estimated curves had a median of .0017 (95th percentile .014), and every summary
  agrees to the second or third digit. The $O(l^2)$ change in where the GPS is evaluated
  does not matter, and the package version is far cheaper.
- **The balancing fit systematically inflates the residual variance** (x 1.2 under the
  correct model, x 2 to 2.2 under heteroskedasticity) and the inflation barely shrinks
  from n = 500 to 1000. Flatter weights double the ESS relative to GLM and cut RMSE,
  but under the correct model the bias is four times GLM's (11 to 12 vs. 3) and does
  not fall with n, and treatment-covariate correlations are worse than with GLM.
  Doubling the bandwidth reduces both the inflation and the bias, which fits the
  explanation below.
- The cause, I believe, is the many-moment structure of eq. 9: the objective is a sum of
  squares of n x q noisy kernel-local moments, each with variance of order
  $1/(nl)$, and that variance falls as the weights flatten, so the minimizer trades
  balance for smaller moment noise. That term is $o(n^{-1/2})$ asymptotically, which is
  why the paper's theory does not see it, but it dominates at these sample sizes. It is
  a property of the paper's objective, not of this implementation.
- **The double robustness does not materialize with a fixed parametric GPS.** Under
  `hetero`, with the outcome linear in the covariates at every treatment value, IPT is
  less biased than GLM (29 vs. 37) and much less variable, but nowhere near consistent,
  and its bias does not fall with n. Theorem 3 needs condition C0 (eq. 8 solvable at
  every $a$), which a homoskedastic normal model cannot satisfy here.
- In the paper's own design the confounding is weak and every method is essentially
  unbiased; IPT has the smallest RMSE (2.61 vs. 2.87 at n = 1000), which is consistent
  with the paper's reported gains but comes from the same variance inflation.

## Dead end: removing the diagonal terms

Dropping each unit's own squared contribution from each $\lVert M_j\rVert^2$ makes it a
U-statistic, unbiased for the squared population moment, which should remove the pull
toward large $\sigma^2$. Implemented with an analytic gradient (checked), but the
objective is then unbounded below: the cross terms are linear in any single weight, so
the optimizer drove the objective to -3e38 with an ESS of 3. Removed from the code.

## Verdict and open questions

As implemented, I would not add it. It does not reliably balance (worse treatment-covariate
correlations than GLM, never mind CBPS), its bias under a correct model does not vanish at
practical sample sizes, and its advantage under misspecification is a partial one that
comes mostly from flattening the weights, which `bw` or trimming also do. Its RMSE gains
are real but are a bias-variance trade the user cannot see or control directly.

Things that might change that, in rough order of promise:

1. A richer GPS to meet C0: the location-scale model already in
   `R/glm_cont_families.R` would fit `hetero` exactly. That tests whether the method's
   robustness claim holds when C0 is plausible, and the implementation needs only a
   different density and score.
2. Fix the many-moment bias in a bounded way: continuously updated or two-step
   efficient GMM weighting of the moments, or reducing the n x q local moments to a
   fixed number by integrating them against a few smooth functions of $a$ (which turns
   it into a CBPS-like estimator with treatment-polynomial interactions).
3. Bandwidth: the default constant is mine, not the paper's (they use $3n^{-1/3}$ and
   $6n^{-1/3}$ on the raw treatment scale in their simulation and application, with a
   compact kernel). Larger bandwidths behaved better here.

If it is kept, still to do: a help section on `?method_ipt` (with `bw` and `n.grid` in
Additional Arguments), tests, a NEWS item, and a decision on M-estimation (the objective
is a V-statistic over unit pairs, so the usual stacked estimating equations do not apply
directly; the paper itself recommends the bootstrap). `rootSolve` is listed as needed for
`"ipt"` but the continuous version does not use it.
