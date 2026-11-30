# Location-scale CBPS with marginal balance: prototype notes (2026-11-30)

Goal (the user's): a single-step, just-identified balancing estimator for a continuous
treatment that, like CBPS, fits a model for the treatment, and, like entropy balancing
for continuous treatments, also keeps the marginal distributions of the treatment and
covariates at their unweighted values, with as many model coefficients as balance
conditions, so that M-estimation applies. Prototype in `_dev/cbps-ls-trial.R`
(`cbps_ls()`), simulation in `_dev/cbps-ls-sim.R` (results `.rds`). Nothing in the
package source was changed.

## The estimator

For a proper conditional density, the part of $\log w$ that depends only on $x$ is the
log normalizing constant of $f(a \mid x)$, and that is the only lever a model has on the
weighted covariate distribution. In the homoskedastic normal model of Fong et al. (2018)
it is $\mu(x)^2 / 2\sigma^2$, fixed by the mean coefficients, which are already paired
with decorrelation, so adding marginal conditions to that model over-identifies it.

The Gaussian location-scale model $A \mid X \sim N\{\mu(x), \sigma^2(x)\}$, with
$\mu(x) = x^{*\top}\beta$ and $\log\sigma^2(x) = x^{*\top}\delta$, has $2(p+1)$
coefficients, and $\tfrac12 \log\sigma^2(x)$ is a free linear term in $x$ in $\log w$.
With $w_i = \phi(A_i; \bar A, S^2) / \phi\{A_i; \mu(x_i), \sigma^2(x_i)\}$:

| coefficients | condition |
|---|---|
| $\beta$ ($p+1$) | $\sum_i w_i (A_i - \bar A)\, x_i^* = 0$ (mean of $A$ kept; $A$ decorrelated from $x$) |
| $\delta_0$ (1) | $\sum_i w_i \{(A_i - \bar A)^2 - S^2\} = 0$ (variance of $A$ kept) |
| $\delta_{1:p}$ ($p$) | `pair = "marginal"`: $\sum_i w_i (x_i - \bar x) = 0$; `pair = "association"`: $\sum_i w_i x_i \{(A_i - \bar A)^2 / S^2 - 1\} = 0$ (Yiu & Su, 2018, eq. 10) |

`variance = "constant"` drops $\delta_{1:p}$, giving Yiu & Su's eq. (9): the Fong et
al. conditions with $\sigma^2$ paired with the weighted marginal variance of $A$ (the
current `method = "cbps"` pairs it with the unweighted residual variance instead).

The marginal pairing has the same conditions as `method = "ebal"` with
`d.moments = 2`. At the true location-scale model the population conditions hold
whatever the true marginal of $A$, since any numerator with mean $\bar A$ and variance
$S^2$ makes the weighted $A$ follow the numerator, independent of $X$, with $X$'s
marginal unchanged.

The weights are invariant to affine transformations of $A$ and of the covariates, so
both are standardized with constants treated as fixed. $\bar A$, $S^2$, and $\bar x$
have their own estimating equations, stacked with the balance conditions in `Mparts`
(`btreat` = ($\bar A$, $S^2$, $\bar x$, $\beta$, $\delta$)).

## Solving

The system is nonconvex. `rootSolve::multiroot()` often hit a singular Jacobian, and
BFGS on the squared norm stalls near $10^{-5}$; Newton steps with a double-dogleg trust
region (`nleqslv`, prototype only) found exact roots (to $10^{-16}$) in 18 of 25
samples the first solver had "failed" on. The remaining failures stop with conditions
unmet by .02 to .12, i.e., probably no root.

Proportion of samples solved exactly, 40 samples per cell, $A = 1 + x^\top b +
\exp(h x_1) e$ (`_dev` scratch run, not saved):

| variant | $h = 0$, n = 500 / 2000 | $h = .25$ | $h = .5$ |
|---|---|---|---|
| location-scale, marginal | .83 / .98 | .80 / .98 | .50 / .73 |
| location-scale, association (Yiu & Su eq. 10) | .35 / .68 | .23 / .40 | .08 / .05 |
| homoskedastic (Yiu & Su eq. 9) | .88 / 1.00 | .88 / 1.00 | .38 / .63 |
| current `method = "cbps"` | .30 / .55 | .28 / .85 | .30 / .75 |

## A bug found along the way: M-estimation with an asymmetric Jacobian

`glm_weightit()` (`R/glm_weightit_helpers.R`, both the `Mparts` and `Mparts.list`
branches) adjusts the outcome score with
`psi_treat %*% .solve_hessian(-H_treat, t(H_out_treat))`, where `.gradient()` returns
the Jacobian with rows as equations and columns as parameters. The stacked influence
function needs `solve(-t(H_treat), t(H_out_treat))`; the two agree only when the
treatment Jacobian is symmetric. That holds for maximum likelihood Hessians, the
entropy balancing dual, and binary CBPS and IPT, which is why it has not shown up.

For the prototype on one sample, the coded formula gave an SE of .0873 and the
transposed one .0377, which matches a hand-built sandwich over the full stacked system
exactly (HC0: .0858). The prototype works around it by supplying the transposed
Jacobian as `hess_treat`.

Among existing methods with `Mparts`, only **multinomial CBPS with the ATE** has an
asymmetric Jacobian (relative asymmetry .43; every other method is symmetric to
numerical precision). On `lalonde`, `re78 ~ race`, its SEs are too large: 948 / 1236 /
1048 from `glm_weightit()` against 690 / 1118 / 743 correct (HC0 1004 / 1358 / 1077).
The bug is in 2.2.0.

**Fixed (2026-11-30):** `t(H_treat)` at the four places the correction is computed
(`.compute_vcov()` in `R/glm_weightit_helpers.R` and `estfun.glm_weightit()` in
`R/glm_weightit-methods.R`, each with a `Mparts` and a `Mparts.list` branch). Every
analytic `hess_treat` already uses the same orientation as `.gradient()`, which
`expect_M_parts_okay()` enforces, so none needed changing. Regression test
"M-estimation is correct when the weighting model's Jacobian is asymmetric" in
`tests/testthat/test-glm_weightit.R` (compares `vcov()` and `sandwich::sandwich()`
with a hand-built sandwich; fails on the old code); NEWS item added. The prototype no
longer supplies the transposed Jacobian as `hess_treat`.

## Simulation (`_dev/cbps-ls-sim.R`, 300 replicates per cell, all 2400 ran)

Designs, four covariates, $b = (.6, -.4, .3, .5)$: `normal` (location-scale model
correct, homoskedastic), `hetero` (SD $\exp(.35 x_1)$, model correct), `nonlin`
(quadratic and interaction terms in the mean, model wrong), `beta` (Lee et al.'s
design, model wrong). Outcome $Y = 1 + .5A + x^\top\gamma + .3 A x_1 + \varepsilon$, so
the weighted slope of $Y$ on $A$ targets .5 and is unbiased only with
$E_w[x_1] = 0$ and $\operatorname{Cov}_w(A^2, x_1) = 0$. `cor_A2` is the largest
weighted correlation between $(A - \bar A_w)^2$ and a covariate (median), `x_shift` the
largest weighted covariate mean shift in SD units (median). SEs are M-estimation
except for the current CBPS (HC0). n = 1000 shown; n = 500 has the same pattern.

| design | method | solved | bias | RMSE | ESS | cor_A2 | x_shift |
|---|---|---|---|---|---|---|---|
| normal | glm | | .044 | .135 | 290 | .10 | .08 |
| normal | cbps (current) | .37 | .017 | .080 | 192 | .11 | .10 |
| normal | ebal, `d.moments = 2` | | .005 | .069 | 307 | .12 | 0 |
| normal | **LS, marginal** | .93 | .006 | .078 | 178 | .11 | 0 |
| normal | LS, association | .55 | .005 | .101 | 118 | 0 | .24 |
| normal | homoskedastic (eq. 9) | .94 | .007 | .081 | 172 | .13 | .10 |
| hetero | glm_ls (ML) | | .151 | .192 | 316 | .13 | .11 |
| hetero | cbps (current) | .71 | .310 | .326 | 257 | .40 | .29 |
| hetero | ebal, `d.moments = 2` | | .235 | .246 | 435 | .44 | 0 |
| hetero | **LS, marginal** | .82 | .099 | .125 | 162 | .20 | 0 |
| hetero | LS, association | .12 | .056 | .130 | 154 | .05 | .22 |
| hetero | homoskedastic (eq. 9) | .85 | .266 | .277 | 303 | .36 | .21 |
| nonlin | glm | | -.924 | 1.116 | 93 | .20 | .84 |
| nonlin | cbps (current) | .92 | -.032 | .084 | 326 | .14 | .21 |
| nonlin | ebal, `d.moments = 2` | | .014 | .077 | 431 | .12 | 0 |
| nonlin | **LS, marginal** | .64 | .179 | .230 | 192 | .28 | 0 |
| nonlin | LS, association | .69 | -.076 | .106 | 198 | 0 | .28 |
| nonlin | homoskedastic (eq. 9) | .99 | -.013 | .091 | 309 | .15 | .21 |
| beta | ebal, `d.moments = 2` | | -.005 | .029 | 739 | .07 | 0 |
| beta | **LS, marginal** | .91 | -.009 | .036 | 640 | .09 | 0 |
| beta | cbps (current) | 1.00 | -.006 | .032 | 709 | .07 | .03 |

### What the results say

- **It works as designed.** Where it solves (64 to 93% of samples at n = 1000), the
  marginal pairing balances exactly what entropy balancing with `d.moments = 2` balances,
  from a proper location-scale density, in one just-identified step.
- **It is not a better estimator than entropy balancing here.** With the model correct
  and homoskedastic it matches EB on bias and RMSE but with about 60% of EB's ESS. With
  heteroskedasticity (model still correct) it is much less biased than EB, ML, and the
  current CBPS (.10 against .15 to .31), because its variance coefficients pick up some
  of the $A^2$-covariate association that EB leaves (cor_A2 .20 against .44). With a
  misspecified mean it is the worst of the balancing methods (bias .18): the variance
  coefficients, pushed to deliver marginal balance, distort the $A^2$-covariate
  association instead (.28).
- In this outcome design the bias is driven by $\operatorname{Cov}_w(A^2, x_1)$, which
  neither EB with `d.moments = 2` nor the marginal pairing targets. The association
  pairing (Yiu & Su eq. 10) removes it and has the least bias with heteroskedasticity,
  but solves too rarely (12 to 69%) to be usable as is.
- **Coverage is not informative in these designs.** M-estimation SEs undercover for
  every method that has them, GLM and EB included (median SE / SD .3 to .85), and the
  same holds for the prototype; the confounding is strong enough that the true weights
  have barely finite variance. A milder design is needed to test the prototype's SEs.
  The prototype's SE machinery itself checked out against a hand-built sandwich.
- **Yiu & Su's eq. (9) pairing is a cheap improvement to the current CBPS.** Pairing
  the residual variance with the weighted marginal variance of $A$ instead of the
  unweighted residual variance raised the solve rate from .37 to .94 (normal), .71 to
  .85 (hetero), and .92 to .99 (nonlin) at n = 1000, with similar bias and RMSE (lower
  ESS in the normal design, 172 against 192). It is the same estimator whenever the
  current one solves.

### Open questions

1. Is the low ESS relative to EB inherent? EB minimizes KL divergence subject to the
   constraints; the location-scale family has no such optimality, and the inverse
   density weights it produces are heavier-tailed.
2. Is there a family where the variance block serves marginal balance without
   distorting the $A^2$ association, or one large enough for both pairings (e.g., a
   third natural statistic)? Both pairings at once need $3p + 2$ conditions.
3. Whether to adopt the eq. (9) pairing in `method = "cbps"` for continuous
   treatments, independent of the rest of this.
