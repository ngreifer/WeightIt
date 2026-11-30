# CBPS with continuous treatments: all-zero weights (2026-11-30)

Found while simulating against a trial continuous IPT (`_dev/ipt-continuous-notes.md`):
`weightit(A ~ X, method = "cbps")` returned weights that were all exactly 0 in some
samples, and in others put essentially all the weight on one unit. Fixed in
`weightit2cbps.cont()` and the continuous branch of `weightitMSM2cbps()`
(`R/weightit2cbps.R`); NEWS item and `@note` on `?method_cbps` updated; regression test
"unsolvable conditions do not collapse continuous weights" in
`tests/testthat/test-method_cbps.R`. Present since `e61cdba` (2025-02-10), so in 2.1.0
and 2.2.0. The NEWS item is under a new development-version heading, because
`DESCRIPTION` had been bumped to 2.2.0.9000 (outside this session) by the time the
fix was done.

## Cause

The just-identified continuous CBPS had parameters
$(\log s^2, \mu_A, \log s_r^2, \gamma)$: the marginal variance and mean of the treatment
(the numerator density of the weights), the residual variance, and the regression
coefficients. It minimized the norm of the mean of the stacked moment conditions:
the two marginal moments, the residual-variance moment, and the balance moments
$s_i w_i A_i X_i$.

When the balance conditions have no exact solution, the optimizer is free to trade any
moment against any other. Shrinking the marginal variance $s^2$ makes the numerator
density, and so every weight, underflow to 0, which satisfies every balance moment
exactly and leaves only the marginal-variance moment unmet, at a cost of about 1 (the
treatment is standardized). With a badly misspecified treatment model the real fit
cannot do that well: in the failing sample below the objective at the GLM start was
162,795. A milder version of the same move puts the numerator's mass on a few units
with treatment values near the mean, which also balances trivially (all the weight on
one unit).

Example: heteroskedastic treatment, `A = 1 + X %*% c(.6, -.4, .3, .5) + exp(.5 * X1) * e`,
n = 1000, `set.seed(167)`: fitted $\log s^2 = -72.7$, every weight 0.

## Options compared

Old code against each option on the same data sets (200 homoskedastic at n = 500, 300
heteroskedastic at n = 1000, four covariates). The old fit failed to solve the balance
conditions exactly in 149 of 200 homoskedastic data sets and 102 of 300
heteroskedastic ones. Balance is the largest absolute weighted treatment-covariate
correlation, among the data sets the old fit did not solve.

| | where old solved | homoskedastic, unsolved: median max cor (old → new), ESS | heteroskedastic: all-zero or one-unit fits (old → new) |
|---|---|---|---|
| Fix the numerator mean and variance and the residual variance (all three closed form) | identical in 92%; a different exact root in 8% | .043 → .083, ESS 131 → 159 | 6 → 0 |
| **Fix the numerator mean and variance only (adopted)** | identical (max difference 1e-9) | .043 → .044, ESS 131 → 132 | 6 → 0 |

Fixing only the numerator keeps the old results wherever the old fit solved, and
essentially the old balance where it did not, because the residual variance stays a
free parameter that helps balance in the many unsolvable but benign samples. It is also
what Fong et al. (2018) describe, as the old `@note` said. MSM version, 100 data sets
with two continuous time points: identical where the old fit solved, and the 6 all-zero
fits in the heteroskedastic design are gone.

## Still open

The residual variance can make the same trade. Homoskedastic (correctly specified!)
sample, n = 500, `set.seed(79)`: the fitted residual variance is .42 against an actual
.52, giving up that moment, and one unit gets weight 840 (ESS 3, both before and after
this fix; GLM gives ESS 199). Fixing the residual variance as well (the first row
above) would prevent this but costs balance in the common unsolved case.
**Decision (the user's, 2026-11-30): leave the residual variance free.**

Separately worth knowing: the just-identified continuous CBPS failed to solve exactly in
75% of correctly specified homoskedastic samples at n = 500 with four covariates. Those
fits warn ("could not be solved"), so it is not silent, but it is far more common than
the help page's "for some samples" suggests.
