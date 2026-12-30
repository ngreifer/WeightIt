# CFD balancing for continuous treatments via the HSIC: prototype notes (2026-12-30)

Goal (the user's): extend `method = "cfd"` to continuous treatments the way DCOWs
(Huling, Greifer, and Chen, 2024) extend energy balancing: make the weighted HSIC between
the treatment and the covariates as small as possible, with penalties for the CFD between
the weighted and unweighted treatment and covariate distributions. Prototype in
`_dev/hsic-cont-trial.R` (`hsic_weights()` and diagnostics), simulation in
`_dev/hsic-cont-sim.R` (results `_dev/hsic-cont-sim.rds`, `_dev/hsic-cont-tune.rds`,
`_dev/hsic-cont-local.rds`, and `_dev/hsic-cont-mixed.rds`), and a binary-treatment
analogue in `_dev/cfd-binary-sim.R` (results `_dev/cfd-binary-sim.rds`).
Nothing in the package source was changed.

## The earlier attempt

There is no commit for it. It survives as `_dev/weightit2cfd.cont.R` in the
untracked-files parent of `stash@{0}` ("wip _dev before merge"; that commit is `ac38a85`,
July 2026): `git show ac38a85:_dev/weightit2cfd.cont.R`. It computes the kernels with
`.process_kernel()`, negates them, and feeds $-K$ and $-L$ into the DCOW code in place of
the distance matrices. That is the formulation below, so the earlier attempt was correct
as far as it went; it differs from the current `weightit2energy.cont()` only in predating
the double-centering rewrite and in dividing the `moments` constraints by $n - 1$.

## The formulation

With $K$ the covariate kernel matrix, $L$ the treatment kernel matrix, $H = I - 11^\top/n$,
$\tilde K = HKH$, $\tilde L = HLH$, minimize over $w \ge 0$ with $\sum_i w_i = n$

$$
\frac{1}{n^2} w^\top (\tilde K \circ \tilde L) w
+ \frac{c_A}{n^2} (w - 1)^\top L (w - 1)
+ \frac{c_X}{n^2} (w - 1)^\top K (w - 1).
$$

The first term is the weighted HSIC with the centering done under the unweighted sample,
as DCOWs do with the distance covariance; the other two are the squared MMDs (the CFDs)
between the weighted and unweighted marginals. Three facts make this exactly parallel to
DCOWs:

1. **DCOWs are a special case.** With the distance-induced kernel $k(x, y) = -\lVert x - y\rVert$
   (`kernel = "energy"`), $\tilde K \circ \tilde L$ is the product of the double-centered
   distance matrices and the MMDs are energy distances, so the objective is the DCOW
   objective (Sejdinovic et al., 2013, show distance covariance is the HSIC with
   distance-induced kernels). Checked: `hsic_weights(kernel = "energy")` reproduces
   `weightit(method = "energy")` to a maximum absolute difference of 2.5e-6, within the
   solver tolerance.
2. **The fixed centering works the same way.** Writing $\mu$ for kernel mean embeddings,
   the first term equals
   $\lVert (\mu^w_{XA} - \mu^w_X \otimes \mu^w_A) + (\mu^w_X - \mu_X) \otimes (\mu^w_A - \mu_A) \rVert^2$,
   the weighted HSIC plus a term that vanishes when the weighted marginals equal the
   unweighted ones, which is what the MMD penalties push toward. With characteristic
   kernels, the objective is 0 only if the weighted sample has independent treatment and
   covariates with unchanged marginals. This is the same argument as for DCOWs.
3. **Convexity is automatic.** For positive definite kernels, $\tilde K \circ \tilde L$ is
   PSD by the Schur product theorem and $K$, $L$ are PSD, so no double-centering trick is
   needed (the energy kernel still needs it in the MMD terms, as in the package now).

So the extension is as straightforward *mathematically* as DCOWs. It is not a drop-in in
practice, for the three reasons below.

## Why it does not balance as expected out of the box

### 1. The weights on the three terms are calibrated to distances

The DCOW weights $c_A = 1 / (1 + \sqrt p)$, $c_X = 1 - c_A$ (`dimension.adj`) assume all
three terms are in the units of the (scaled) distances. Centered bounded kernels are much
smaller: for one sample ($n = 300$, $p = 4$), $\lVert\tilde K\rVert_F / n$ was 0.70
(energy) against 0.18 (Gaussian) for the covariates and 0.60 against 0.31 for the
treatment, and the unweighted HSIC was 11 times smaller for the Gaussian kernel. The HSIC
term is a product of the two and shrinks quadratically, while each MMD term shrinks
linearly, so the penalties dominate. With the DCOW weights, the Gaussian version kept the
marginals almost exactly (Gaussian MMD of the treatment about 1e-4) and left the
dependence where DCOWs did on the Gaussian HSIC, with worse correlations and distance
correlation.

The prototype's `normalize = TRUE` divides each kernel by $\lVert\tilde K\rVert_F / n$,
which makes the objective invariant to rescaling either kernel (the analogue of turning
covariances into correlations). That helps (Gaussian HSIC correlation below DCOWs'), but
the right relative weight remains a tuning choice: `gamma = .1` (multiplying both
penalties) balanced much better and distorted the treatment's marginal distribution 2.5 to
3 times more than DCOWs, as measured by the energy distance.

### 2. There is a bandwidth, and it controls everything

The energy kernel has no tuning parameter: the distance is homogeneous in the scaled
covariates. The bounded kernels need bandwidths for both $X$ and $A$, and the median
heuristic is a default, not a principle. In the tuning run, halving the Gaussian
bandwidth gave high ESS and poor balance (max weighted correlation 0.29 to 0.40), and
doubling it gave near-exact linear balance with an ESS of 40 to 70 of 500.

### 3. Bounded kernels give sparse weights

At comparable or worse balance, the Gaussian and Matérn versions had about half the ESS
of DCOWs, and gave zero weight to about half of the units (DCOWs: 15 to 30%). Neither
`gamma` nor normalization changed this much; the bandwidth did. The reason is the
spectrum of the centered kernel matrix. For one sample ($n = 500$, $p = 6$), the number of
eigenvalues above 1% of the largest was 248 (Laplace), 114 (energy), 75 (Gaussian), 51
(Matérn), and 27 (Gaussian, twice the bandwidth). ESS falls in roughly the same order. A
quadratic form with few non-negligible directions leaves the objective nearly flat in all
others, so the solution goes to the boundary $w_i = 0$. The energy kernel's slowly
decaying spectrum acts as an implicit penalty on concentrating the weights that the
Gaussian kernel lacks.

An explicit ridge restores ESS, but the package's `lambda` is negligible on the scale of
the normalized objective. ESS reached DCOW levels only with `lambda = 10` (at
$n = 500$), and at matched ESS the Gaussian weights did not balance better than DCOWs
with the same ridge.

## Simulation

`_dev/hsic-cont-sim.R`: $n = 500$, six standard normal covariates, 200 replications for
each of three treatment models: linear; nonlinear ($x_1 + x_2^2/2 + \sin 2x_3 + x_4x_5/2$);
and heteroskedastic (variance depending on $x_3$). The outcome is
$Y = A + A x_1/2 + x_1 + x_2^2/2 + \sin 2x_3 + x_4x_5/2 + x_6 + u$, with an average
derivative of 1, estimated by the weighted slope of $Y$ on $A$. All 4,800 fits solved.
Means over replications (maxcorF is the largest weighted correlation with the covariates,
their squares, $\sin 2x_3$, and $x_4x_5$; dCor2 is the squared weighted distance
correlation; gHSICcor is the normalized weighted Gaussian HSIC, with centering under the
weights in both):

| DGP | method | ESS | maxcorF | dCor2 | gHSICcor | bias | RMSE |
|---|---|---|---|---|---|---|---|
| linear | unweighted | 500 | .435 | .184 | .122 | .426 | .434 |
| linear | DCOW | 246 | .080 | .018 | .010 | .060 | .101 |
| linear | Gaussian, DCOW weights | 134 | .168 | .039 | .011 | .133 | .163 |
| linear | Gaussian, normalized | 135 | .131 | .030 | .007 | .102 | .137 |
| linear | Gaussian, normalized, gamma .1 | 143 | .061 | .020 | .003 | .034 | .100 |
| linear | Matérn, normalized | 151 | .073 | .023 | .009 | .042 | .098 |
| linear | Laplace, normalized | 311 | .171 | .029 | .012 | .155 | .172 |
| nonlin | unweighted | 500 | .552 | .148 | .110 | .776 | .779 |
| nonlin | DCOW | 266 | .401 | .019 | .012 | .432 | .435 |
| nonlin | Gaussian, DCOW weights | 133 | .419 | .036 | .012 | .475 | .480 |
| nonlin | Gaussian, normalized | 132 | .388 | .029 | .008 | .413 | .418 |
| nonlin | Gaussian, normalized, gamma .1 | 131 | .303 | .022 | .003 | .292 | .300 |
| nonlin | Matérn, normalized | 151 | .408 | .024 | .010 | .356 | .361 |
| nonlin | Laplace, normalized | 298 | .287 | .029 | .016 | .488 | .491 |
| hetero | unweighted | 500 | .545 | .236 | .174 | .278 | .289 |
| hetero | DCOW | 202 | .124 | .029 | .020 | .065 | .094 |
| hetero | Gaussian, DCOW weights | 95 | .267 | .064 | .025 | .133 | .158 |
| hetero | Gaussian, normalized | 93 | .202 | .046 | .014 | .107 | .136 |
| hetero | Gaussian, normalized, gamma .1 | 100 | .082 | .030 | .006 | .048 | .099 |
| hetero | Matérn, normalized | 99 | .109 | .037 | .017 | .055 | .096 |
| hetero | Laplace, normalized | 265 | .246 | .045 | .027 | .137 | .150 |

The energy kernel with `normalize = TRUE` (not shown) was close to DCOWs, with slightly
better balance and bias and somewhat more distortion of the treatment's marginal.
The tuning run (`HSIC_SET=tune`, 50 replications, `_dev/hsic-cont-tune.rds`) gives the
bandwidth and `lambda` results quoted above.

Summary: with the DCOW weights carried over, the Gaussian version is worse than DCOWs on
every balance measure but its own and on bias, at half the ESS. Tuned (normalized,
`gamma = .1`), it reaches the lowest Gaussian HSIC and the lowest bias in the nonlinear
design (.29 against .43), with RMSE about equal to DCOWs' elsewhere, still at about half
the ESS. In none of these designs does it improve on DCOWs at matched ESS.

## Local confounding

`HSIC_SET=local` in `_dev/hsic-cont-sim.R` (results `_dev/hsic-cont-local.rds`, 200
replications each, all 4,400 fits solved) uses two designs where confounding runs through
features the energy kernel should underweight: $A = h(x) + x_3/2 + e$ and
$Y = A + Ax_1/2 + 2h(x) + x_3 + x_6 + u$, with

- **freq**: $h(x) = \sin 3x_1 + \sin 3x_2$, which is nearly uncorrelated with the
  covariates and their squares (correlation .035 with $x_1$, 0 with $x_1^2$);
- **bump**: $h(x) = 3\exp\{-2(x_1^2 + x_2^2)\}$, which is partly quadratic
  (correlation $-.43$ with $x_1^2$).

`cor_g` is the weighted correlation between $A$ and the outcome's covariate part
$2h(x) + x_3 + x_6$, which is what drives the bias of the slope. The DCOW reference used
the working-tree `R/weightit2energy.R` at the time, which another session was editing.

| DGP | method | ESS | zero w | cor_g | gHSICcor | edA | bias | RMSE |
|---|---|---|---|---|---|---|---|---|
| freq | unweighted | 500 | 0 | .682 | .037 | 0 | 1.116 | 1.119 |
| freq | DCOW | 393 | .01 | .607 | .005 | .001 | .971 | .973 |
| freq | energy, normalized, gamma .1 | 362 | .04 | .530 | .003 | .018 | .954 | .956 |
| freq | Gaussian, normalized | 219 | .29 | .618 | .002 | .001 | .976 | .979 |
| freq | Gaussian, normalized, gamma .1 | 202 | .32 | .582 | .001 | .004 | .962 | .966 |
| freq | Gaussian, bw .5, gamma .1 | 325 | .07 | .571 | .005 | .014 | .999 | 1.002 |
| freq | Gaussian, bw .25, gamma .1 | 485 | 0 | .651 | .029 | .002 | 1.104 | 1.107 |
| freq | Matérn, normalized, gamma .1 | 266 | .20 | .565 | .002 | .004 | .915 | .918 |
| freq | Laplace, normalized | 361 | .06 | .517 | .006 | .003 | .776 | .779 |
| freq | Laplace, normalized, gamma .1 | 326 | .09 | .411 | .004 | .025 | .694 | .697 |
| bump | unweighted | 500 | 0 | .606 | .052 | 0 | .942 | .945 |
| bump | DCOW | 348 | .04 | .386 | .007 | .002 | .578 | .582 |
| bump | energy, normalized, gamma .1 | 324 | .09 | .277 | .004 | .027 | .486 | .492 |
| bump | Gaussian, normalized | 188 | .36 | .354 | .004 | .001 | .512 | .518 |
| bump | Gaussian, normalized, gamma .1 | 175 | .38 | .273 | .002 | .009 | .417 | .426 |
| bump | Gaussian, bw .5, gamma .1 | 301 | .09 | .381 | .007 | .021 | .637 | .642 |
| bump | Gaussian, bw .25, gamma .1 | 484 | 0 | .563 | .041 | .003 | .907 | .909 |
| bump | Matérn, normalized, gamma .1 | 223 | .28 | .266 | .003 | .008 | .404 | .412 |
| bump | Laplace, normalized | 346 | .07 | .363 | .007 | .004 | .538 | .542 |
| bump | Laplace, normalized, gamma .1 | 318 | .10 | .258 | .004 | .027 | .434 | .441 |

What this shows:

1. **The Gaussian kernel is the worst choice for local confounding, not the best.** In
   freq it did no better than DCOWs at any setting, and in bump it beat DCOWs only with
   `gamma = .1` and half the ESS. The bandwidth is set by the median distance in all six
   dimensions (about 3.3 standard deviations), and the Gaussian kernel's spectrum decays
   like $\exp(-\omega^2 \sigma^2 / 4)$, so a frequency-3 feature in one coordinate is
   weighted by about $e^{-25}$: the HSIC cannot see it. Narrowing the bandwidth enough to
   see it makes the kernel near 0 for almost every pair in six dimensions, so the HSIC
   carries no information and the weights stay near uniform (bandwidth .25: ESS 485,
   bias barely moved). An isotropic bandwidth cannot be local in two coordinates and
   global in the other four.
2. **The Laplace kernel is the one that helps.** Its spectrum has polynomial tails
   ($1/(1 + \omega^2 \sigma^2)$ per coordinate; about .002 at frequency 3 here,
   against $e^{-25}$), so it keeps high-frequency content whatever the
   bandwidth, and it is a product of univariate kernels, which suits features in single
   coordinates. At matched ESS it beat DCOWs in both designs: freq, .776 against .954
   (ESS 361 vs. 362, energy with `gamma = .1`); bump, .538 against .578 (ESS 346 vs.
   348). It also has DCOW-like ESS and few zero weights. In the smooth designs it was the
   worst of the kernels on balance and bias (linear: bias .155 against .060 for DCOWs).
3. **Part of every gain is the penalty, not the kernel.** DCOWs with `gamma = .1` close
   about half of the bump gap between DCOWs and the best bounded kernel (.578 to
   .486 against .404), with more distortion of the treatment's marginal, as for every
   `gamma = .1` fit.
4. **Nothing removes the freq confounding.** The best bias was .69 of an unweighted 1.12.
   Global-distance balance with $n = 500$ and six covariates has little power against a
   frequency-3 feature.

So the verdict from the smooth designs stands for the Gaussian kernel, which is the
default for `method = "cfd"`. The case for the extension, if there is one, rests on rough
kernels (Laplace, possibly Matérn 1/2) for local confounding, traded against worse
balance when confounding is smooth.

## Is it dCov, or the kernels? Binary and mixed-kernel experiments

The results above looked like the Gaussian kernel was uniformly worse than the energy
kernel, which is not the user's experience with binary treatments. Two experiments
separate the explanations. Both used the working-tree energy and CFD code, which another
session was editing.

### Binary treatments

`_dev/cfd-binary-sim.R` (results `_dev/cfd-binary-sim.rds`, 200 replications, all 4,800
fits solved) uses the same covariates and confounding functions in a logistic propensity
score (linear, nonlin, freq, bump), with $Y = T + Tx_1/2 + g(x) + u$ (ATE 1),
`weightit(estimand = "ATE")` with `method = "energy"` and with `method = "cfd"`, and
the weighted difference in means. `kernel = "energy"` reproduced `method = "energy"`
exactly. ESS is the sum over the two groups.

| DGP | method | ESS | zero w | bias | RMSE |
|---|---|---|---|---|---|
| linear | energy | 361 | .01 | .027 | .127 |
| linear | CFD, Gaussian | 171 | .40 | .048 | .170 |
| linear | CFD, Matérn | 267 | .15 | .025 | .139 |
| linear | CFD, Laplace | 335 | .07 | .060 | .135 |
| nonlin | energy | 334 | .03 | .359 | .379 |
| nonlin | CFD, Gaussian | 154 | .44 | .182 | .247 |
| nonlin | CFD, Matérn | 238 | .22 | .212 | .251 |
| nonlin | CFD, Laplace | 298 | .12 | .258 | .284 |
| freq | energy | 410 | .00 | 1.380 | 1.393 |
| freq | CFD, Gaussian | 200 | .35 | 1.278 | 1.305 |
| freq | CFD, Matérn | 316 | .12 | 1.230 | 1.247 |
| freq | CFD, Laplace | 334 | .09 | .392 | .410 |
| bump | energy | 389 | .01 | .441 | .460 |
| bump | CFD, Gaussian | 190 | .36 | .242 | .311 |
| bump | CFD, Matérn | 298 | .14 | .311 | .344 |
| bump | CFD, Laplace | 345 | .07 | .256 | .288 |

The low ESS and sparse weights are a property of the Gaussian kernel, not of the HSIC: the
binary Gaussian CFD weights also have half the ESS of energy balancing and give zero weight
to about 40% of the units. With a binary treatment, though, the trade pays: the Gaussian
kernel halves the bias of energy balancing in nonlin and bump and has lower RMSE there,
losing only in the linear design. Laplace is again the kernel for freq (bias .39 against
1.38). This matches the user's experience that energy balancing does not dominate the
other kernels for binary treatments.

### Mixed kernels for continuous treatments

`HSIC_SET=mixed` in `_dev/hsic-cont-sim.R` (results `_dev/hsic-cont-mixed.rds`, all five
designs, 200 replications, all 11,000 fits solved) crosses the covariate kernel with the
treatment kernel, all normalized with `gamma = 1`. It also adds a second outcome with a
quadratic dose-response function, $Y_2 = A^2/4 + g(x) + u$, whose estimate is the
quadratic coefficient of a weighted regression on $A$ and $A^2$ (truth 1/4). The
datasets of the first three designs are the same as in the main run (the DCOW results
match it exactly).

Slope bias (ESS in parentheses):

| covariate kernel | treatment kernel | linear | nonlin | hetero | freq | bump |
|---|---|---|---|---|---|---|
| energy (DCOW, unnormalized) | energy | .060 (246) | .432 (266) | .065 (202) | .972 (395) | .572 (347) |
| energy | energy | .051 (252) | .413 (265) | .058 (204) | .967 (390) | .553 (342) |
| energy | Gaussian | .103 (259) | .473 (269) | .098 (196) | .980 (389) | .607 (346) |
| Gaussian | Gaussian | .102 (135) | .413 (132) | .107 (93) | .983 (218) | .512 (187) |
| Gaussian | energy | .062 (165) | .362 (164) | .076 (118) | .980 (286) | .477 (237) |
| Laplace | Laplace | .155 (311) | .488 (298) | .137 (265) | .774 (362) | .532 (346) |
| Laplace | energy | .093 (277) | .382 (261) | .094 (233) | .642 (328) | .415 (316) |
| Matérn | energy | .031 (176) | .360 (181) | .047 (128) | .958 (311) | .493 (260) |

1. **The treatment kernel is the explanation.** With the covariate kernel held fixed,
   replacing a bounded treatment kernel with the distance kernel lowered the slope bias in
   every design and for every covariate kernel (15 of 15 comparisons, though negligibly in
   freq with the Gaussian covariate kernel), and raised the ESS
   by about a quarter with the Gaussian covariate kernel. Replacing the distance kernel
   on the treatment with the Gaussian raised the bias in all five designs at the same
   ESS.
2. **With the distance kernel on the treatment, the binary pattern returns.** A Gaussian
   covariate kernel then trades ESS (about two-thirds of DCOWs') for lower bias in the
   nonlinear designs (nonlin .36 against .43, bump .48 against .57) and about equal bias
   in the linear and heteroskedastic ones, which is what it does with a binary treatment.
   The Laplace covariate kernel keeps DCOW-like ESS and improves on DCOWs in the local
   designs (freq .64 against .97, bump .42 against .57), losing in the linear and
   heteroskedastic ones. Matérn with the distance treatment kernel had the lowest bias of
   the `gamma = 1` fits in three of five designs.
3. **Why.** In one dimension, the double-centered distance kernel puts 53% of its trace in
   a single component that is 95% linear in $A$ (`R^2` on $A$); the Gaussian puts 43% in
   a component that is 65% linear and 31% in a second, roughly quadratic, one. dCov
   therefore spends most of its effort on dependence between the covariates and $A$
   itself, and the bounded treatment kernels spread it over nonlinear functions of $A$.
   Distance kernels are homogeneous, so this holds at every scale with no bandwidth; the
   binary case has no treatment kernel, so the property cannot show there.
4. **The flip side.** For the quadratic dose-response, the Gaussian treatment kernel was
   modestly better: with the energy covariate kernel, RMSE of the quadratic coefficient
   .034 against .045 (linear), .027 against .031 (freq), .135 against .146 (bump), and
   equal elsewhere. The treatment kernel chooses which features of the dose-response
   function the weights protect, and the distance kernel favors the linear one. A
   strongly nonlinear dose-response is where a bounded treatment kernel could pay off.

So the answer to "is this a property of dCov?" is: of the distance kernel on the
treatment, which dCov uses and the binary case lacks. The HSIC extension worth having, if
any, keeps the distance kernel for the treatment and puts the CFD kernel on the
covariates. It still needs the kernel normalization and a penalty weight, since the
covariate kernel is bounded.

## Open questions

- Should a continuous `method = "cfd"` use the distance kernel on the treatment by
  default, with the CFD kernel only on the covariates? In the mixed-kernel run, that
  reproduced the binary trade-offs; a separate treatment kernel could be an option for
  dose-response functions far from linear.

- Is the Laplace kernel's advantage in local designs worth its loss in smooth ones, and is
  there a kernel that does both (e.g., a sum of the energy and Laplace kernels, which is
  still characteristic and convex)?
- Is there a principled default for the relative weights (`gamma`) once the kernels are
  normalized? DCOWs' `dimension.adj` has a derivation for distances; nothing here carries
  it over.
- Bandwidth for the treatment kernel: median heuristic, or something tied to the
  smoothness of the dose-response function?
- A default ridge on the scale of the normalized objective, since `lambda = 1e-4` does
  nothing here. Without one, about half the units get zero weight.
- Package details if it goes ahead: `kernel = "t"` uses random features, so its weights
  would depend on the seed; the `moments` and `d.moments` constraints from
  `weightit2energy.cont()` carry over unchanged.

The checkpoint directory `_dev/hsic-cont-sim-parts/` can be deleted.
