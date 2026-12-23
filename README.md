# apexog

**Sensitivity analysis for the Average Partial Effect (APE) and Average Interaction Effect (AIE) in a control-function probit, under plausibly-exogenous instruments.**

**Website: <https://jespernwulff.github.io/apexog/>** — getting started in Stata and in R, guides to the options, and this command's help file. The R package of the same name, [jespernwulff/apexog](https://github.com/jespernwulff/apexog), gives the same results.

`apexog` implements the method of Taylor & Wulff (2026), [arXiv:2611.23438](https://arxiv.org/abs/2611.23438), which extends Conley, Hansen & Rossi's (2012) "Plausibly Exogenous" framework — originally implemented for `ivregress 2sls` in Damian Clarke's [`plausexog`](https://github.com/damiancclarke/plausexog) — to nonlinear control-function settings (Stata's `cfprobit`).  It answers the question:

> *How much exclusion-restriction violation γ ≠ 0 would it take to bring the APE (or AIE) down to zero, or to lose significance?*

Inference uses the closed-form **two-step influence function** of the effect, computed in Mata: the Murphy-Topel sandwich for the probit coefficients plus the effect's direct dependence on the estimated first stage through the control function. At γ = 0 the point estimate matches `cfprobit` + `margins, dydx()` to numerical precision (with a fractional-probit first stage the coefficients match, but `cfprobit`'s post-estimation APE rebuilds the control function differently); the standard error differs from that benchmark by the direct term (about 1%), which `margins` omits because it treats the stored control function as a fixed regressor.

---

## Installation

```stata
net install apexog, from("https://raw.githubusercontent.com/jespernwulff/stata-apexog/main/")
```

`apexog` requires **Stata 18** or later. **StataNow is not required**: apexog implements the control-function probit directly (`regress`/`probit`/`fracreg`/`poisson` plus Mata) and never calls `cfprobit` at runtime — the `cfprobit` comparisons live only in the validation suite.

To uninstall:

```stata
ado uninstall apexog
```

---

## Quick example

```stata
* simulate a control-function probit DGP
clear
set seed 12345
set obs 5000
gen double X     = rnormal()
gen double Zinst = rnormal()
gen double u     = rnormal()
gen double e     = 0.5*u + sqrt(1-0.5^2)*rnormal()
gen double d     = 0.8*Zinst + 0.4*X + u             // d is endog (corr(u,e)=0.5)
gen byte    y     = (-0.2 + 0.4*X + 0.5*d + e) > 0

* APE of d, with the exclusion restriction allowed to flex over gamma in [-0.3, 0.3]
apexog uci y X (c.d = Zinst), gmin(-0.3) gmax(0.3) grid(11) target(c.d)
```

You'll get a `Baseline (gamma = 0)` row (the cfprobit-style APE), followed by the **Union-of-CIs bounds** for the APE across the assumed γ range.

For the **Average Interaction Effect** of the treatment `d` and the moderator `X`, list the instrument interacted with the moderator in the treatment's clause. The product `d×X` is endogenous because `d` is. The control function for `d` covers it, so it needs no instrument of its own (Wooldridge 2015, *Journal of Human Resources*, pp. 428–429, 437), but that control function is right only if the first stage of `d` lets the instrument's effect differ with `X`. Leaving `c.Zinst#c.X` out biases the AIE whenever it does. Here the violation is put on `Zinst` alone:

```stata
apexog uci y X (c.d = Zinst c.Zinst#c.X), gmin(-0.3 0) gmax(0.3 0) grid(11) target(c.d#c.X)
```

The `i.` / `c.` prefixes drive both the first-stage default (`(i.d=...)` → `firststage(probit)`) and the AIE formula choice:

- `target(c.X#c.Z)` — cts × cts (cross-partial)
- `target(c.X#i.d)` — cts × binary (firstdiff in the binary)
- `target(i.X#i.d)` — binary × binary (2nd discrete difference)

Alternatively, as in `cfprobit` / `plausexog`, declare the interaction as a *second endogenous regressor* with a first stage of its own. It then needs at least as many instruments as endogenous regressors, typically the base instruments and their moderator interactions; the control-function product (`cfinteract`) is added automatically, and the AIE is reported on the probability scale:

```stata
apexog uci y X (c.d c.d#c.X = Zinst c.Zinst#c.X), target(c.d#c.X) gmin(-0.3 0) gmax(0.3 0) grid(11)
```

For a **0/1 treatment**, the recursive bivariate probit models the treatment jointly with the outcome (v0.22.0). The treatment stands alone in its clause, the moderator is a control, and the interacted instrument enters the treatment equation:

```stata
gen byte db = (0.8*Zinst + 0.4*X + u) > 0
gen byte yb = (-0.2 + 0.4*X + 0.5*db + 0.3*X*db + e) > 0
apexog uci yb X (db = Zinst c.Zinst#c.X), firststage(biprobit) target(i.db#c.X) gmin(-0.1 0) gmax(0.1 0) grid(11)
```

Factor-variable instruments (e.g. `dummy##c.eldisadv`) are supported: they are expanded and cleaned to full rank (base levels, the moderator main effect, and bare-vs-factor duplicates are dropped) so the Murphy-Topel variance is well-defined. A single `gmin`/`gmax`/`mu`/`omega` value is broadcast to all instruments.

---

## Features

- **Methods**: `uci` (Union of Confidence Intervals over a γ grid) and `ltz` (Local-to-Zero Monte Carlo). The LTZ interval convolves the estimator's sampling noise with the γ prior per draw (`APE*_i = APE_i + SE_i·ε_i` — the simulation analog of `plausexog`'s analytic `V + AΩA′`, the local-to-zero approximation of CHR 2012); the prior-only spread of the point APEs is also reported, as a sensitivity band (v0.14.0).
- **First stages**: `linear`, `probit`, `fprobit`, `poisson` — one per endogenous regressor, or one shared. The `probit`/`fprobit`/`poisson` first stages use Wooldridge's generalized-residual control function, which is consistent under his sufficiency assumption and only approximate under joint normality; for a single 0/1 treatment, `firststage(biprobit)` fits the recursive bivariate probit instead, exact under joint normality, with an MLE delta-method SE (v0.19.0). Since v0.22.0 `firststage(biprobit)` also takes an AIE target: the 0/1 treatment interacted with one exogenous moderator, binary or continuous — `(d = z c.z#c.m), firststage(biprobit) target(i.d#i.m)` with `m` among the controls. The product enters the outcome equation only, and the result equals `biprobit` + `margins`. The joint model uses one error correlation and one treatment equation for both moderator values, which is an identifying restriction of its own. Since v0.21.1 the `fprobit` first-stage weight uses the formula for a fractional regressor (earlier versions used the binary-probit identity, valid only for a 0/1 regressor); point estimates are unchanged and the mean `fprobit` standard error moves by at most about 3%, in either direction, in the validation design.
- **Multiple endogenous regressors** with per-endog instrument sets (multi-clause syntax `(d1 = Z1 Z2)(d2 = Z2 Z3)`).
- **Target selection** via `target()`:
  - `target(d)`, `target(c.d)` — APE for that endog
  - `target(d1 d2)` — APE for both
  - `target(c.X#i.d)` — AIE for the interaction (prefixes drive the formula)
- **Endogenous-interaction AIE**: keep the treatment alone in its clause with the moderator-interacted instruments listed, `(c.d = z c.z#c.X)`, so that its control function covers the product; or declare the treatment × moderator interaction as a second instrumented endogenous regressor — `(c.d c.d#c.X = z c.z#c.X)` with `target(c.d#c.X)` — with the control-function product (`cfinteract`) added automatically. The second form reproduces the `cfprobit` fit, and its AIE equals `ginteff` on the manually decomposed probit to eleven decimals.
- **Factor-variable instruments** are expanded and cleaned to full rank (base/collinear terms dropped); a single `gmin`/`gmax`/`mu`/`omega` value broadcasts to all instruments.
- **Auto-detection** of binary endogenous regressors → discrete-change APE. With a linear first stage such a fit is a descriptive contrast, not a causal estimate, and the results header says so (v0.21.2); use `firststage(biprobit)` or `firststage(probit)` when a causal reading is intended.
- **LTZ priors**: Gaussian via `mu()` + `omega()`, or non-Gaussian via `distribution(normal | uniform | chi2 | t | gamma | poisson | special)`.
- **Gamma units**: γ enters as an offset on the probit-index scale; `gunits(latent|pr|structural)` says which of the three elicitation scales your numbers live on. `gunits(pr)` takes **probability points** (the instrument's direct effect on Pr(y=1), the scale of `plausexog` run on a binary outcome; divided internally by m̂ = mean φ(η̂) from the baseline fit). `gunits(structural)` takes **structural-latent units** (total error variance 1, the scale simulation DGPs and textbook latent-variable models are written on; divided by σ̃ = (1 + b_cf′ V̂(ĉ) b_cf)^(−1/2), estimated from the control-function coefficients). Feeding a structural-units prior unrescaled costs coverage (with a wide Gaussian prior it approaches 2Φ(zσ̃)−1 instead of 1−α). Both factors are printed in the header and returned in `e(mphi)` / `e(stilde)` (v0.15.0, v0.17.0). The σ̃ conversion is derived for a linear first stage; with a `probit`, `fprobit`, or `poisson` first stage `gunits(structural)` prints a warning line (v0.19.1). Since v0.21.2 the header also states that the conversion uses the baseline σ̃, which is exact only at γ = 0, and, for one continuous endogenous regressor with one instrument and a linear first stage, prints the limit |π_z|/σ_v below which a structural value has a unique index-scale counterpart (stored in `e(gs_max)`), with a warning when the `uci` box or the `ltz` prior draws reach it.
- **Exact probability scale** (v0.20.0): `gunits(pr)` converts the values you type to first order, but every refit also reports the **exact** probability-scale value of each instrument's violation — the average change in Pr(y=1) when a 0/1 instrument switches on, or the average derivative for a continuous one, from the refitted model. `uci` stores it in `e(grid_pr)` and prints the exact range beside each γ range (with `gunits(pr) graph` the x-axis is the exact scale); `ltz` stores the draws in `e(gamma_sim)` and their exact values in `e(gamma_pr_sim)`. On an outcome near 0 or 1 the two can differ by about 10% for a large violation; with a linear first stage, a continuous instrument and an exactly identified model they coincide.
- **Inference**: two-step influence function of the effect (Murphy-Topel sandwich plus, since v0.21.0, the direct first-stage term; point estimates unchanged, standard errors move by about 1%, at most about 3%, at correctly specified offsets in the validation designs, in either direction; labelled `SE: two-step` in the results header since v0.21.2); `vce(robust)` (default), `vce(cluster <id>)` with a numeric or string id (`e(N_clust)`, `e(clustvar)`). Since v0.20.1 the APE standard error with `cfinteract` also carries the sampling variance of the control-function-product coefficients (earlier versions left those Jacobian entries at zero; the AIE target and every model without `cfinteract` are unaffected). Since v0.22.0 the standard error of a binary-by-binary AIE from the control-function engine evaluates its Jacobian at the counterfactual values of the two variables and their product, as the formula requires; versions 0.9 to 0.21.2 used deviations from the observed values. Point estimates are unchanged; the reported standard error rose by 1% to 13% in the cases checked. Other AIE types and the APE were not affected.
- **What an effect counts** (v0.23.0): with a declared interaction and no AIE target, `(c.d c.d#c.X = z c.z#c.X)`, the APE of `d` includes the interaction, as `margins, dydx(d)` does; an AIE includes other controls that contain an interactor, such as `c.X#c.X` or `c.X#i.g`. Functions of an endogenous regressor among the controls or instruments, and an AIE that the data do not identify, are refused. Terms must be written in factor-variable notation: `apexog` cannot see that a variable generated beforehand is a function of another one (generated squares are recognised and refused).
- **Lost fits are reported** (v0.23.0): grid points or draws that cannot be fitted are counted in `e(n_failed)` and give a warning, because a union over fewer grid points may be too narrow. Fits that `probit` abandons with r(430) are finished with exact Newton steps. `seed()` leaves the caller's random-number state unchanged, so it is safe inside `bootstrap` and `simulate`.
- **UCI grid guard**: `uci` stops early with an actionable message when grid^(#instruments) would exceed Stata's matrix limit — use `ltz`, fewer instruments, or a coarser grid (v0.16.1).
- **Graphing**: line plot of APE vs γ (`uci`), histogram of the convolved LTZ draws (`ltz`), or — with `graphomega()` — the CHR "bounds vs prior width" delta-sweep figure (`ltz`).
- **Estimation command**: posts `e(b)`/`e(V)` (baseline target estimates with their full cross-target two-step covariance) and `e(sample)`, so `test`, `lincom`, `estimates store`, `... if e(sample)`, and replay all work (v0.16.0).
- **Input validation** (v0.18.0): explicit errors instead of silent misbehaviour — a depvar not coded 0/1, overlapping variable lists, `gmin() > gmax()`, a first-stage model that does not suit the endogenous regressor's support, a first stage that drops observations; `level(95)` and `level(.95)` both accepted; `vce(cl id)` abbreviations; abbreviated variable names; the full command in `e(cmdline)`; internal objects cleaned up at exit. Validated by a 65-file sanity suite (v0.23.0) plus coverage Monte Carlos for cluster-robust inference, non-Gaussian priors, and multiple endogenous regressors.

---

## Documentation

After installing, see:

```stata
help apexog
```

The help file documents every option, both methods, the Mata internals (Murphy-Topel derivation), and the three AIE formulas. It is also on the website, with a worked example: [Get started in Stata](https://jespernwulff.github.io/apexog/articles/stata.html).

---

## Citation

If you use `apexog` in published work, please cite the paper that develops the method:

> Taylor, L., & Wulff, J. N. (2026). Plausibly exogenous instruments in probit models: Sensitivity bounds for average partial and interaction effects. *arXiv preprint* arXiv:2611.23438. [DOI:10.48550/arXiv.2611.23438](https://doi.org/10.48550/arXiv.2611.23438)

```bibtex
@misc{taylor_wulff_2026,
  author        = {Taylor, Luke and Wulff, Jesper N.},
  title         = {Plausibly Exogenous Instruments in Probit Models: Sensitivity Bounds for Average Partial and Interaction Effects},
  year          = {2026},
  eprint        = {2611.23438},
  archivePrefix = {arXiv},
  primaryClass  = {econ.EM},
  doi           = {10.48550/arXiv.2611.23438},
  url           = {https://arxiv.org/abs/2611.23438}
}
```

To cite the software itself as well:

```bibtex
@manual{apexog,
  author = {Wulff, Jesper N.},
  title  = {apexog: Plausibly Exogenous Bounds for Average Partial Effects in Binary-Outcome IV Models},
  year   = {2026},
  note   = {R package and Stata command, version 0.23.0},
  url    = {https://jespernwulff.github.io/apexog/}
}
```

The framework that the paper extends is due to:

> Conley, T. G., Hansen, C. B., & Rossi, P. E. (2012). Plausibly Exogenous. *Review of Economics and Statistics*, 94(1), 260–272. [DOI:10.1162/REST_a_00139](https://doi.org/10.1162/REST_a_00139)

The companion to the linear-2SLS version of the same framework is Damian Clarke's [`plausexog`](https://github.com/damiancclarke/plausexog).

For the AIE quantity computed by `target(c.X#i.d)` etc. when γ = 0, the reference is:

> Radean, M. (2023). ginteff: A generalized command for computing interaction effects. *Stata Journal*, 23(2), 301–335. [DOI:10.1177/1536867X231175253](https://doi.org/10.1177/1536867X231175253)

---

## License

[MIT](LICENSE) © Jesper Wulff.
