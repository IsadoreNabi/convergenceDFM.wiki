# Extended Description for convergenceDFM Package

## 1. Overview

`convergenceDFM` is an R package that addresses a recurring problem in economic dynamics: **formally testing whether two high-dimensional economic systems converge toward a common equilibrium through latent factor structures.**

At its core, the package addresses situations where you need to determine if disaggregated economic variables (e.g., sectoral prices, regional outputs) exhibit mean-reversion toward each other — a question central to economic theory but notoriously difficult to answer with standard tools. The solution combines dimension reduction, state-space modeling, and Bayesian inference to deliver convergence tests with full uncertainty quantification.

> **Status (0.3.1).** Three changes since the 0.2.x line documented elsewhere: (i)
> the CPI disaggregation is now a **genuine Bayesian posterior** — `convergenceDFM`
> imports `BayesianDisaggregation` and delegates to `disaggregate_conjugate()`
> (Kalman/RTS + Durbin–Koopman simulation smoother); the old deterministic blend was
> removed (§7.6). (ii) A **Leave-Cluster-Out** validation (`test_leave_cluster_out()`
> + a pluggable `build_cluster_map()`) generalizes the delete-one-sector jackknife to
> deleting whole correlated clusters, the right robustness check under cross-sectional
> dependence (§7.4). (iii) **Wedge diagnostics** (`compute_wedge()`,
> `wedge_stationarity()`, `placebo_values()`) support the Marxian
> price-of-production analysis: the construction-orthogonal, zero-sum wedge
> `W = Phi - V = K G' - p` and its placebo negative controls (§7.6). The wedge tools
> and the conjugate engine are **reused, as-is, by the `bayesianOU` Block 9
> validation** (component E3) of the nested gravitation project, so this package is
> the companion of `bayesianOU` and `BayesianDisaggregation`.

---

## 2. The Problem

Economic convergence questions arise across many domains:

- **Variable $X$**: A set of theoretical or fundamental values (e.g., labor-value prices, long-run equilibrium prices)
- **Variable $Y$**: A set of observed market outcomes (e.g., market prices, CPI by sector)
- **Latent Dynamics**: Unobserved common factors driving both $X$ and $Y$ over time

**The challenge:** How do you determine whether $Y$ systematically reverts toward $X$ when both are high-dimensional, noisy, and driven by latent dynamics?

Traditional approaches struggle because:

1. **Curse of dimensionality**: Direct VAR on $K$-dimensional series requires $\mathcal{O}(K^2 p)$ parameters
2. **Cointegration tests** assume specific functional forms and struggle with $K > 5$
3. **Cross-sectional regressions** ignore temporal dynamics
4. **Standard factor models** don't test for cross-system coupling

---

## 3. The Solution

`convergenceDFM` implements an econometric framework that:

1. **Extracts latent factors** from $X$ and $Y$ via Partial Least Squares (PLS), maximizing covariance between factor spaces
2. **Estimates Dynamic Factor Models (DFM)** via VAR on the joint factor space with robust (HC/HAC) inference
3. **Fits discrete-time Factor Ornstein–Uhlenbeck / AR(1) processes** to quantify mean-reversion speeds and cross-factor coupling via Bayesian MCMC, with full convergence diagnostics
4. **Tests convergence formally** through a stationary-band test on the persistence, Johansen cointegration, and unit-root tests on equilibrium errors
5. **Validates robustness** through time-shift / block-bootstrap coupling nulls, a delete-one-sector jackknife, and reweighting sensitivity

---

## 4. Key Innovation

> This package provides an integrated framework for testing multi-system convergence through latent factor dynamics with full Bayesian uncertainty quantification.

The package's design rests on recognizing that:

- PLS factor extraction yields a low-dimensional representation tuned to cross-system covariance
- Factor-OU/AR(1) models with cross-equation coupling $\beta$ directly parameterize the convergence channel
- Half-lives $\tau = \ln(0.5)/\ln(\varphi)$ (with $\varphi = e^{-\kappa \Delta t}$) provide interpretable convergence speeds
- Coupling significance is assessed with nulls that break the cross-series temporal alignment (not orthogonal rotations, which leave the coupling statistics invariant)

This enables:

- **Formal hypothesis testing** rather than ad-hoc correlation analysis
- **Interpretable parameters** (half-lives in periods, coupling strengths)
- **Transparent uncertainty propagation** through Bayesian posteriors and MCMC diagnostics
- **Robustness verification** through multiple diagnostic tests

### 4.1. Mathematical Framework

#### 4.1.1. Factor Extraction via PLS

Given observed matrices $\mathbf{X} \in \mathbb{R}^{T \times K_x}$ and $\mathbf{Y} \in \mathbb{R}^{T \times K_y}$, factors are extracted:

$$\mathbf{F}_X = \mathbf{X}\,\mathbf{W}_X, \qquad \mathbf{F}_Y = \mathbf{Y}\,\mathbf{W}_Y$$

where $\mathbf{W}_X$, $\mathbf{W}_Y$ maximize $\text{Cov}(\mathbf{F}_X, \mathbf{F}_Y)$ subject to orthonormality constraints. Optimal component count uses cross-validated RMSEP with the one-standard-error rule. Because PLS is supervised (it uses $\mathbf{Y}$), the in-sample fit of "$Y$ from $X$ factors" is optimistic; rely on the out-of-sample diagnostics.

#### 4.1.2. Dynamic Factor Model

Joint factor dynamics follow a VAR($p$):

$$\begin{bmatrix} \mathbf{F}_{X,t} \\ \mathbf{F}_{Y,t} \end{bmatrix} = \mathbf{c} + \sum_{j=1}^{p} \mathbf{A}_j \begin{bmatrix} \mathbf{F}_{X,t-j} \\ \mathbf{F}_{Y,t-j} \end{bmatrix} + \boldsymbol{\varepsilon}_t$$

Stability requires all eigenvalues of the companion matrix inside the unit circle. Per-root half-lives are $\tau_i = \ln(0.5)/\ln(\rho_i)$ from the eigenvalue moduli $\rho_i$; system persistence is governed by the largest-modulus (dominant) root.

#### 4.1.3. Factor Ornstein–Uhlenbeck / AR(1) Model

**Continuous-time motivation:**

$$d\mathbf{F}_{X,t} = \boldsymbol{\kappa}_X (\boldsymbol{\mu}_X - \mathbf{F}_{X,t})\,dt + \boldsymbol{\Sigma}_X\,d\mathbf{W}_{X,t}$$

$$d\mathbf{F}_{Y,t} = \boldsymbol{\kappa}_Y (\boldsymbol{\mu}_Y - \mathbf{F}_{Y,t})\,dt + \boldsymbol{\beta}\,(\mathbf{F}_{X,t} - \boldsymbol{\mu}_X)\,dt + \boldsymbol{\Sigma}_Y\,d\mathbf{W}_{Y,t}$$

**Estimated discrete-time form** (sampling interval $\Delta t = 1$):

$$\mathbf{F}_{X,t} = \boldsymbol{\mu}_X + \boldsymbol{\varphi}_X \odot (\mathbf{F}_{X,t-1} - \boldsymbol{\mu}_X) + \boldsymbol{\sigma}_X \odot \boldsymbol{\eta}_{X,t}$$

$$\mathbf{F}_{Y,t} = \boldsymbol{\mu}_Y + \boldsymbol{\varphi}_Y \odot (\mathbf{F}_{Y,t-1} - \boldsymbol{\mu}_Y) + \boldsymbol{\beta}\,(\mathbf{F}_{X,t-1} - \boldsymbol{\mu}_X) + \boldsymbol{\sigma}_Y \odot \boldsymbol{\eta}_{Y,t}$$

where $\boldsymbol{\varphi} = e^{-\boldsymbol{\kappa}\Delta t}$ (so $\boldsymbol{\kappa} = -\log(\boldsymbol{\varphi})/\Delta t$ and the half-life is $\log(0.5)/\log(\varphi)$), and $\boldsymbol{\beta}$ captures cross-factor coupling (the convergence channel).

**Convergence Evidence**: A factor is mean-reverting when the *entire* credible interval of its persistence $\varphi$ lies inside the stationarity band $(-1, 1)$. Crucially, $\varphi$ is **not** constrained to $(0, 1)$: it is given a generous support $(-1.5,\; 1.5)$ and a weakly-informative, convergence-neutral prior $\mathcal{N}(0.5,\; 0.5)$, so the posterior can place mass on unit-root or explosive dynamics. Convergence is therefore a *testable conclusion*, not an artifact of the parameterization. The model is estimated by Bayesian MCMC, and `estimate_factor_OU()` returns convergence diagnostics (split $\hat{R}$, bulk/tail ESS, divergent transitions) and automatically re-runs with higher `adapt_delta`/`max_treedepth` if divergences are detected.

### 4.2. Positioning Relative to Existing Methods

We did not find a prior framework combining: (i) PLS to extract convergence-relevant factors from two high-dimensional systems, (ii) a Factor-OU/AR(1) model with cross-system coupling via Bayesian MCMC, and (iii) an integrated test suite for validation.

| Method | Limitation |
|--------|-----------|
| Standard DFM (Stock & Watson, 2002; Bai & Ng, 2008) | Single panel; no cross-system coupling |
| Cointegration tests (Engle–Granger, Johansen) | Assumes known vectors or small $K$; no convergence speeds |
| $\beta$-convergence (Barro & Sala-i-Martin, 1992) | Univariate; ignores factor structure |
| Panel unit root tests (LLC, IPS) | No factor-based cross-section dependence |
| Continuous-time OU (Phillips, Yu) | Univariate or uncoupled systems |

---

## 5. Economic Applications

### 5.1. Testing the Labor Theory of Value

Primary application tests whether market prices converge to labor-value prices:

- **Do market prices converge to labor values?** Test mean-reversion toward embodied labor costs
- **What is the speed of convergence?** Quantify half-lives
- **Is convergence robust?** Validate through time-shift coupling nulls, jackknife, and sensitivity tests

### 5.2. Sectoral Price Dynamics

By integrating with a CPI disaggregation step, the package enables:

- Disaggregate CPI by economic sector using uncertain intermediary weights
- Compare disaggregated prices to sectoral fundamentals
- Test for sector-specific convergence patterns

### 5.3. Regional Economic Convergence

Framework applies to classic regional convergence questions:

- Do poor regions catch up to rich regions? (Barro-style convergence)
- At what speed does convergence occur?
- Is convergence conditional on structural factors?

---

## 6. Applications Beyond Traditional Economics

Framework generalizes to any domain with the multi-system convergence problem:

### 6.1. Finance

- Test whether asset prices converge to fundamental values
- Estimate mean-reversion speeds for pairs trading strategies
- Validate market efficiency hypotheses with half-life estimation

### 6.2. Macroeconomic Forecasting

- Model the joint dynamics of leading and lagging indicators
- Test whether survey expectations converge to realized outcomes
- Quantify forecast error mean-reversion

### 6.3. Environmental Economics

- Test whether pollution levels converge toward regulatory targets
- Estimate adjustment speeds to environmental policy shocks
- Validate sustainability convergence across regions

### 6.4. Health Economics

- Analyze whether regional health outcomes converge to national benchmarks
- Test effectiveness of health policy interventions through convergence speed
- Study healthcare cost convergence across providers

---

## 7. Technical Approach

### 7.1. Core Algorithm

```r
# 1. Diagnose and prepare data (optional explicit seed for reproducibility)
data_clean <- diagnose_data(X_matrix, Y_matrix, seed = 123)

# 2. Extract factors via PLS with optimal component selection
sel <- select_optimal_components_safe(data_clean$X_matrix, data_clean$Y_matrix,
                                      max_comp = 5, seed = 123)
factors_data <- list(
  scores_X = sel$pls_model$scores[, 1:sel$optimal_ncomp, drop = FALSE],
  scores_Y = sel$pls_model$Yscores[, 1:sel$optimal_ncomp, drop = FALSE]
)

# 3. Estimate Dynamic Factor Model (HC/HAC robust inference)
dfm_result <- estimate_DFM(factors_data, p = 2, compute_oos = TRUE, hc_type = "HC3")

# 4. Estimate Factor OU / AR(1) model (Stan if available, else AR(1) fallback)
ou_result <- estimate_factor_OU(factors_data, chains = 4, iter = 2000, seed = 123)

# 5. Formal convergence tests
convergence_tests <- list(
  unit_root    = test_longrun_error(factors_data, ou_result),   # generated-regressor caveat
  cointegration = test_cointegration_control(factors_data, max_lag = 4),
  ou_posteriors = extract_ou_posteriors(ou_result, confidence = 0.95)
)

# (Most users should simply call run_complete_factor_analysis_robust(), which
#  orchestrates steps 1–5 and the robustness suite.)
```

### 7.2. Model Components

#### Dynamic Factor Model (DFM)

- VAR estimation on the joint factor space with automatic lag selection (information criteria + stability + out-of-sample)
- **Stability diagnostics:** eigenvalue modulus checks, Portmanteau test for serial correlation
- **Robust inference:** HC0–HC4 heteroskedasticity-consistent standard errors (HC4 implemented), and HAC (Newey-West) via `sandwich` when available; returns robust coefficients, standard errors, *t*-statistics and *p*-values
- **Out-of-sample evaluation:** expanding-window one-step forecast $R^2$ (reported unclipped)

#### Factor Ornstein–Uhlenbeck / AR(1)

- Stan backend (`cmdstanr` or `rstan`) for full Bayesian inference; discrete AR(1) fallback when Stan is unavailable
- Persistence $\varphi$ has support $(-1.5,\; 1.5)$ with a convergence-neutral prior, so non-convergence is representable
- **Convergence diagnostics** returned: split $\hat{R}$, bulk/tail ESS, divergent transitions; automatic re-run on divergences
- **Key parameters:** $\varphi_X$, $\varphi_Y$ (persistence), $\mu_X$, $\mu_Y$ (long-run means), $\beta$ (coupling), $\sigma_X$, $\sigma_Y$ (volatilities)
- **Derived quantities:** half-lives, coupling strength, pseudo-$R^2$

### 7.3. Convergence Tests

| Test | Hypothesis | Method |
|------|-----------|--------|
| Stationary band (OU posteriors) | $H_0$: $\varphi$ not stationary ($\|\varphi\| \geq 1$) | Full credible interval of $\varphi$ inside $(-1,\; 1)$ |
| Johansen Cointegration | $H_0$: rank $\leq r$ (sequential) | Trace / eigenvalue tests |
| Unit Root (ADF, PP) | $H_0$: equilibrium errors have a unit root | Augmented Dickey–Fuller, Phillips–Perron |
| Half-life Bounds | $H_0$: convergence too slow | Dominant-root / median half-life $<$ threshold |

> **Caveat (generated regressors):** The equilibrium errors fed to ADF/PP are built from *estimated* OU parameters. Standard Dickey–Fuller critical values over-reject on such residuals; corroborate any rejection with the Johansen test. The function emits a warning and returns a `caveat` field.

### 7.4. Robustness Tests

| Test | Purpose | Method |
|------|---------|--------|
| Coupling Null | Factor-coupling significance | Circular time-shift / moving-block bootstrap of $Y$; breaks the $X \to Y$ alignment |
| Permutation | Signal vs. noise | Circular time-shift of $Y$; compare coupling strength |
| Jackknife | Sector influence | Delete-one-sector; bias, standard error, per-sector influence (`test_jackknife_sectors()`) |
| **Leave-Cluster-Out** | Robustness under cross-sectional dependence | Delete a whole correlated **cluster** (not one sector); `test_leave_cluster_out()` with a pluggable `build_cluster_map()` (vector or list; fallback correlation/community detection); reports bias / SE / per-cluster influence with a balance caveat |
| Reweighting | Prior sensitivity | Alternative sectoral weights, re-disaggregated through the conjugate engine (`test_reweighting_robustness()`) |
| Sensitivity Analysis | Weighting-scheme robustness | Multiple aggregation schemes |

> **Why Leave-Cluster-Out (D-IMPL-7.6, D-IMPL-10.3).** A delete-one-sector
> jackknife understates influence when sectors are correlated: dropping one leaves
> near-duplicates behind. Deleting a whole cluster (e.g. all of Manufacturing) is
> the honest stress test under dependence. The clustering is **pluggable**: a fixed
> hierarchy (the BEA sector map), or a fine input–output partition (Ward clustering
> on the intermediate-flow profiles of the `use_YYYY` tables). The verdict is
> *predictive robustness under dependence*, **not** a topological invariant — the
> coupling is "robust" when no single cluster moves it by more than a stated
> fraction. On the real 37-sector panel the coupling estimate is stable across both
> the coarse (11-cluster) and fine (18-cluster I-O) maps.

All Monte Carlo *p*-values use the $(1 + \sum_{b=1}^{B} \mathbf{1}[T_b^\star \geq T_{\text{obs}}]) / (B + 1)$ correction and are Benjamini–Hochberg (FDR)-adjusted across metrics. The out-of-sample channel additionally reports a Clark–West test of nested predictive accuracy. Every stochastic routine honors a `seed`.

> **Note:** A pure orthogonal-**rotation** null is retained only as an invariance diagnostic (`null_method = "rotation"`). The coupling statistics (Procrustes nuclear-norm ratio, canonical correlations, principal angles, dynamic-$\beta$ Frobenius norm) are invariant to orthogonal rotation, so a rotation null is degenerate and cannot reject; use the default time-shift null for inference.

### 7.5. Key Metrics

#### Convergence Index

Geometric mean of:

- **Stationarity score:** fraction of factors whose full $\varphi$ credible interval lies in $(-1,\; 1)$
- **Cointegration score:** $\min(n_{\text{coint}} / (n_{\text{vars}} - 1),\; 1)$
- **Half-life score:** sigmoid transform of the median half-life

#### Robustness Index

Geometric mean of:

- **Coupling/permutation score:** sigmoid transform of the *z*-score (time-shift null)
- **Reweighting score:** $\exp(-2 \cdot \text{CV}_{\text{coupling}})$
- **Jackknife score:** retention / stability rate

#### Global Index

$$\text{Global} = \sqrt{\text{Convergence} \times \text{Robustness}}$$

| Global Index | Verdict |
|:------------:|---------|
| $> 0.7$ | Very strong evidence |
| $0.6 – 0.7$ | Solid evidence |
| $0.5 – 0.6$ | Moderate evidence |
| $< 0.5$ | Insufficient evidence |

> The global index is a heuristic summary that aggregates transformed sub-scores with fixed thresholds. Treat it as a summary, not a calibrated probability; base inference on the individual tests and their FDR-adjusted *p*-values.

### 7.6. CPI disaggregation and wedge diagnostics

#### 7.6.1. Disaggregation: one canonical Bayesian engine

When a CPI path and a weight matrix are supplied, the disaggregation step delegates
to `BayesianDisaggregation::disaggregate_conjugate()` — a genuine closed-form
Bayesian posterior (Kalman filter + RTS smoother in levels, joint draws from the
Durbin–Koopman simulation smoother), in which the aggregate CPI is a real
observation density. The deterministic blend of the 0.1.x/0.2.x line was removed
(it never conditioned on the CPI; see §7.6 note above), and `convergenceDFM` retains
only the hardened readers `read_cpi()` / `read_weights_matrix()`. This is the same
engine the `bayesianOU` nested model consumes by multiple imputation, so the two
packages share one disaggregation contract rather than two divergent ones.

#### 7.6.2. The wedge (Marxian prices of production)

For the price-of-production application, `convergenceDFM` exports the **wedge**
tools used to separate the redistributive Marxian content from the shared cost
price. With the production price `Phi = k + K G'` and the value `V = k + p`, the
wedge cancels the common cost price `k = c + v` by construction:

$$W_i = \Phi_i - V_i = K_i G' - p_i,\qquad \sum_i W_i = 0\ \text{(since } G' = \tfrac{\sum p}{\sum K}).$$

| Function | Purpose |
|----------|---------|
| `compute_wedge(K, Gprime, p)` | builds `W = K G' - p` with a per-year zero-sum check |
| `wedge_stationarity(W)` | per-sector AR(1) half-life + ADF, panel summary (no single fabricated panel *p*-value) |
| `placebo_values(...)` | negative controls: `"uniform"` (`p = G' K`, so `V = Phi`, the no-redistribution null) and `"permute"` (a seeded derangement mis-pairing `K_i` with `p_i` while preserving the yearly total) |

The empirical lesson, reported anti-overreach: on the real panel the wedge is
zero-sum (`~2e-16`), bounded (`|W|/Phi` median `~6%`) and highly persistent
(`rho ~ 0.96`, half-life `~10` years), but a univariate ADF rejects a unit root in
only `1/37` sectors and a permutation placebo does **not** separate (empirical
`p ~ 0.65`). With 61 annual observations and decade-scale half-lives the univariate
test is structurally underpowered — the **low-`kappa` trap** made visible, not a
failure. The dynamic discrimination is therefore left to the hierarchical OU
posterior of `kappa` (in `bayesianOU`) and out-of-sample forecasting, where these
tools serve as the **E3** component of that project's Block 9 validation.

---

## 8. Installation

```r
# Install from GitHub
remotes::install_github("IsadoreNabi/convergenceDFM")

# For the full Bayesian OU model, also install a Stan backend (optional):
install.packages("cmdstanr", repos = c("https://mc-stan.org/r-packages/",
                                        getOption("repos")))
cmdstanr::install_cmdstan()
# or: install.packages("rstan")
```

### 8.1. Dependencies

#### Required (Imports)

- `vars`: VAR estimation
- `pls`: Partial Least Squares
- `urca`: unit-root and cointegration tests
- `zoo`: time-series utilities (interpolation)
- `BayesianDisaggregation`: canonical conjugate CPI disaggregation engine (§7.6)
- `dplyr`, `tidyr`, `readxl`: data manipulation
- `stringr`, `magrittr`: utilities
- `methods`, `parallel`, `stats`, `utils`, `grDevices`, `graphics`: base infrastructure

#### Suggested (optional functionality)

- `cmdstanr` or `rstan` (+ `posterior`): Bayesian OU estimation
- `sandwich`, `lmtest`: reference HC/HAC robust inference (a self-contained HC fallback is used if absent)
- `testthat`, `knitr`, `rmarkdown`: tests and vignette

---

## 9. Quick Start

```r
library(convergenceDFM)

# Run complete pipeline (set skip_ou = FALSE to run the Bayesian OU model;
# it requires a Stan backend, otherwise an AR(1) fallback is used)
results <- run_complete_factor_analysis_robust(
  X_matrix           = labor_values,    # K-sector theoretical values
  Y_matrix           = market_prices,   # K-sector observed prices
  max_comp           = 3,               # Max PLS components
  dfm_lags           = 2,               # VAR lag order
  ou_chains          = 4,               # MCMC chains
  ou_iter            = 2000,            # MCMC iterations per chain
  skip_ou            = FALSE,
  run_convergence_tests = TRUE,
  make_plots         = FALSE,           # plotting is opt-in (no side effects by default)
  seed               = 123,
  verbose            = TRUE
)

# Access results
print(results$factor_ou$half_lives_Y)       # Convergence speeds
print(results$factor_ou$diagnostics)         # MCMC R-hat / ESS / divergences
print(results$convergence_tests$indices)     # Test scores

# Coupling significance with the corrected time-shift null
null <- run_rotation_null_on_results(results, B = 500, seed = 1,
                                     null_method = "circular_shift")
print(null$p_values_fdr)

# Visualize (opt-in)
visualize_factor_dynamics(
  dfm_result  = results$dfm,
  ou_result   = results$factor_ou,
  factors_data = results$factors
)
```

### 9.1. With CPI Disaggregation

```r
results <- run_complete_factor_analysis_robust(
  X_matrix    = labor_values,
  Y_matrix    = market_prices,
  path_cpi    = "data/cpi.xlsx",
  path_weights = "data/weights.xlsx",
  max_comp    = 3,
  verbose     = TRUE
)

robustness <- run_convergence_robustness_tests(
  results_robust = results,
  X_matrix       = labor_values,
  Y_matrix       = market_prices,
  path_cpi       = "data/cpi.xlsx",
  path_weights   = "data/weights.xlsx",
  run_permutation = TRUE,
  run_reweighting = TRUE,
  run_jackknife   = TRUE,
  verbose         = TRUE
)
```

> **Disaggregation engine (0.3.0+).** The CPI disaggregation is **no longer** a
> deterministic convex weight blend. The old $\lambda \cdot P + (1 - \lambda) \cdot L^T$
> blend (and its `run_disaggregation_custom_prior` companion, which never
> conditioned on the CPI) was **removed**: `convergenceDFM` now **imports**
> `BayesianDisaggregation` and delegates to its canonical conjugate engine
> `disaggregate_conjugate()` — a genuine closed-form Bayesian posterior (Kalman
> filter + RTS smoother in levels, with joint draws from the Durbin–Koopman
> simulation smoother), in which the aggregate CPI enters as a real observation
> density. Reusing one engine across the two packages avoids a duplicated method;
> `convergenceDFM` keeps only the hardened readers `read_cpi()` /
> `read_weights_matrix()` (the latter internal). See the
> `canonical-disaggregation-and-leave-cluster-out` vignette and §7.6.

---

## 10. Interpretation Guide

### 10.1. Half-Lives

| Half-life (periods) | Interpretation |
|:--------------------:|----------------|
| $< 2$ | Very fast convergence |
| $2 – 5$ | Fast convergence |
| $5 – 10$ | Moderate convergence |
| $10 – 20$ | Slow convergence |
| $> 20$ | Very slow / no convergence |

### 10.2. Coupling Strength ($\|\beta\|_F$)

| Coupling | Interpretation |
|:--------:|----------------|
| $> 0.5$ | Strong $X \to Y$ transmission |
| $0.2 – 0.5$ | Moderate transmission |
| $< 0.2$ | Weak transmission |

### 10.3. Test *p*-values

| *p*-value | Interpretation |
|:---------:|----------------|
| $< 0.01$ | Very strong evidence against null |
| $0.01 – 0.05$ | Strong evidence |
| $0.05 – 0.10$ | Moderate evidence |
| $> 0.10$ | Insufficient evidence |

---

## 11. Documentation

### 11.1. Main Functions

| Function | Description |
|----------|-------------|
| `run_complete_factor_analysis_robust()` | End-to-end pipeline |
| `diagnose_data()` | Data validation and preparation |
| `select_optimal_components_safe()` | PLS component selection |
| `estimate_DFM()` | Dynamic Factor Model estimation |
| `estimate_factor_OU()` | Factor OU / AR(1) model (Stan or fallback) + MCMC diagnostics |
| `test_cointegration_control()` | Johansen cointegration test |
| `test_longrun_error()` | Unit-root tests on equilibrium errors (with caveat) |
| `extract_ou_posteriors()` | OU posteriors, credible intervals, stationary-band test |
| `run_convergence_robustness_tests()` | Full robustness test suite |
| `test_permutation_robustness()` | Time-shift permutation coupling test |
| `test_jackknife_sectors()` | Delete-one-sector jackknife (bias / SE / influence) |
| `test_leave_cluster_out()` | Delete-one-**cluster** robustness under cross-sectional dependence |
| `build_cluster_map()` | Pluggable sector→cluster map (vector/list; correlation/community fallback) |
| `test_reweighting_robustness()` | Reweighting sensitivity, re-disaggregated through the conjugate engine |
| `rotation_null_test()` / `run_rotation_null_on_results()` | Coupling null (time-shift by default) |
| `rescue_short_run_channel()` | Short-run $X \to Y$ channel (null + Clark–West OOS + Granger) |
| `deltaR2_ou()` | Incremental $R^2$ of $X$ with in-/out-of-sample (Clark–West) |
| `make_X_innovations()` | Reduced-form VAR innovations of $X$ |
| `choose_var_lag()` | VAR lag-order selection (information criteria + stability) |
| `compute_wedge()` | Marxian wedge $W = K G' - p$ with zero-sum check (§7.6) |
| `wedge_stationarity()` | Per-sector AR(1) half-life + ADF panel summary of the wedge |
| `placebo_values()` | Wedge negative controls (`"uniform"` / `"permute"`) |
| `read_cpi()` / `read_weights_matrix()` | Hardened CPI / weight-matrix readers (the latter internal) |
| `visualize_factor_dynamics()` / `visualize_factor_dynamics_simple()` | Visualization utilities |
| `plot_error_correction_panel()` | Error-correction panel plot |

---

## 12. References

- Bai, J., & Ng, S. (2008). Large Dimensional Factor Analysis. *Foundations and Trends in Econometrics*, 3(2), 89–163.
- Barro, R. J., & Sala-i-Martin, X. (1992). Convergence. *Journal of Political Economy*, 100(2), 223–251.
- Clark, T. E., & West, K. D. (2007). Approximately normal tests for equal predictive accuracy in nested models. *Journal of Econometrics*, 138(1), 291–311.
- Cribari-Neto, F. (2004). Asymptotic inference under heteroskedasticity of unknown form. *Computational Statistics & Data Analysis*, 45(2), 215–233.
- Diebold, F. X., & Mariano, R. S. (1995). Comparing Predictive Accuracy. *Journal of Business & Economic Statistics*, 13(3), 253–263.
- Engle, R. F., & Granger, C. W. J. (1987). Co-integration and Error Correction. *Econometrica*, 55(2), 251–276.
- Johansen, S. (1991). Estimation and Hypothesis Testing of Cointegration Vectors in Gaussian Vector Autoregressive Models. *Econometrica*, 59(6), 1551–1580.
- Mezzadri, F. (2007). How to generate random matrices from the classical compact groups. *Notices of the AMS*, 54(5), 592–604.
- Phillips, P. C. B., & Ouliaris, S. (1990). Asymptotic Properties of Residual Based Tests for Cointegration. *Econometrica*, 58(1), 165–193.
- Stock, J. H., & Watson, M. W. (2002). Forecasting Using Principal Components from a Large Number of Predictors. *Journal of the American Statistical Association*, 97(460), 1167–1179.
- Uhlenbeck, G. E., & Ornstein, L. S. (1930). On the Theory of the Brownian Motion. *Physical Review*, 36(5), 823–841.
- Vasicek, O. (1977). An equilibrium characterization of the term structure. *Journal of Financial Economics*, 5(2), 177–188.
- Zeileis, A. (2004). Econometric Computing with HC and HAC Covariance Matrix Estimators. *Journal of Statistical Software*, 11(10), 1–17.

---

## 13. Contributing

Contributions are welcome. Please contact via [isadore.nabi@pm.me](mailto:isadore.nabi@pm.me).

### 13.1. Development Guidelines

- Follow the [tidyverse style guide](https://style.tidyverse.org/)
- Document all exported functions with `roxygen2`
- Include unit tests for new functionality
- Update vignettes for user-facing changes

---

## 14. Citation

```bibtex
@software{gomez2025convergence,
  author = {G\'{o}mez Juli\'{a}n, Jos\'{e} Mauricio},
  title  = {convergenceDFM: Dynamic Factor Models for Economic Convergence Analysis},
  year   = {2025},
  version = {0.3.1},
  url    = {https://github.com/IsadoreNabi/convergenceDFM}
}
```

---

## 15. License

GPL-3 (see the package `DESCRIPTION`).

**Author:** José Mauricio Gómez Julián

**ORCID:** [0009-0000-2412-3150](https://orcid.org/0009-0000-2412-3150)
