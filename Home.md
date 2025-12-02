<html>
<body>
<!--StartFragment--><html><head></head><body><h1>Extended Description for convergenceDFM Package</h1>
<h2>1. Overview</h2>
<p>convergenceDFM is an R package that solves a fundamental problem in economic dynamics: <strong>formally testing whether two high-dimensional economic systems converge toward a common equilibrium through latent factor structures</strong>.</p>
<p>At its core, the package addresses situations where you need to determine if disaggregated economic variables (_e.g._, sectoral prices, regional outputs) exhibit mean-reversion toward each other—a question central to economic theory but notoriously difficult to answer with standard tools. The solution combines dimension reduction, state-space modeling, and Bayesian inference to deliver rigorous convergence tests with full uncertainty quantification.</p>
<h2>2. The Problem</h2>
<p>Economic convergence questions arise across many domains:</p>
<ul>
<li><strong>Variable $X$</strong>: A set of theoretical or fundamental values (_e.g._, labor-value prices, long-run equilibrium prices)</li>
<li><strong>Variable $Y$</strong>: A set of observed market outcomes (_e.g._, market prices, CPI by sector)</li>
<li><strong>Latent Dynamics</strong>: Unobserved common factors driving both $X$ and $Y$ over time</li>
</ul>
<p>The challenge: How do you determine whether $Y$ systematically reverts toward $X$ when both are high-dimensional, noisy, and driven by latent dynamics?</p>
<p>Traditional approaches fail because:</p>
<ol>
<li><strong>Curse of dimensionality</strong>: Direct VAR on $K$-dimensional series requires $O(K^2 p)$ parameters</li>
<li><strong>Cointegration tests</strong> assume specific functional forms and struggle with $K &gt; 5$</li>
<li><strong>Cross-sectional regressions</strong> ignore temporal dynamics</li>
<li><strong>Standard factor models</strong> don't test for cross-system coupling</li>
</ol>
<h2>3. The Solution</h2>
<p>convergenceDFM implements a principled econometric framework that:</p>
<ol>
<li><strong>Extracts latent factors</strong> from $X$ and $Y$ via Partial Least Squares (PLS), maximizing covariance between factor spaces</li>
<li><strong>Estimates Dynamic Factor Models (DFM)</strong> via VAR on the joint factor space with robust inference</li>
<li><strong>Fits Factor Ornstein-Uhlenbeck processes</strong> to quantify mean-reversion speeds and cross-factor coupling via Bayesian MCMC</li>
<li><strong>Tests convergence formally</strong> through unit-root tests on equilibrium errors, Johansen cointegration, and half-life bounds</li>
<li><strong>Validates robustness</strong> through permutation tests, rotation null tests, jackknife, and reweighting sensitivity</li>
</ol>
<h2>4. Key Innovation</h2>
<p><em>This package represents a methodological contribution to econometrics, providing the first integrated framework for testing multi-system convergence through latent factor dynamics with full Bayesian uncertainty quantification.</em></p>
<p>The package's breakthrough lies in recognizing that:</p>
<ul>
<li><strong>PLS factor extraction</strong> yields the optimal low-dimensional representation for detecting cross-system covariance</li>
<li><strong>Factor-OU models</strong> with cross-equation coupling $\beta$ directly parameterize the convergence hypothesis</li>
<li><strong>Half-lives</strong> $\tau = \frac{\ln(2)}{\kappa}$ where $\kappa = 1 - \phi$ provide interpretable convergence speeds</li>
<li><strong>Rotation null tests</strong> on factor spaces provide rigorous significance testing</li>
</ul>
<p>This enables:</p>
<ul>
<li><strong>Formal hypothesis testing</strong> rather than ad-hoc correlation analysis</li>
<li><strong>Interpretable parameters</strong> (half-lives in periods, coupling strengths)</li>
<li><strong>Transparent uncertainty propagation</strong> through Bayesian posteriors</li>
<li><strong>Robustness verification</strong> through multiple diagnostic tests</li>
</ul>
<h3>4.1. Mathematical Framework</h3>
<h4>4.1.1. Factor Extraction via PLS</h4>
<p>Given observed matrices $\mathbf{X} \in \mathbb{R}^{T \times K_x}$ and $\mathbf{Y} \in \mathbb{R}^{T \times K_y}$, we extract factors:</p>
<p>$$
\mathbf{F}_X = \mathbf{X} \mathbf{W}_X, \quad \mathbf{F}_Y = \mathbf{Y} \mathbf{W}_Y
$$</p>
<p>where $\mathbf{W}_X, \mathbf{W}_Y$ maximize $\text{Cov}(\mathbf{F}_X, \mathbf{F}_Y)$ subject to orthonormality constraints. The optimal number of components is selected via cross-validated RMSEP with one-standard-error rule.</p>
<h4>4.1.2. Dynamic Factor Model</h4>
<p>The joint factor dynamics follow a VAR($p$):</p>
<p>$$
\begin{pmatrix} \mathbf{F}<em>{X,t} \ \mathbf{F}</em>{Y,t} \end{pmatrix} = \mathbf{c} + \sum_{j=1}^{p} \mathbf{A}<em>j \begin{pmatrix} \mathbf{F}</em>{X,t-j} \ \mathbf{F}_{Y,t-j} \end{pmatrix} + \boldsymbol{\varepsilon}_t
$$</p>
<p>Stability requires all eigenvalues of the companion matrix to lie inside the unit circle. Half-lives are computed from eigenvalue moduli $\rho_i$ as $\tau_i = \frac{\ln(0.5)}{\ln(\rho_i)}$.</p>
<h4>4.1.3. Factor Ornstein-Uhlenbeck Model</h4>
<p>The continuous-time formulation:</p>
<p>$$
d\mathbf{F}_{X,t} = \boldsymbol{\kappa}_X (\boldsymbol{\mu}<em>X - \mathbf{F}</em>{X,t}) , dt + \boldsymbol{\Sigma}<em>X , d\mathbf{W}</em>{X,t}
$$</p>
<p>$$
d\mathbf{F}_{Y,t} = \boldsymbol{\kappa}<em>Y (\boldsymbol{\mu}<em>Y - \mathbf{F}</em>{Y,t}) , dt + \boldsymbol{\beta} (\mathbf{F}</em>{X,t} - \boldsymbol{\mu}_X) , dt + \boldsymbol{\Sigma}<em>Y , d\mathbf{W}</em>{Y,t}
$$</p>
<p>Discretizing with $\Delta t = 1$:</p>
<p>$$
\mathbf{F}_{X,t} = \boldsymbol{\mu}_X + \boldsymbol{\phi}<em>X \odot (\mathbf{F}</em>{X,t-1} - \boldsymbol{\mu}_X) + \boldsymbol{\sigma}<em>X \odot \boldsymbol{\eta}</em>{X,t}
$$</p>
<p>$$
\mathbf{F}_{Y,t} = \boldsymbol{\mu}_Y + \boldsymbol{\phi}<em>Y \odot (\mathbf{F}</em>{Y,t-1} - \boldsymbol{\mu}<em>Y) + \boldsymbol{\beta} (\mathbf{F}</em>{X,t-1} - \boldsymbol{\mu}_X) + \boldsymbol{\sigma}<em>Y \odot \boldsymbol{\eta}</em>{Y,t}
$$</p>
<p>where $\boldsymbol{\phi} = e^{-\boldsymbol{\kappa}}$, and $\boldsymbol{\beta}$ captures the <strong>cross-factor coupling</strong> (convergence channel).</p>
<p><strong>Convergence Evidence</strong>: If $\boldsymbol{\kappa}_Y \in (0, 1)$ (equivalently $\boldsymbol{\phi}_Y \in (0, 1)$) and the 95% credible interval lies entirely within this range, we have strong Bayesian evidence for mean-reversion.</p>
<h3>4.2. Positioning Relative to Existing Methods</h3>
<p>We did not find a prior methodology that combines: (i) <strong>PLS to extract convergence-relevant factors</strong> from two high-dimensional systems, (ii) <strong>Factor-OU with cross-system coupling</strong> via Bayesian MCMC, and (iii) an <strong>integrated test suite</strong> for validation. Adjacent traditions each miss at least one piece:</p>

Method | Limitation
-- | --
Standard DFM (Stock & Watson, 2002; Bai & Ng, 2008) | Single panel; no cross-system coupling
Cointegration tests (Engle-Granger, Johansen) | Assumes known vectors or small $K$; no convergence speeds
Beta-convergence (Barro & Sala-i-Martin, 1992) | Univariate; ignores factor structure
Panel unit root tests (LLC, IPS) | No factor-based cross-section dependence
Continuous-time OU (Phillips, Yu) | Univariate or uncoupled systems


<h2>12. References</h2>
<p>Bai, J., &amp; Ng, S. (2008). Large Dimensional Factor Analysis. <em>Foundations and Trends in Econometrics</em>, 3(2), 89–163.</p>
<p>Barro, R. J., &amp; Sala-i-Martin, X. (1992). Convergence. <em>Journal of Political Economy</em>, 100(2), 223–251.</p>
<p>Engle, R. F., &amp; Granger, C. W. J. (1987). Co-integration and Error Correction: Representation, Estimation, and Testing. <em>Econometrica</em>, 55(2), 251–276.</p>
<p>Johansen, S. (1991). Estimation and Hypothesis Testing of Cointegration Vectors in Gaussian Vector Autoregressive Models. <em>Econometrica</em>, 59(6), 1551–1580.</p>
<p>Phillips, P. C. B. (1991). Optimal Inference in Cointegrated Systems. <em>Econometrica</em>, 59(2), 283–306.</p>
<p>Stock, J. H., &amp; Watson, M. W. (2002). Forecasting Using Principal Components from a Large Number of Predictors. <em>Journal of the American Statistical Association</em>, 97(460), 1167–1179.</p>
<p>Uhlenbeck, G. E., &amp; Ornstein, L. S. (1930). On the Theory of the Brownian Motion. <em>Physical Review</em>, 36(5), 823–841.</p>
<h2>13. Contributing</h2>
<p>We welcome contributions! For contributions, contact via <a href="mailto:isadore.nabi@pm.me">isadore.nabi@pm.me</a></p>
<h3>13.1. Development Guidelines</h3>
<ul>
<li>Follow tidyverse style guide</li>
<li>Document all exported functions with roxygen2</li>
<li>Include unit tests for new functionality</li>
<li>Update vignettes for user-facing changes</li>
</ul>
<h2>14. Citation</h2>
<p>If you use convergenceDFM in your research, please cite:</p>
<pre><code class="language-bibtex">@software{gomez2025convergence,
  author = {Gómez Julián, José Mauricio},
  title = {convergenceDFM: Dynamic Factor Models for Economic Convergence Analysis},
  year = {2025},
  url = {https://github.com/IsadoreNabi/convergenceDFM}
}
</code></pre>
<h2>15. License</h2>
<p>MIT License - see <a href="https://claude.ai/chat/LICENSE">LICENSE</a> file for details.</p>
<hr>
<p><strong>Author:</strong> José Mauricio Gómez Julián, 2025</p></body></html><!--EndFragment-->
</body>
</html># Extended Description for convergenceDFM Package

## 1. Overview

convergenceDFM is an R package that solves a fundamental problem in economic dynamics: **formally testing whether two high-dimensional economic systems converge toward a common equilibrium through latent factor structures**.

At its core, the package addresses situations where you need to determine if disaggregated economic variables (_e.g._, sectoral prices, regional outputs) exhibit mean-reversion toward each other—a question central to economic theory but notoriously difficult to answer with standard tools. The solution combines dimension reduction, state-space modeling, and Bayesian inference to deliver rigorous convergence tests with full uncertainty quantification.

## 2. The Problem

Economic convergence questions arise across many domains:

- **Variable $X$**: A set of theoretical or fundamental values (_e.g._, labor-value prices, long-run equilibrium prices)
- **Variable $Y$**: A set of observed market outcomes (_e.g._, market prices, CPI by sector)
- **Latent Dynamics**: Unobserved common factors driving both $X$ and $Y$ over time

The challenge: How do you determine whether $Y$ systematically reverts toward $X$ when both are high-dimensional, noisy, and driven by latent dynamics?

Traditional approaches fail because:
1. **Curse of dimensionality**: Direct VAR on $K$-dimensional series requires $O(K^2 p)$ parameters
2. **Cointegration tests** assume specific functional forms and struggle with $K > 5$
3. **Cross-sectional regressions** ignore temporal dynamics
4. **Standard factor models** don't test for cross-system coupling

## 3. The Solution

convergenceDFM implements a principled econometric framework that:

1. **Extracts latent factors** from $X$ and $Y$ via Partial Least Squares (PLS), maximizing covariance between factor spaces
2. **Estimates Dynamic Factor Models (DFM)** via VAR on the joint factor space with robust inference
3. **Fits Factor Ornstein-Uhlenbeck processes** to quantify mean-reversion speeds and cross-factor coupling via Bayesian MCMC
4. **Tests convergence formally** through unit-root tests on equilibrium errors, Johansen cointegration, and half-life bounds
5. **Validates robustness** through permutation tests, rotation null tests, jackknife, and reweighting sensitivity

## 4. Key Innovation

*This package represents a methodological contribution to econometrics, providing the first integrated framework for testing multi-system convergence through latent factor dynamics with full Bayesian uncertainty quantification.*

The package's breakthrough lies in recognizing that:

- **PLS factor extraction** yields the optimal low-dimensional representation for detecting cross-system covariance
- **Factor-OU models** with cross-equation coupling $\beta$ directly parameterize the convergence hypothesis
- **Half-lives** $\tau = \frac{\ln(2)}{\kappa}$ where $\kappa = 1 - \phi$ provide interpretable convergence speeds
- **Rotation null tests** on factor spaces provide rigorous significance testing

This enables:
- **Formal hypothesis testing** rather than ad-hoc correlation analysis
- **Interpretable parameters** (half-lives in periods, coupling strengths)
- **Transparent uncertainty propagation** through Bayesian posteriors
- **Robustness verification** through multiple diagnostic tests

### 4.1. Mathematical Framework

#### 4.1.1. Factor Extraction via PLS

Given observed matrices $\mathbf{X} \in \mathbb{R}^{T \times K_x}$ and $\mathbf{Y} \in \mathbb{R}^{T \times K_y}$, we extract factors:

$$
\mathbf{F}_X = \mathbf{X} \mathbf{W}_X, \quad \mathbf{F}_Y = \mathbf{Y} \mathbf{W}_Y
$$

where $\mathbf{W}_X, \mathbf{W}_Y$ maximize $\text{Cov}(\mathbf{F}_X, \mathbf{F}_Y)$ subject to orthonormality constraints. The optimal number of components is selected via cross-validated RMSEP with one-standard-error rule.

#### 4.1.2. Dynamic Factor Model

The joint factor dynamics follow a VAR($p$):

$$
\begin{pmatrix} \mathbf{F}_{X,t} \\ \mathbf{F}_{Y,t} \end{pmatrix} = \mathbf{c} + \sum_{j=1}^{p} \mathbf{A}_j \begin{pmatrix} \mathbf{F}_{X,t-j} \\ \mathbf{F}_{Y,t-j} \end{pmatrix} + \boldsymbol{\varepsilon}_t
$$

Stability requires all eigenvalues of the companion matrix to lie inside the unit circle. Half-lives are computed from eigenvalue moduli $\rho_i$ as $\tau_i = \frac{\ln(0.5)}{\ln(\rho_i)}$.

#### 4.1.3. Factor Ornstein-Uhlenbeck Model

The continuous-time formulation:

$$
d\mathbf{F}_{X,t} = \boldsymbol{\kappa}_X (\boldsymbol{\mu}_X - \mathbf{F}_{X,t}) \, dt + \boldsymbol{\Sigma}_X \, d\mathbf{W}_{X,t}
$$

$$
d\mathbf{F}_{Y,t} = \boldsymbol{\kappa}_Y (\boldsymbol{\mu}_Y - \mathbf{F}_{Y,t}) \, dt + \boldsymbol{\beta} (\mathbf{F}_{X,t} - \boldsymbol{\mu}_X) \, dt + \boldsymbol{\Sigma}_Y \, d\mathbf{W}_{Y,t}
$$

Discretizing with $\Delta t = 1$:

$$
\mathbf{F}_{X,t} = \boldsymbol{\mu}_X + \boldsymbol{\phi}_X \odot (\mathbf{F}_{X,t-1} - \boldsymbol{\mu}_X) + \boldsymbol{\sigma}_X \odot \boldsymbol{\eta}_{X,t}
$$

$$
\mathbf{F}_{Y,t} = \boldsymbol{\mu}_Y + \boldsymbol{\phi}_Y \odot (\mathbf{F}_{Y,t-1} - \boldsymbol{\mu}_Y) + \boldsymbol{\beta} (\mathbf{F}_{X,t-1} - \boldsymbol{\mu}_X) + \boldsymbol{\sigma}_Y \odot \boldsymbol{\eta}_{Y,t}
$$

where $\boldsymbol{\phi} = e^{-\boldsymbol{\kappa}}$, and $\boldsymbol{\beta}$ captures the **cross-factor coupling** (convergence channel).

**Convergence Evidence**: If $\boldsymbol{\kappa}_Y \in (0, 1)$ (equivalently $\boldsymbol{\phi}_Y \in (0, 1)$) and the 95% credible interval lies entirely within this range, we have strong Bayesian evidence for mean-reversion.

### 4.2. Positioning Relative to Existing Methods

We did not find a prior methodology that combines: (i) **PLS to extract convergence-relevant factors** from two high-dimensional systems, (ii) **Factor-OU with cross-system coupling** via Bayesian MCMC, and (iii) an **integrated test suite** for validation. Adjacent traditions each miss at least one piece:

| Method | Limitation |
|--------|------------|
| **Standard DFM** (Stock & Watson, 2002; Bai & Ng, 2008) | Single panel; no cross-system coupling |
| **Cointegration tests** (Engle-Granger, Johansen) | Assumes known vectors or small $K$; no convergence speeds |
| **Beta-convergence** (Barro & Sala-i-Martin, 1992) | Univariate; ignores factor structure |
| **Panel unit root tests** (LLC, IPS) | No factor-based cross-section dependence |
| **Continuous-time OU** (Phillips, Yu) | Univariate or uncoupled systems |

**Novelty claim**: We phrase this as *"to our knowledge, we did not find…"* given the vast adjacent literature.

## 5. Economic Applications

### 5.1. Testing the Labor Theory of Value

The primary application is testing whether market prices converge to labor-value prices:

- **Do market prices converge to labor values?** Test mean-reversion toward embodied labor costs
- **What is the speed of convergence?** Quantify half-lives
- **Is convergence robust?** Validate through permutation, rotation, and sensitivity tests

### 5.2. Sectoral Price Dynamics

By integrating with **Bayesian CPI disaggregation**, the package enables:

- Disaggregate CPI by economic sector using uncertain intermediary weights
- Compare disaggregated prices to sectoral fundamentals
- Test for sector-specific convergence patterns

### 5.3. Regional Economic Convergence

The framework applies to classic regional convergence questions:

- Do poor regions catch up to rich regions? (Barro-style convergence)
- At what speed does convergence occur?
- Is convergence conditional on structural factors?

## 6. Applications Beyond Traditional Economics

The framework generalizes to any domain with the **multi-system convergence problem**:

### 6.1. Finance
Test whether asset prices converge to fundamental values. Estimate mean-reversion speeds for pairs trading strategies. Validate market efficiency hypotheses with rigorous half-life estimation.

### 6.2. Macroeconomic Forecasting
Model the joint dynamics of leading and lagging indicators. Test whether survey expectations converge to realized outcomes. Quantify forecast error mean-reversion.

### 6.3. Environmental Economics
Test whether pollution levels converge toward regulatory targets. Estimate adjustment speeds to environmental policy shocks. Validate sustainability convergence across regions.

### 6.4. Health Economics
Analyze whether regional health outcomes converge to national benchmarks. Test effectiveness of health policy interventions through convergence speed. Study healthcare cost convergence across providers.

## 7. Technical Approach

### 7.1. Core Algorithm

```r
# 1. Diagnose and prepare data
data_clean <- diagnose_data(X_matrix, Y_matrix)

# 2. Extract factors via PLS with optimal component selection
selection <- select_optimal_components_safe(X, Y, max_comp = 5)
factors <- extract_pls_factors(selection)

# 3. Estimate Dynamic Factor Model
dfm_result <- estimate_DFM(factors_data, p = 2, compute_oos = TRUE, hc_type = "HC3")

# 4. Estimate Factor Ornstein-Uhlenbeck model (Stan or fallback)
ou_result <- estimate_factor_OU(factors_data, chains = 4, iter = 2000)

# 5. Run formal convergence tests
convergence_tests <- list(
  unit_root = test_longrun_error(factors_data, ou_result),
  cointegration = test_cointegration_control(factors_data, max_lag = 4),
  ou_posteriors = extract_ou_posteriors(ou_result, confidence = 0.95)
)

# 6. Validate robustness
robustness <- run_convergence_robustness_tests(results, X_matrix, Y_matrix)
```

### 7.2. Model Components

#### Dynamic Factor Model (DFM)
- **VAR estimation** on joint factor space with automatic lag selection via BIC/AIC
- **Stability diagnostics**: Eigenvalue modulus checks, Portmanteau tests for serial correlation
- **Robust inference**: HC0–HC4 heteroskedasticity-consistent standard errors
- **Out-of-sample evaluation**: Expanding window forecast RMSE

#### Factor Ornstein-Uhlenbeck
- **Stan backend** (cmdstanr or rstan) for full Bayesian inference
- **Discrete AR(1) fallback** when Stan unavailable
- **Key parameters**:
  - $\phi_X, \phi_Y$: Autoregressive coefficients (mean-reversion speed)
  - $\mu_X, \mu_Y$: Long-run means
  - $\beta$: Cross-factor coupling matrix (convergence channel)
  - $\sigma_X, \sigma_Y$: Innovation volatilities
- **Derived quantities**: Half-lives, coupling strength, pseudo-$R^2$

### 7.3. Convergence Tests

| Test | Hypothesis | Method |
|------|------------|--------|
| Unit Root (ADF, PP) | $H_0$: Equilibrium errors have unit root | Augmented Dickey-Fuller, Phillips-Perron |
| Johansen Cointegration | $H_0$: No cointegrating relations | Trace and eigenvalue tests |
| OU Posteriors | $H_0$: $\kappa \notin (0,1)$ | 95% credible interval on $1 - \phi$ |
| Half-life Bounds | $H_0$: Convergence too slow | Median half-life < threshold |

### 7.4. Robustness Tests

| Test | Purpose | Method |
|------|---------|--------|
| Permutation | Signal vs. noise | Permute Y factors, compare coupling strength |
| Rotation Null | Factor space significance | Random orthogonal rotations, compare metrics |
| Jackknife | Observation influence | Leave-one-out stability |
| Reweighting | Prior sensitivity | Alternative sectoral weights |
| Sensitivity Analysis | Weighting scheme robustness | Multiple aggregation schemes |

### 7.5. Key Metrics

#### Convergence Index
Geometric mean of:
- **Kappa score**: score = 𝟙[κ₉₅%CI ⊂ (0,1)]
- **Cointegration score**: $\min(n_{coint} / (n_{vars} - 1), 1)$
- **Half-life score**: Sigmoid transform of median half-life

#### Robustness Index
Geometric mean of:
- **Permutation score**: Sigmoid transform of z-score
- **Reweighting score**: $\exp(-2 \cdot \text{CV}_{coupling})$
- **Jackknife score**: Retention rate

#### Global Index
$$\text{Global} = \sqrt{\text{Convergence} \times \text{Robustness}}$$

**Interpretation**:

| Global Index | Verdict |
|--------------|---------|
| > 0.7 | Very strong evidence |
| 0.6–0.7 | Solid evidence |
| 0.5–0.6 | Moderate evidence |
| < 0.5 | Insufficient evidence |

## 8. Installation

```r
# Install from GitHub
devtools::install_github("IsadoreNabi/convergenceDFM")

# For full functionality, also install Stan backend
install.packages("cmdstanr", repos = c("https://mc-stan.org/r-packages/", getOption("repos")))
cmdstanr::install_cmdstan()

# Or use rstan
install.packages("rstan")
```

### 8.1. Dependencies

**Required:**
- `vars`: VAR estimation
- `pls`: Partial Least Squares
- `dplyr`, `tidyr`, `readxl`: Data manipulation
- `stringr`, `magrittr`: Utilities

**Suggested (for full functionality):**
- `cmdstanr` or `rstan`: Bayesian OU estimation
- `urca`: Unit root and cointegration tests
- `zoo`: Time series utilities

## 9. Quick Start

```r
library(convergenceDFM)

# Run complete pipeline
results <- run_complete_factor_analysis_robust(
  X_matrix = labor_values,      # K-sector theoretical values
  Y_matrix = market_prices,     # K-sector observed prices
  max_comp = 3,                 # Max PLS components
  dfm_lags = 2,                 # VAR lag order
  ou_chains = 4,                # MCMC chains
  ou_iter = 2000,               # MCMC iterations per chain
  run_convergence_tests = TRUE,
  verbose = TRUE
)

# Access results
print(results$factor_ou$half_lives_Y)      # Convergence speeds
print(results$convergence_tests$indices)   # Test scores

# Visualize
visualize_factor_dynamics(
  dfm_result = results$dfm,
  ou_result = results$factor_ou,
  factors_data = results$factors
)
```

### 9.1. With CPI Disaggregation

```r
# Include Bayesian CPI disaggregation
results <- run_complete_factor_analysis_robust(
  X_matrix = labor_values,
  Y_matrix = market_prices,
  path_cpi = "data/cpi.xlsx",
  path_weights = "data/weights.xlsx",
  max_comp = 3,
  verbose = TRUE
)

# Run robustness tests
robustness <- run_convergence_robustness_tests(
  results_robust = results,
  X_matrix = labor_values,
  Y_matrix = market_prices,
  path_cpi = "data/cpi.xlsx",
  path_weights = "data/weights.xlsx",
  run_permutation = TRUE,
  run_reweighting = TRUE,
  run_jackknife = TRUE,
  verbose = TRUE
)
```

## 10. Interpretation Guide

### 10.1. Half-Lives

| Half-life (periods) | Interpretation |
|---------------------|----------------|
| < 2 | Very fast convergence |
| 2–5 | Fast convergence |
| 5–10 | Moderate convergence |
| 10–20 | Slow convergence |
| > 20 | Very slow / no convergence |

### 10.2. Coupling Strength ($\|\beta\|_F$)

| Coupling | Interpretation |
|----------|----------------|
| > 0.5 | Strong X→Y transmission |
| 0.2–0.5 | Moderate transmission |
| < 0.2 | Weak transmission |

### 10.3. Test p-values

| p-value | Interpretation |
|---------|----------------|
| < 0.01 | Very strong evidence against null |
| 0.01–0.05 | Strong evidence |
| 0.05–0.10 | Moderate evidence |
| > 0.10 | Insufficient evidence |

## 11. Documentation

### 11.1. Main Functions

| Function | Description |
|----------|-------------|
| `run_complete_factor_analysis_robust()` | End-to-end pipeline |
| `diagnose_data()` | Data validation and preparation |
| `select_optimal_components_safe()` | PLS component selection |
| `estimate_DFM()` | Dynamic Factor Model estimation |
| `estimate_factor_OU()` | Factor OU model (Stan or fallback) |
| `test_cointegration_control()` | Johansen cointegration test |
| `test_longrun_error()` | Unit root tests on equilibrium errors |
| `extract_ou_posteriors()` | Extract OU posteriors with credible intervals |
| `run_convergence_robustness_tests()` | Full robustness test suite |
| `test_permutation_robustness()` | Permutation-based validation |
| `rotation_null_test()` | Factor space rotation null |
| `visualize_factor_dynamics()` | Visualization utilities |

## 12. References

Bai, J., & Ng, S. (2008). Large Dimensional Factor Analysis. *Foundations and Trends in Econometrics*, 3(2), 89–163.

Barro, R. J., & Sala-i-Martin, X. (1992). Convergence. *Journal of Political Economy*, 100(2), 223–251.

Engle, R. F., & Granger, C. W. J. (1987). Co-integration and Error Correction: Representation, Estimation, and Testing. *Econometrica*, 55(2), 251–276.

Johansen, S. (1991). Estimation and Hypothesis Testing of Cointegration Vectors in Gaussian Vector Autoregressive Models. *Econometrica*, 59(6), 1551–1580.

Phillips, P. C. B. (1991). Optimal Inference in Cointegrated Systems. *Econometrica*, 59(2), 283–306.

Stock, J. H., & Watson, M. W. (2002). Forecasting Using Principal Components from a Large Number of Predictors. *Journal of the American Statistical Association*, 97(460), 1167–1179.

Uhlenbeck, G. E., & Ornstein, L. S. (1930). On the Theory of the Brownian Motion. *Physical Review*, 36(5), 823–841.

## 13. Contributing

We welcome contributions! For contributions, contact via [[isadore.nabi@pm.me](mailto:isadore.nabi@pm.me)](mailto:isadore.nabi@pm.me)

### 13.1. Development Guidelines

- Follow tidyverse style guide
- Document all exported functions with roxygen2
- Include unit tests for new functionality
- Update vignettes for user-facing changes

## 14. Citation

If you use convergenceDFM in your research, please cite:

```bibtex
@software{gomez2025convergence,
  author = {Gómez Julián, José Mauricio},
  title = {convergenceDFM: Dynamic Factor Models for Economic Convergence Analysis},
  year = {2025},
  url = {https://github.com/IsadoreNabi/convergenceDFM}
}
```

## 15. License

MIT License - see [[LICENSE](https://claude.ai/chat/LICENSE)](LICENSE) file for details.

---

**Author:** José Mauricio Gómez Julián, 2025