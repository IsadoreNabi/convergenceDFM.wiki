<html>
<body>
<!--StartFragment--><html><head></head><body><h1>Extended Description for convergenceDFM Package</h1>
<h2>1. Overview</h2>
<p>convergenceDFM is an R package that solves a fundamental problem in economic dynamics: <strong>formally testing whether two high-dimensional economic systems converge toward a common equilibrium through latent factor structures</strong>.</p>
<p>At its core, the package addresses situations where you need to determine if disaggregated economic variables (e.g., sectoral prices, regional outputs) exhibit mean-reversion toward each other—a question central to economic theory but notoriously difficult to answer with standard tools. The solution combines dimension reduction, state-space modeling, and Bayesian inference to deliver rigorous convergence tests with full uncertainty quantification.</p>
<h2>2. The Problem</h2>
<p>Economic convergence questions arise across many domains:</p>
<ul>
<li><strong>Variable $X$</strong>: A set of theoretical or fundamental values (e.g., labor-value prices, long-run equilibrium prices)</li>
<li><strong>Variable $Y$</strong>: A set of observed market outcomes (e.g., market prices, CPI by sector)</li>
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
<p><strong>Convergence Evidence</strong>: If $\boldsymbol{\kappa}_Y \in (0, 1)$ (equivalently $$\boldsymbol{\phi}_Y \in (0, 1)$$) and the 95% credible interval lies entirely within this range, we have strong Bayesian evidence for mean-reversion.</p>
<h3>4.2. Summary of Related Methods and Where This Package Fits</h3>
<p><strong>Problem.</strong> You want to test whether an <strong>observed system</strong> $Y_{t,k}$ (e.g., market prices by sector) <strong>converges</strong> toward a <strong>reference system</strong> $X_{t,k}$ (e.g., theoretical equilibrium prices), where both are <strong>high-dimensional</strong> ($K \gg 5$) and exhibit <strong>latent common dynamics</strong>. The challenge is <strong>testing convergence formally</strong> while <strong>controlling dimensionality</strong> and <strong>quantifying uncertainty</strong>.</p>
<p><strong>What this package does.</strong> The package:</p>
<ol>
<li><strong>Reduces dimensionality</strong> via <strong>PLS factor extraction</strong>, yielding low-dimensional representations $\mathbf{F}_X$ and $\mathbf{F}_Y$ that maximally covary</li>
<li><strong>Models joint dynamics</strong> via <strong>VAR-based DFM</strong> with automatic lag selection, stability checks, and robust HC inference</li>
<li><strong>Estimates mean-reversion</strong> via <strong>Factor-OU models</strong> in Stan (or AR(1) fallback), yielding posteriors on $\phi$, half-lives, and cross-factor coupling $\beta$</li>
<li><strong>Tests convergence formally</strong> through unit-root tests, Johansen cointegration, and credible interval checks on $\kappa = 1 - \phi$</li>
<li><strong>Validates robustness</strong> via permutation tests, rotation null tests, jackknife, and reweighting sensitivity</li>
</ol>
<p><strong>What we did <em>not</em> find in the literature.</strong> We did not find a prior, named methodology that (i) uses <strong>PLS to extract convergence-relevant factors</strong> from two high-dimensional systems, (ii) estimates a <strong>Factor-OU model with cross-system coupling</strong> via Bayesian MCMC, and (iii) provides an <strong>integrated test suite</strong> combining formal convergence tests with robustness validation. There are adjacent traditions, but each misses at least one piece:</p>
<ul>
<li>
<p><strong>Standard Dynamic Factor Models</strong> (Stock &amp; Watson, 2002; Bai &amp; Ng, 2008). These extract factors from a <strong>single panel</strong> and model their AR dynamics. They do not test for <strong>convergence between two systems</strong> nor estimate <strong>cross-factor coupling</strong> parameters. Our DFM module extends this by modeling <strong>joint</strong> $(\mathbf{F}_X, \mathbf{F}_Y)$ dynamics and testing for off-diagonal transmission.</p>
</li>
<li>
<p><strong>Cointegration tests</strong> (Engle-Granger, 1987; Johansen, 1991). These test for long-run equilibrium relationships but assume <strong>known cointegrating vectors</strong> or <strong>small system dimension</strong>. Johansen's trace test becomes unreliable for $K &gt; 5$ and doesn't directly estimate <strong>convergence speeds</strong>. Our Factor-OU approach provides explicit half-life estimates with credible intervals.</p>
</li>
<li>
<p><strong>Beta-convergence regressions</strong> (Barro &amp; Sala-i-Martin, 1992). The classic $\Delta y_t = \alpha + \beta y_{t-1} + \varepsilon$ tests for mean-reversion but is <strong>univariate</strong> and doesn't account for <strong>latent factor structure</strong> or <strong>cross-system dynamics</strong>. Our framework nests this as a special case while allowing multivariate, factor-based convergence.</p>
</li>
<li>
<p><strong>Panel unit root tests</strong> (Levin-Lin-Chu, Im-Pesaran-Shin). These pool cross-sectional units to test for unit roots but don't model <strong>cross-section dependence through factors</strong> or test <strong>convergence to a reference system</strong>. Our approach explicitly models the factor structure that generates cross-section dependence.</p>
</li>
<li>
<p><strong>Continuous-time econometrics</strong> (Phillips, 1991; Yu, 2014). OU processes are well-studied but typically applied to <strong>univariate</strong> series or <strong>uncoupled multivariate</strong> systems. We extend to <strong>cross-system coupling</strong> where $Y$'s mean-reversion depends on deviations in $X$.</p>
</li>
</ul>
<p><strong>Takeaway.</strong> To our knowledge, the package provides a <strong>new, integrated</strong> approach to the "multi-system convergence" problem: it uses <strong>PLS factor extraction</strong> to handle dimensionality, <strong>Factor-OU with cross-coupling</strong> to parameterize convergence, <strong>Bayesian MCMC</strong> for inference, and a <strong>comprehensive test suite</strong> for validation. This combination distinguishes it from standard DFM, cointegration tests, beta-convergence, and panel unit root methods.</p>
<h3>4.3. References</h3>
<p>Bai, J., &amp; Ng, S. (2008). Large Dimensional Factor Analysis. <em>Foundations and Trends in Econometrics</em>, 3(2), 89–163.</p>
<p>Barro, R. J., &amp; Sala-i-Martin, X. (1992). Convergence. <em>Journal of Political Economy</em>, 100(2), 223–251.</p>
<p>Engle, R. F., &amp; Granger, C. W. J. (1987). Co-integration and Error Correction: Representation, Estimation, and Testing. <em>Econometrica</em>, 55(2), 251–276.</p>
<p>Johansen, S. (1991). Estimation and Hypothesis Testing of Cointegration Vectors in Gaussian Vector Autoregressive Models. <em>Econometrica</em>, 59(6), 1551–1580.</p>
<p>Phillips, P. C. B. (1991). Optimal Inference in Cointegrated Systems. <em>Econometrica</em>, 59(2), 283–306.</p>
<p>Stock, J. H., &amp; Watson, M. W. (2002). Forecasting Using Principal Components from a Large Number of Predictors. <em>Journal of the American Statistical Association</em>, 97(460), 1167–1179.</p>
<p>Uhlenbeck, G. E., &amp; Ornstein, L. S. (1930). On the Theory of the Brownian Motion. <em>Physical Review</em>, 36(5), 823–841.</p>
<h4>4.3.1. Notes on Scope and Claims</h4>
<ul>
<li>
<p><strong>On novelty.</strong> Because adjacent areas are vast, we phrase novelty as <strong>"to our knowledge, we did not find …"</strong> rather than an absolute first. The distinctive combination here is: <strong>(i)</strong> PLS-based <strong>factor extraction for two systems</strong>, <strong>(ii)</strong> <strong>Factor-OU with cross-coupling</strong> estimated via Bayesian MCMC, and <strong>(iii)</strong> an <strong>integrated convergence test suite</strong> with robustness validation.</p>
</li>
<li>
<p><strong>On economic applications.</strong> The primary application is testing the Labor Theory of Value hypothesis—whether market prices converge to labor-value prices across sectors. However, the framework generalizes to any two-system convergence question (regional convergence, price-cost convergence, etc.).</p>
</li>
</ul>
<h2>5. Economic Applications</h2>
<h3>5.1. Testing the Labor Theory of Value</h3>
<p>This package enables rigorous testing of fundamental economic hypotheses:</p>
<ul>
<li><strong>Do market prices converge to labor values?</strong> Test whether sectoral market prices exhibit mean-reversion toward embodied labor costs</li>
<li><strong>What is the speed of convergence?</strong> Quantify half-lives: how many periods for 50% adjustment?</li>
<li><strong>Is convergence robust?</strong> Validate findings through permutation, rotation, and sensitivity tests</li>
</ul>
<p>These are questions that have been debated for centuries but couldn't be tested rigorously with existing tools. The package provides the first formal statistical framework for this class of hypotheses.</p>
<h3>5.2. Sectoral Price Dynamics</h3>
<p>By integrating with <strong>Bayesian CPI disaggregation</strong>, the package enables:</p>
<ul>
<li><strong>Disaggregate CPI by economic sector</strong> using uncertain intermediary weights</li>
<li><strong>Compare disaggregated prices</strong> to sectoral fundamentals</li>
<li><strong>Test for sector-specific convergence patterns</strong></li>
</ul>
<h3>5.3. Regional Economic Convergence</h3>
<p>The framework applies to classic regional convergence questions:</p>
<ul>
<li><strong>Do poor regions catch up to rich regions?</strong> (Barro-style convergence)</li>
<li><strong>At what speed does convergence occur?</strong></li>
<li><strong>Is convergence conditional on structural factors?</strong></li>
</ul>
<h2>6. Applications Beyond Traditional Economics</h2>
<p>The framework generalizes to any domain with the <strong>multi-system convergence problem</strong>:</p>
<h3>6.1. Finance</h3>
<p>Test whether asset prices converge to fundamental values. Estimate mean-reversion speeds for pairs trading strategies. Validate market efficiency hypotheses with rigorous half-life estimation.</p>
<h3>6.2. Macroeconomic Forecasting</h3>
<p>Model the joint dynamics of leading and lagging indicators. Test whether survey expectations converge to realized outcomes. Quantify forecast error mean-reversion.</p>
<h3>6.3. Environmental Economics</h3>
<p>Test whether pollution levels converge toward regulatory targets. Estimate adjustment speeds to environmental policy shocks. Validate sustainability convergence across regions.</p>
<h3>6.4. Health Economics</h3>
<p>Analyze whether regional health outcomes converge to national benchmarks. Test effectiveness of health policy interventions through convergence speed. Study healthcare cost convergence across providers.</p>
<h2>7. Technical Approach</h2>
<h3>7.1. Core Algorithm</h3>
<pre><code class="language-r"># 1. Diagnose and prepare data
data_clean &lt;- diagnose_data(X_matrix, Y_matrix)

# 2. Extract factors via PLS with optimal component selection
selection &lt;- select_optimal_components_safe(X, Y, max_comp = 5)
factors &lt;- extract_pls_factors(selection)

# 3. Estimate Dynamic Factor Model
dfm_result &lt;- estimate_DFM(factors_data, p = 2, compute_oos = TRUE, hc_type = "HC3")

# 4. Estimate Factor Ornstein-Uhlenbeck model (Stan or fallback)
ou_result &lt;- estimate_factor_OU(factors_data, chains = 4, iter = 2000)

# 5. Run formal convergence tests
convergence_tests &lt;- list(
  unit_root = test_longrun_error(factors_data, ou_result),
  cointegration = test_cointegration_control(factors_data, max_lag = 4),
  ou_posteriors = extract_ou_posteriors(ou_result, confidence = 0.95)
)

# 6. Validate robustness
robustness &lt;- run_convergence_robustness_tests(results, X_matrix, Y_matrix)
</code></pre>
<h3>7.2. Model Components</h3>
<h4>Dynamic Factor Model (DFM)</h4>
<ul>
<li><strong>VAR estimation</strong> on joint factor space with automatic lag selection via BIC/AIC</li>
<li><strong>Stability diagnostics</strong>: Eigenvalue modulus checks, Portmanteau tests for serial correlation</li>
<li><strong>Robust inference</strong>: HC0–HC4 heteroskedasticity-consistent standard errors</li>
<li><strong>Out-of-sample evaluation</strong>: Expanding window forecast RMSE</li>
</ul>
<h4>Factor Ornstein-Uhlenbeck</h4>
<ul>
<li><strong>Stan backend</strong> (cmdstanr or rstan) for full Bayesian inference</li>
<li><strong>Discrete AR(1) fallback</strong> when Stan unavailable</li>
<li><strong>Key parameters</strong>:
<ul>
<li>$\phi_X, \phi_Y$: Autoregressive coefficients (mean-reversion speed)</li>
<li>$\mu_X, \mu_Y$: Long-run means</li>
<li>$\beta$: Cross-factor coupling matrix (convergence channel)</li>
<li>$\sigma_X, \sigma_Y$: Innovation volatilities</li>
</ul>
</li>
<li><strong>Derived quantities</strong>: Half-lives, coupling strength, pseudo-$R^2$</li>
</ul>
<h3>7.3. Convergence Tests</h3>

Test | Hypothesis | Method
-- | -- | --
Unit Root (ADF, PP) | $H_0$: Equilibrium errors have unit root | Augmented Dickey-Fuller, Phillips-Perron
Johansen Cointegration | $H_0$: No cointegrating relations | Trace and eigenvalue tests
OU Posteriors | $H_0$: $\kappa \notin (0,1)$ | 95% credible interval on $1 - \phi$
Half-life Bounds | $H_0$: Convergence too slow | Median half-life < threshold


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
<h2>Author</h2>
<p><strong>José Mauricio Gómez Julián</strong><br>
2025</p>
<hr></body></html><!--EndFragment-->
</body>
</html># Extended Description for convergenceDFM Package

## 1. Overview

convergenceDFM is an R package that solves a fundamental problem in economic dynamics: **formally testing whether two high-dimensional economic systems converge toward a common equilibrium through latent factor structures**.

At its core, the package addresses situations where you need to determine if disaggregated economic variables (e.g., sectoral prices, regional outputs) exhibit mean-reversion toward each other—a question central to economic theory but notoriously difficult to answer with standard tools. The solution combines dimension reduction, state-space modeling, and Bayesian inference to deliver rigorous convergence tests with full uncertainty quantification.

## 2. The Problem

Economic convergence questions arise across many domains:

- **Variable $X$**: A set of theoretical or fundamental values (e.g., labor-value prices, long-run equilibrium prices)
- **Variable $Y$**: A set of observed market outcomes (e.g., market prices, CPI by sector)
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


### 4.2. Summary of Related Methods and Where This Package Fits

**Problem.** You want to test whether an **observed system** $Y_{t,k}$ (e.g., market prices by sector) **converges** toward a **reference system** $X_{t,k}$ (e.g., theoretical equilibrium prices), where both are **high-dimensional** ($K \gg 5$) and exhibit **latent common dynamics**. The challenge is **testing convergence formally** while **controlling dimensionality** and **quantifying uncertainty**.

**What this package does.** The package:

1. **Reduces dimensionality** via **PLS factor extraction**, yielding low-dimensional representations $\mathbf{F}_X$ and $\mathbf{F}_Y$ that maximally covary
2. **Models joint dynamics** via **VAR-based DFM** with automatic lag selection, stability checks, and robust HC inference
3. **Estimates mean-reversion** via **Factor-OU models** in Stan (or AR(1) fallback), yielding posteriors on $\phi$, half-lives, and cross-factor coupling $\beta$
4. **Tests convergence formally** through unit-root tests, Johansen cointegration, and credible interval checks on $\kappa = 1 - \phi$
5. **Validates robustness** via permutation tests, rotation null tests, jackknife, and reweighting sensitivity

**What we did *not* find in the literature.** We did not find a prior, named methodology that (i) uses **PLS to extract convergence-relevant factors** from two high-dimensional systems, (ii) estimates a **Factor-OU model with cross-system coupling** via Bayesian MCMC, and (iii) provides an **integrated test suite** combining formal convergence tests with robustness validation. There are adjacent traditions, but each misses at least one piece:

* **Standard Dynamic Factor Models** (Stock & Watson, 2002; Bai & Ng, 2008). These extract factors from a **single panel** and model their AR dynamics. They do not test for **convergence between two systems** nor estimate **cross-factor coupling** parameters. Our DFM module extends this by modeling **joint** $(\mathbf{F}_X, \mathbf{F}_Y)$ dynamics and testing for off-diagonal transmission.

* **Cointegration tests** (Engle-Granger, 1987; Johansen, 1991). These test for long-run equilibrium relationships but assume **known cointegrating vectors** or **small system dimension**. Johansen's trace test becomes unreliable for $K > 5$ and doesn't directly estimate **convergence speeds**. Our Factor-OU approach provides explicit half-life estimates with credible intervals.

* **Beta-convergence regressions** (Barro & Sala-i-Martin, 1992). The classic $\Delta y_t = \alpha + \beta y_{t-1} + \varepsilon$ tests for mean-reversion but is **univariate** and doesn't account for **latent factor structure** or **cross-system dynamics**. Our framework nests this as a special case while allowing multivariate, factor-based convergence.

* **Panel unit root tests** (Levin-Lin-Chu, Im-Pesaran-Shin). These pool cross-sectional units to test for unit roots but don't model **cross-section dependence through factors** or test **convergence to a reference system**. Our approach explicitly models the factor structure that generates cross-section dependence.

* **Continuous-time econometrics** (Phillips, 1991; Yu, 2014). OU processes are well-studied but typically applied to **univariate** series or **uncoupled multivariate** systems. We extend to **cross-system coupling** where $Y$'s mean-reversion depends on deviations in $X$.

**Takeaway.** To our knowledge, the package provides a **new, integrated** approach to the "multi-system convergence" problem: it uses **PLS factor extraction** to handle dimensionality, **Factor-OU with cross-coupling** to parameterize convergence, **Bayesian MCMC** for inference, and a **comprehensive test suite** for validation. This combination distinguishes it from standard DFM, cointegration tests, beta-convergence, and panel unit root methods.


### 4.3. References

Bai, J., & Ng, S. (2008). Large Dimensional Factor Analysis. *Foundations and Trends in Econometrics*, 3(2), 89–163.

Barro, R. J., & Sala-i-Martin, X. (1992). Convergence. *Journal of Political Economy*, 100(2), 223–251.

Engle, R. F., & Granger, C. W. J. (1987). Co-integration and Error Correction: Representation, Estimation, and Testing. *Econometrica*, 55(2), 251–276.

Johansen, S. (1991). Estimation and Hypothesis Testing of Cointegration Vectors in Gaussian Vector Autoregressive Models. *Econometrica*, 59(6), 1551–1580.

Phillips, P. C. B. (1991). Optimal Inference in Cointegrated Systems. *Econometrica*, 59(2), 283–306.

Stock, J. H., & Watson, M. W. (2002). Forecasting Using Principal Components from a Large Number of Predictors. *Journal of the American Statistical Association*, 97(460), 1167–1179.

Uhlenbeck, G. E., & Ornstein, L. S. (1930). On the Theory of the Brownian Motion. *Physical Review*, 36(5), 823–841.


#### 4.3.1. Notes on Scope and Claims

* **On novelty.** Because adjacent areas are vast, we phrase novelty as **"to our knowledge, we did not find …"** rather than an absolute first. The distinctive combination here is: **(i)** PLS-based **factor extraction for two systems**, **(ii)** **Factor-OU with cross-coupling** estimated via Bayesian MCMC, and **(iii)** an **integrated convergence test suite** with robustness validation.

* **On economic applications.** The primary application is testing the Labor Theory of Value hypothesis—whether market prices converge to labor-value prices across sectors. However, the framework generalizes to any two-system convergence question (regional convergence, price-cost convergence, etc.).


## 5. Economic Applications

### 5.1. Testing the Labor Theory of Value

This package enables rigorous testing of fundamental economic hypotheses:

- **Do market prices converge to labor values?** Test whether sectoral market prices exhibit mean-reversion toward embodied labor costs
- **What is the speed of convergence?** Quantify half-lives: how many periods for 50% adjustment?
- **Is convergence robust?** Validate findings through permutation, rotation, and sensitivity tests

These are questions that have been debated for centuries but couldn't be tested rigorously with existing tools. The package provides the first formal statistical framework for this class of hypotheses.

### 5.2. Sectoral Price Dynamics

By integrating with **Bayesian CPI disaggregation**, the package enables:

- **Disaggregate CPI by economic sector** using uncertain intermediary weights
- **Compare disaggregated prices** to sectoral fundamentals
- **Test for sector-specific convergence patterns**

### 5.3. Regional Economic Convergence

The framework applies to classic regional convergence questions:

- **Do poor regions catch up to rich regions?** (Barro-style convergence)
- **At what speed does convergence occur?**
- **Is convergence conditional on structural factors?**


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
- **Kappa score**: $\text{score} = \mathbb{1}[\kappa_{95\%CI} \subset (0,1)]$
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


## 10. Real-World Impact

By providing the first rigorous framework for multi-system convergence testing, this package opens new analytical frontiers:

- **Heterodox economists** can formally test the Labor Theory of Value with modern econometric tools
- **Policy analysts** can quantify convergence speeds for regional development programs
- **Financial researchers** can estimate mean-reversion parameters for trading strategies
- **Macroeconomists** can validate structural models against observed dynamics

The framework's generality means it applies wherever you need to test whether one high-dimensional system converges toward another—from price theory to regional economics to environmental policy.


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


## 12. Interpretation Guide

### 12.1. Half-Lives

| Half-life (periods) | Interpretation |
|---------------------|----------------|
| < 2 | Very fast convergence |
| 2–5 | Fast convergence |
| 5–10 | Moderate convergence |
| 10–20 | Slow convergence |
| > 20 | Very slow / no convergence |

### 12.2. Coupling Strength ($\|\beta\|_F$)

| Coupling | Interpretation |
|----------|----------------|
| > 0.5 | Strong X→Y transmission |
| 0.2–0.5 | Moderate transmission |
| < 0.2 | Weak transmission |

### 12.3. Test p-values

| p-value | Interpretation |
|---------|----------------|
| < 0.01 | Very strong evidence against null |
| 0.01–0.05 | Strong evidence |
| 0.05–0.10 | Moderate evidence |
| > 0.10 | Insufficient evidence |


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


## Author

**José Mauricio Gómez Julián**  
2025

---