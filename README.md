# Gaussian-Rate Generalized Time-Varying Logistic Model (GTVLM)

Replication code, standalone real-data application toolkit, and documentation for:

> **Betrouni, R., & Kernane, T.** *A Logistic Growth Model with a Gaussian Time-Varying Rate for Adapting Cell and Microbial Populations.* Submitted to *Bulletin of Mathematical Biology* (Springer).

---

## Repository Contents

* **`gtvlm_gauss_realdata.R`** — Standalone, user-ready R toolkit exclusively for the Gaussian-rate GTVLM. Extracts the core analytical, bounded Latin hypercube multi-start estimation, bootstrap, forecasting, and plotting functions into a single interface (`gtvlm_fit_forecast()`) for applying the model to any real dataset.
* **`GTVLM_user_appl.R`** — Ready-to-run **Start Usage** template prepared for end users, demonstrating how to load `gtvlm_gauss_realdata.R`, supply custom real-data vectors `(time, response)`, estimate parameters and goodness-of-fit metrics, compute `h.ahead` future predictions, and generate trajectory and growth-rate plots.
* **`R_Code_BMB_refactored.R`** — Master self-contained R replication script reproducing all manuscript Monte Carlo simulations (Tables 2–4), empirical benchmarks on KCL-22 leukemia cell cultures (Tables 5–6, `Fig1.eps`, `Fig2.eps`), and high-resolution microbial plate-reader curves (Tables 7–10, `Fig3.eps`, `Fig4.eps`).
* **`README.md`** — Repository documentation, user quick-start guide, manuscript replication instructions, data provenance, mathematical nomenclature, and exact optimization box bounds.

---

## Requirements & Installation

* **R** ($\ge 4.2.0$ recommended)
* **For applying GTVLM to your own real data (`gtvlm_gauss_realdata.R`, `GTVLM_user_appl.R`):**
  * CRAN package: `ggplot2`
  * Base R packages: `stats`, `parallel`
* **Additional package for full manuscript replication (`R_Code_BMB_refactored.R`):**
  * CRAN package: `growthcurver` (provides the microbial `growthdata` dataset)
  * Base R packages: `tools`, `grid`

Install the required CRAN packages in R:
```r
install.packages(c("ggplot2", "growthcurver"))
```

---

## Start Usage: Applying GTVLM to Your Own Real Data

External users who want to fit the Gaussian-rate GTVLM to their own empirical time series can start directly with **`GTVLM_user_appl.R`**, which sources **`gtvlm_gauss_realdata.R`**.

### Option 1: Run the Prepared Starter Script
Open `GTVLM_user_appl.R`, replace the input `time` and `response` vectors with your dataset, adjust `h.ahead` (and optional arguments), and run:
```r
source("GTVLM_user_appl.R")
```

### Option 2: Direct Call via `gtvlm_fit_forecast()`
```r
source("gtvlm_gauss_realdata.R")

res <- gtvlm_fit_forecast(
  time        = my_time,        # Numeric time vector (e.g., hours, days, years)
  response    = my_values,      # Observed counts, optical density, or cumulative totals
  h.ahead     = 4,              # Number of future steps to forecast (default = 4)
  dt          = NULL,           # Auto-inferred from time spacing, or set e.g. dt = 1
  K_fixed     = NULL,           # Set numeric value if carrying capacity K is known
  error_scale = "identity",     # Use "log" for multiplicative counting noise
  n_starts    = 40L,            # Number of Latin hypercube multi-starts
  conf_band   = FALSE,          # Set TRUE for 95% parametric bootstrap bands
  B_boot      = 200L,           # Bootstrap replicates (when conf_band = TRUE)
  plot        = TRUE,           # Plot observed data + fitted curve + h.ahead forecast
  plot_rate   = TRUE,           # Also plot inferred Gaussian growth rate r(t)
  xlab        = "Time",
  ylab        = "Observed Growth",
  save_plot   = NULL            # Optional export path, e.g. "gtvlm_forecast.eps" or ".png"
)
```

### Key Outputs Returned by `gtvlm_fit_forecast()`
* **`res$parameters`** — Estimated parameters $(\hat{K}, \hat{y}_0, \hat{A}, \hat{t}_0, \hat{\sigma})$ on both relative and original time scales.
* **`res$properties`** — Derived theoretical and biological quantities: $R_\infty$, effective asymptote $\hat{K}_{\mathrm{eff}}$, saturation ratio $\hat{\rho}$, unique inflection point $\hat{t}^*$, inflection height $\hat{y}(\hat{t}^*)$, peak velocity $\hat{y}'(\hat{t}^*)$, characteristic hitting and doubling times ($\hat{t}_{K/2}$, $\hat{t}_{\mathrm{DT}}$, $\hat{t}_{\mathrm{DT},\min}$), and parametric vs. empirical AUC.
* **`res$metrics`** — Goodness-of-fit and penalized-likelihood criteria: `MSE`, `RMSE`, `MAE`, `R2`, `Adj_R2`, `AIC`, `BIC`, and `AICc` (plus `res$metrics_est` on the log scale when `error_scale = "log"`).
* **`res$predictions`** — Future predictions $\hat{y}(t)$ and growth rates $\hat{r}(t)$ for `h.ahead` steps (or custom `future_times`), with bootstrap confidence intervals when `conf_band = TRUE`.
* **`res$plot_trajectory` & `res$plot_rate`** — Customizable `ggplot2` objects showing observed real data, the fitted curve, future predictions, $\hat{K}_{\mathrm{eff}}$, and the inferred Gaussian rate $\hat{r}(t)$.

---

## Reproducing the Manuscript Results

To reproduce the complete simulation benchmarks and empirical case studies from the paper:

1. Open `R_Code_BMB_refactored.R` and enable the desired sections in the **Global Execution Configuration** block at the top of the script:
   ```r
   RUN_PART_1A_RECOVERY     <- TRUE   # Table 2: Monte Carlo parameter recovery
   RUN_PART_1B_COMP         <- TRUE   # Table 3: Scenario 1 cross-model comparison
   RUN_PART_1C_NEUTRAL      <- TRUE   # Table 4: Model-neutral Gamma-rate DGP
   RUN_PART_2_KCL22         <- TRUE   # Tables 5-6, Fig1.eps, Fig2.eps
   RUN_PART_3_MICROBIAL     <- TRUE   # Tables 7-10, Fig3.eps, Fig4.eps
   ```
2. Configure replication counts and options as needed:
   * `N_MC_RECOVERY`, `N_MC_COMP`, `N_MC_NEUTRAL`: Set to `200L` for the manuscript's Monte Carlo tables (default `100L` for faster runs).
   * `B_BOOT_KCL22`, `B_BOOT_WELLA1`: Set to `500L` for parametric and replicate-level wild cluster bootstrap confidence intervals.
   * `INCLUDE_PWLINEAR`: `TRUE` (includes the closed-form two-segment Piecewise-Linear NLS competitor).
   * `WELLS_MODE`: `"rowA"` (Wells `A1`–`A12`, as reported in the manuscript) or `"all96"` (extends the identical pipeline to all 96 wells `A1`–`H12`).
3. Source the script:
   ```r
   source("R_Code_BMB_refactored.R")
   ```

---

## Data Sources & Provenance

1. **KCL-22 Leukemia Cell Adaptation Assays (Application 1):**
   * Source: Lindström & Friedman (2020), *BMC Bioinformatics* 21:583 (`https://github.com/Sandalmoth/ratrack`).
   * File: `kcl22.csv` (verified MD5 checksum: `d96e7d7b8f64c22feb6d18dd44fb19e5`).
   * The script checks for a local `kcl22.csv` first and automatically downloads and extracts the official `ratrack` archive if not present.
2. **Microbial Plate-Reader Curves (Application 2):**
   * Source: `growthdata` dataset distributed with the CRAN R package `growthcurver` (Sprouffske & Wagner, 2016, *BMC Bioinformatics* 17:172).

---

## Methodological & Reproducibility Safeguards

* **Leakage-Free Validation:** All cross-validation folds (5-fold CV and Leave-One-Replicate-Out CV) and forward-in-time forecasting splits are optimized strictly from fresh, independent Latin hypercube sampling (LHS) multi-starts with no full-data warm starting.
* **Strict Convergence Filtering:** Bounded `nlminb()` multi-start runs retain the lowest-objective iterate among strictly converged starts (`convergence == 0`) and log box-boundary hit diagnostics (`Bound_Hit` / `Bound_Hit_pct`).
* **Uncensored Additive Noise:** Identity-scale Monte Carlo simulations draw strictly uncensored Gaussian noise $e_i \overset{\mathrm{i.i.d.}}{\sim} \mathcal{N}(0, \sigma_e^2)$.
* **Scale-Invariant Weibull Parameterization:** Free-$\alpha$ Weibull estimation uses the exact bijection $\beta = \alpha(1 - p_0)$ and $k = \lambda^{-m}$, ensuring strict feasibility ($0 < y_0 < \alpha$) and time-scale invariance.
* **Tie-Aware Win Counts:** Replication and per-well win counts explicitly detect ties within numerical tolerance (`1e-12`) and assign split credit rather than favoring model ordering.

---

## Nomenclature and Optimization Box Bounds

The tables below document the primary mathematical symbols, derived biological quantities, and exact box constraints enforced during bounded multi-start `nlminb()` optimization across all seven competing specifications in `R_Code_BMB_refactored.R` (and for the Gaussian-rate GTVLM in `gtvlm_gauss_realdata.R`).

Here, $t_{\mathrm{span}} = \max(t_{\mathrm{rel}})$, $y_{\max} = \max(y_{\mathrm{sc}})$, $\bar{y}_0 = \max(\overline{y}_{\mathrm{sc}}(t_{\min}), 10^{-4})$, $u_{p_0} = \min(0.95, \max(0.50, 2\bar{y}_0 / y_{\max}))$, and $K_{\mathrm{sc}} = K / 10^6$.

### 1. Gaussian-Rate GTVLM Primary Parameters and Derived Quantities

| Symbol | Definition / Role | Optimization Box Bounds / Derivation |
| :--- | :--- | :--- |
| $K,\, y_0,\, p_0$ | Carrying capacity, initial size, initial fraction ($p_0 = y_0/K$) | **Free-$K$:** $K \in [0.8\,y_{\max},\, 5\,y_{\max}]$, $p_0 \in [10^{-6},\, u_{p_0}]$<br>**Fixed-$K$:** $p_0 \in [10^{-4},\, \min(0.50,\, \max(0.25,\, 3\bar{y}_0/K_{\mathrm{sc}}))]$ |
| $A,\, t_0,\, \sigma$ | Peak intrinsic rate, peak time, pulse duration scale | **Free-$K$:** $A \in [10^{-4},\, 10n/t_{\mathrm{span}}]$, $t_0 \in [-0.25\,t_{\mathrm{span}},\, 1.25\,t_{\mathrm{span}}]$, $\sigma \in [\max(t_{\mathrm{span}}/50,\, 10^{-3}),\, 3\,t_{\mathrm{span}}]$<br>**Fixed-$K$:** $A \in [0.01,\, 5.0]$, $t_0 \in [-t_{\mathrm{span}},\, 2.5\,t_{\mathrm{span}}]$, $\sigma \in [0.25,\, 4\,t_{\mathrm{span}}]$ |
| $R(t),\, R_\infty$ | Cumulative growth integral $\int_0^t r(\tau)\,\mathrm{d}\tau$ and limit $R(\infty)$ | $R(t) = A\sqrt{2\pi}\sigma[\Phi((t - t_0)/\sigma) - \Phi(-t_0/\sigma)]$, $R_\infty = A\sqrt{2\pi}\sigma\,\Phi(t_0/\sigma)$ |
| $K_{\mathrm{eff}},\, \rho$ | Effective asymptote $y(\infty)$ and saturation ratio $K_{\mathrm{eff}}/K$ | $K_{\mathrm{eff}} = K y_0 / [y_0 + (K - y_0)\exp(-R_\infty)]$, $\rho = K_{\mathrm{eff}}/K$ |
| $t^*,\, y'(t^*)$ | Unique inflection time ($g(t^*) = 0$) and peak velocity | Root of $g(t) = r(t)(1 - 2y(t)/K) - (t - t_0)/\sigma^2 = 0$; $y'(t^*) = r(t^*)y(t^*)(1 - y(t^*)/K)$ |
| $t_{\mathrm{DT},\min}$ | Minimum unrestrained instantaneous doubling time | $t_{\mathrm{DT},\min} = \ln(2) / r(\max(0, t_0))$ |
| $N_{\mathrm{MC}},\, B$ | Monte Carlo replications and bootstrap resamples | Manuscript settings: $N_{\mathrm{MC}} = 200$, $B = 500$ |

### 2. Competing Models

For all **Free-$K$** fits (simulations and microbial plate curves), upper-asymptote bounds are harmonized to $K, \alpha \in [0.8\,y_{\max},\, 5\,y_{\max}]$ and $p_0 \in [10^{-6},\, 0.95]$.

| Model | Parameterization | Optimization Box Bounds |
| :--- | :--- | :--- |
| **Standard Logistic** | Free-$K$: $(K, p_0, r)$<br>Fixed-$K$: $(p_0, r)$ | **Free-$K$:** $r \in [10^{-4},\, 10]$<br>**Fixed-$K$:** $p_0 \in [10^{-4},\, 0.50]$, $r \in [10^{-3},\, 5.0]$ |
| **Gompertz** | Free-$K$: $(K, p_0, r)$<br>Fixed-$K$: $(p_0, r)$ | **Free-$K$:** $r \in [10^{-4},\, 10]$<br>**Fixed-$K$:** $p_0 \in [10^{-4},\, 0.50]$, $r \in [10^{-3},\, 5.0]$ |
| **Richards** | Free-$K$: $(K, p_0, r, \nu)$<br>Fixed-$K$: $(p_0, r, \nu)$ | **Free-$K$:** $r \in [10^{-4},\, 10]$, $\nu \in [0.05,\, 8.0]$<br>**Fixed-$K$:** $p_0 \in [10^{-4},\, 0.50]$, $r \in [10^{-3},\, 5.0]$, $\nu \in [0.05,\, 6.0]$ |
| **LTVLMS** | Free-$K$: $(K, p_0, r_0, r_1, \nu)$<br>Fixed-$K$: $(p_0, r_0, r_1, \nu)$ | **Free-$K$:** $r_0 \in [-2,\, 10]$, $r_1 \in [-2/t_{\mathrm{span}},\, 2/t_{\mathrm{span}}]$, $\nu \in [0.05,\, 8.0]$<br>**Fixed-$K$:** $p_0 \in [10^{-4},\, 0.50]$, $r_0 \in [-1,\, 5]$, $r_1 \in [-1,\, 2]$, $\nu \in [0.05,\, 6.0]$ |
| **Piecewise-Linear** | Free-$K$: $(K, p_0, r_0, r_{\mathrm{mid}}, r_T)$<br>Fixed-$K$: $(p_0, r_0, r_{\mathrm{mid}}, r_T)$ | **Free-$K$:** $r_0, r_{\mathrm{mid}}, r_T \in [-2,\, 10]$<br>**Fixed-$K$:** $p_0 \in [10^{-4},\, 0.50]$, $r_0, r_{\mathrm{mid}}, r_T \in [-1,\, 5]$ |
| **Weibull** | Free-$K$: $(\alpha, p_0, \lambda, m)$ via $y(t) = \alpha[1 - (1 - p_0)\mathrm{e}^{-(t/\lambda)^m}]$<br>Fixed-$K$ ($\alpha = K$): $(\beta, k, m)$ | **Free-$K$:** $\lambda \in [\max(0.02\,t_{\mathrm{span}},\, 10^{-3}),\, 3\,t_{\mathrm{span}}]$, $m \in [0.2,\, 15.0]$<br>**Fixed-$K$:** $\beta \in [0.5\,K_{\mathrm{sc}},\, 0.9999\,K_{\mathrm{sc}}]$, $k \in [10^{-4},\, 5.0]$, $m \in [0.2,\, 8.0]$ |

---

## Contact

For questions regarding the code or manuscript, please contact the corresponding author: **Tewfik Kernane** (`t.kernane@qu.edu.sa`).