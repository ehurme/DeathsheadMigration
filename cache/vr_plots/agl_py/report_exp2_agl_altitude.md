# Experiment 2 Report: Simulated Flight Altitude (AGL: 10 m, 100 m, 1000 m) Over Alpine Terrain (*Acherontia atropos*)

> [!NOTE]
> **Analysis Pipeline**: Python `jgraving/unwrap` (`bambi 0.22.0` · `pymc 6.4.0` · `arviz 1.3.0` · `nutpie 0.16.11` · `numba 0.68.0` · Seed `20261207`).
> **Primary Script**: [vr_agl_straightness.py](file:///c:/Users/Edward/Desktop/Github/DeathsheadMigration/python/vr_agl_straightness.py) · **Shared Engine**: [vr_unwrap_common.py](file:///c:/Users/Edward/Desktop/Github/DeathsheadMigration/python/vr_unwrap_common.py) · **Extraction**: [vr_extract_trials.R](file:///c:/Users/Edward/Desktop/Github/DeathsheadMigration/R/vr_extract_trials.R).

---

## 1. Executive Summary

We analysed **504 quality-controlled VR flight trials** from **11 complete-design Death's-head hawkmoths** (each tested at all three simulated heights above ground level — **10 m**, **100 m**, and **1000 m** AGL — across **33 sessions** over Col de Jaman alpine terrain; 862 trials pre-QC across 25 moths). Two complementary hierarchical Bayesian model families tested how simulated altitude affects **(1) within-trial path straightness and trial-to-trial variability** (Hierarchical Beta regression on $R_{\text{rot,b5}} \in (0, 1)$) and **(2) across-trial circular orientation** (`unwrap` von Mises regression for heading retention and world-frame compass bearing).

1. **Mean within-trial path straightness does not shift appreciably with altitude, but flight-to-flight precision ($\phi$) drops markedly at 1000 m AGL.**
   - Under the top-ranked random-slopes Beta model (`S_cat_rs`), population mean straightness stays virtually flat across altitudes: `10 m = 0.411` [`0.345, 0.477`], `100 m = 0.421` [`0.353, 0.491`], `1000 m = 0.418` [`0.340, 0.492`] (`1000 m - 10 m`: $\Delta E[R] = +0.006$ [`-0.051, +0.057`], $P(>0) = 0.565$).
   - By contrast, **Beta precision $\phi$ drops sharply from `5.44` at 10 m to `3.90` at 1000 m** ($\Delta\phi_{1000 - 10} = -1.54$ [90% HDI: `-2.65, -0.44`], $P(\phi_{1000} < \phi_{10}) = \mathbf{0.992}$; $\Delta\phi_{1000 - 100} = -1.06$ [`-2.12, -0.01`], $P = \mathbf{0.956}$). The log-linear random-slope model (`S_lin_rs`) agrees even more strongly ($P(\phi_{1000} < \phi_{10}) = \mathbf{0.997}$). Biologically, at high altitude (weakened ground optic flow), moths still fly straight on some trials, but **trial-to-trial straightness becomes substantially more erratic** (SD rises from `0.194` at 10 m to `0.223` at 1000 m).
2. **Unlike Experiment 1, across-trial orientation in the AGL alpine scene is dominated by a world-frame bearing rather than starting-heading retention — and altitude itself has little effect on across-trial $\kappa$.**
   - World-frame compass models (`A_base`, `A_simp_rs`) substantially outperform heading-retention models (`B_*`) on both **Trial PSIS-LOO** ($\Delta\text{ELPD}_{B_{\text{cat,rs}} - A_{\text{simp,rs}}} = -49.49 \pm 10.10$, $z = -4.90$) and **Adaptive Individual PSIS-LOIO** ($\Delta\text{ELPD} = -26.74 \pm 19.08$; `A_base` = `-897.24` vs. `B_cat_rs` = `-924.64`, `0/11` Pareto-$k > 0.7$).
   - Moths cluster weakly-to-moderately around a shared geographic bearing (**`85.3°` ENE** [90% HDI: `32.8°, 143.1°`], $\kappa = 0.544$ at 10 m, `0.416` at 100 m, `0.392` at 1000 m), with **no-altitude `A_base` beating altitude-varying `A_simp_rs`** slightly on both LOO (`+1.98 ± 1.26`) and LOIO (`+0.66 ± 0.74`).
   - Heading-retention concentration peaks weakly at `100 m` ($\kappa = 0.273$ vs. `0.166` at 10 m and `0.123` at 1000 m; altitude-stratified LOIO `B_cat_rs - B_base` at `100 m`: `+3.78 ± 1.45`, $z = 2.60$, 9/11 moths), though overall LOIO evidence for altitude effects on retention is modest (`+1.23 ± 1.33`).
3. **All 10/10 hierarchical models passed every hard MCMC convergence gate** (`0` divergences, worst $\hat{R} \le 1.0058$, min bulk ESS $\ge 549$, min tail ESS $\ge 613$).

---

## 2. Experimental Design & Complete-Design QC90 Audit

Trials matching `01-night-sky-(10|100|1000)m.json` were filtered by QC90 (`prop_flying >= 0.90`, `n_flight_stops <= 2`, `duration_sec >= 20.0`) and restricted to complete-design individuals observed at all three altitudes: **862 pre-QC trials (25 moths, 52 sessions) → 508 QC90 trials (14 moths) → 504 complete-design QC90 trials (11 moths, 33 sessions)**.

### Table 1. Complete-Design QC90 Summary by Simulated Altitude
*(Source: [01_agl_design_summary.csv](file:///c:/Users/Edward/Desktop/Github/DeathsheadMigration/cache/vr_plots/agl_py/tables/01_agl_design_summary.csv))*

| Altitude (AGL) | QC90 $N$ | Moths | Sessions | Mean $R_{\text{rot5}}$ ± SD | Median Tortuosity | $R_{\text{start}}$ ($p$) | $R_{\text{world}}$ ($\mu_{\text{world}}$) | $R_{\text{ret}}$ ($\mu_{\text{ret}}$) | $\mathbb{E}[\cos y_{\text{ret}}]$ |
| --- | ---: | ---: | ---: | :---: | ---: | :---: | :---: | :---: | ---: |
| **10 m** | 174 | 11 | 28 | `0.492 ± 0.252` | 1.00017 | 0.194 (`0.0014`) | `0.191` (`70.3°`) | `0.086` (`74.9°`) | `+0.022` |
| **100 m** | 164 | 11 | 29 | `0.509 ± 0.270` | 1.00014 | 0.251 (`<0.0001`) | `0.154` (`74.8°`) | **`0.210`** (`-22.9°`) | **`+0.194`** |
| **1000 m** | 166 | 11 | 28 | `0.478 ± 0.276` | 1.00015 | 0.212 (`0.0005`) | `0.174` (`79.4°`) | `0.083` (`43.5°`) | `+0.060` |

````carousel
![Raw straightness distributions across AGL](C:/Users/Edward/.gemini/antigravity/brain/9ec78d18-ea63-4555-be15-475761527284/figures/exp2/01_agl_straightness_raw.png)
<!-- slide -->
![Raw circular headings by altitude](C:/Users/Edward/.gemini/antigravity/brain/9ec78d18-ea63-4555-be15-475761527284/figures/exp2/02_agl_headings_by_altitude.png)
<!-- slide -->
![AGL audit: altitude, QC, and trial order](C:/Users/Edward/.gemini/antigravity/brain/9ec78d18-ea63-4555-be15-475761527284/figures/exp2/04_agl_audit_altitude_qc_order.png)
````

---

## 3. Model Specifications & Convergence Gate Audit

- **Family 1 — Hierarchical Beta Straightness** (`R_rot_b5_beta` compressed via Smithson & Verkuilen to `(0, 1)`, `logit` link on mean $\mu$, `log` link on precision $\phi$):
  - `S_cat_rs`: Categorical altitude (`agl100 + agl1000`) on $\mu$ and $\log\phi$ + animal random slopes `(1 + agl100 + agl1000 | animal_id)` + `(1 | session_id)` on $\mu$, and `(1 | animal_id) + (1 | session_id)` on $\log\phi$.
  - `S_lin_rs`: Log-altitude (`log_agl_c`) linear slope on $\mu$ and $\log\phi$ + `(1 + log_agl_c | animal_id)`.
  - `S_cat_ri`: Categorical altitude with random intercepts only.
  - `S_base`: No-altitude baseline (`trial_order_z + vr_c`).
- **Family 2 — `unwrap` Hierarchical von Mises Circular Orientation** (`identity` $\mu$, `softplus` $\kappa$, circular `VonMises(0, kappa=LogNormal(..., 0.5))` animal random intercept on $\mu$, non-centered Normal random intercepts/slopes on $\kappa$):
  - `B_cat_rs`, `B_lin_rs`, `B_cat_ri`, `B_base` on heading retention `y_ret`.
  - `A_simp_rs` (altitude-varying $\kappa$ + random slopes) and `A_base` (no-altitude baseline) on world-frame compass heading `y_world`.

### Table 2. MCMC Convergence Gate Audit (10 / 10 Models Passed)
*(Source: [02_agl_mcmc_diagnostics.csv](file:///c:/Users/Edward/Desktop/Github/DeathsheadMigration/cache/vr_plots/agl_py/tables/02_agl_mcmc_diagnostics.csv))*

| Model | Family | Div. | Max TD | Worst Circ $\hat{R}$ | Worst $\hat{R}$ | Min Bulk ESS | Min Tail ESS | Gate |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | :-: |
| `S_cat_rs` | Beta | 0 | 5 | — | 1.0038 | 770 | 613 | **PASS** |
| `S_lin_rs` | Beta | 0 | 5 | — | 1.0037 | 912 | 1,223 | **PASS** |
| `S_cat_ri` | Beta | 0 | 5 | — | 1.0058 | 549 | 769 | **PASS** |
| `S_base` | Beta | 0 | 6 | — | 1.0047 | 847 | 1,679 | **PASS** |
| `B_cat_rs` | `unwrap` vM | 0 | 6 | 1.0046 | 1.0046 | 1,575 | 1,241 | **PASS** |
| `B_lin_rs` | `unwrap` vM | 0 | 6 | 1.0045 | 1.0045 | 1,980 | 1,240 | **PASS** |
| `B_cat_ri` | `unwrap` vM | 0 | 7 | 1.0033 | 1.0035 | 2,093 | 1,672 | **PASS** |
| `B_base` | `unwrap` vM | 0 | 8 | 1.0056 | 1.0056 | 1,295 | 1,125 | **PASS** |
| `A_simp_rs` | `unwrap` vM | 0 | 10 | 1.0017 | 1.0031 | 1,386 | 1,093 | **PASS** |
| `A_base` | `unwrap` vM | 0 | 10 | 1.0023 | 1.0023 | 1,309 | 1,578 | **PASS** |

---

## 4. Model Comparison: Trial PSIS-LOO & Individual PSIS-LOIO

### Table 3. Trial PSIS-LOO & Individual PSIS-LOIO Comparison
*(Sources: [03_agl_loo_comparison.csv](file:///c:/Users/Edward/Desktop/Github/DeathsheadMigration/cache/vr_plots/agl_py/tables/03_agl_loo_comparison.csv), [03b_agl_loio_comparison.csv](file:///c:/Users/Edward/Desktop/Github/DeathsheadMigration/cache/vr_plots/agl_py/tables/03b_agl_loio_comparison.csv))*

| Model | Family | Individual LOIO ELPD | $\Delta\text{ELPD}_{\text{LOIO}} \pm \text{SE}$ | LOIO $k>0.7$ (max $k$) | Trial LOO ELPD | $\Delta\text{ELPD}_{\text{LOO}} \pm \text{SE}$ |
| --- | --- | ---: | ---: | :---: | ---: | ---: |
| **`S_cat_rs`** | Beta | **+65.38** | `0.00 ± 0.00` | `4/11` (1.431) | +99.66 | `-2.47 ± 2.00` |
| `S_lin_rs` | Beta | +63.38 | `-2.00 ± 2.73` | `4/11` (1.897) | **+102.12** | `0.00 ± 0.00` |
| `S_cat_ri` | Beta | +62.57 | `-2.81 ± 1.71` | `4/11` (1.667) | +98.93 | `-3.19 ± 2.99` |
| `S_base` | Beta | +61.21 | `-4.17 ± 4.30` | `4/11` (1.885) | +97.93 | `-4.19 ± 3.80` |
| **`A_base`** | `unwrap` vM | **-897.24** | `0.00 ± 0.00` | **`0/11`** (0.655) | **-872.64** | `0.00 ± 0.00` |
| `A_simp_rs` | `unwrap` vM | -897.90 | `-0.66 ± 0.74` | `1/11` (0.881) | -874.63 | `-1.98 ± 1.26` |
| `B_cat_ri` | `unwrap` vM | -924.63 | `-27.40 ± 19.00` | **`0/11`** (0.628) | -923.86 | `-51.22 ± 9.96` |
| `B_cat_rs` | `unwrap` vM | -924.64 | `-27.40 ± 19.03` | **`0/11`** (0.407) | -924.11 | `-51.47 ± 9.95` |
| `B_base` | `unwrap` vM | -925.87 | `-28.64 ± 18.54` | **`0/11`** (0.451) | -924.60 | `-51.96 ± 9.90` |
| `B_lin_rs` | `unwrap` vM | -926.70 | `-29.46 ± 19.21` | **`0/11`** (0.458) | -925.91 | `-53.27 ± 9.86` |

> [!WARNING]
> **Pareto-$k$ transparency**: For Family 2 (`unwrap` von Mises), Adaptive PSIS-LOIO had **0/11** Pareto-$k > 0.7$ on 5 of 6 models (`1/11` on `A_simp_rs`, max $k = 0.881$). For Family 1 (Hierarchical Beta), **4/11** individuals had Pareto-$k > 0.7$ across all four Beta models (`max_k = 1.43–1.90`), reflecting strong individual-level straightness idiosyncrasies in a small 11-moth sample; treat Beta LOIO rankings cautiously (notice Trial LOO and posterior precision contrasts agree on the altitude effect in $\phi$, and exact leave-one-moth-out refits would be needed if formal Beta model ranking is decisive).

![AGL Trial LOO and Individual LOIO comparison](C:/Users/Edward/.gemini/antigravity/brain/9ec78d18-ea63-4555-be15-475761527284/figures/exp2/08_agl_elpd_loo_loio_comparison.png)

---

## 5. Posterior Estimates & Pairwise Altitude Contrasts

### Table 4. Family 1 (Beta Straightness & Precision $\phi$) Posterior Predictions & Contrasts
*(Sources: [04_agl_beta_predictions.csv](file:///c:/Users/Edward/Desktop/Github/DeathsheadMigration/cache/vr_plots/agl_py/tables/04_agl_beta_predictions.csv), [05_agl_beta_contrasts.csv](file:///c:/Users/Edward/Desktop/Github/DeathsheadMigration/cache/vr_plots/agl_py/tables/05_agl_beta_contrasts.csv))*

| Model | Altitude / Contrast | $E[R_{\text{rot5}}]$ or $\Delta E[R]$ [90% HDI] | $P(\Delta R > 0)$ | Precision $\phi$ or $\Delta\phi$ [90% HDI] | $P(\Delta\phi < 0)$ | Implied Trial SD |
| --- | --- | --- | ---: | --- | ---: | ---: |
| `S_cat_rs` | **10 m** | `0.411 [0.345, 0.477]` | — | `5.44 [4.14, 6.84]` | — | 0.194 |
| `S_cat_rs` | **100 m** | `0.421 [0.353, 0.491]` | — | `4.96 [3.76, 6.27]` | — | 0.203 |
| `S_cat_rs` | **1000 m** | `0.418 [0.340, 0.492]` | — | `3.90 [2.95, 4.87]` | — | 0.223 |
| `S_cat_rs` | `100 m - 10 m` | `+0.010 [-0.029, +0.053]` | 0.658 | `-0.48 [-1.69, +0.65]` | 0.752 | — |
| `S_cat_rs` | **`1000 m - 10 m`** | `+0.006 [-0.051, +0.057]` | 0.565 | **`-1.54 [-2.65, -0.44]`** | **0.992** | — |
| `S_cat_rs` | **`1000 m - 100 m`** | `-0.004 [-0.060, +0.057]` | 0.446 | **`-1.06 [-2.12, -0.01]`** | **0.956** | — |
| `S_lin_rs` | **`1000 m - 10 m`** | `+0.014 [-0.052, +0.080]` | 0.631 | **`-1.93 [-3.13, -0.66]`** | **0.997** | — |

### Table 5. Family 2 (`unwrap` Circular Orientation) Posterior Predictions & Contrasts
*(Sources: [06_agl_vm_predictions.csv](file:///c:/Users/Edward/Desktop/Github/DeathsheadMigration/cache/vr_plots/agl_py/tables/06_agl_vm_predictions.csv), [07_agl_vm_contrasts.csv](file:///c:/Users/Edward/Desktop/Github/DeathsheadMigration/cache/vr_plots/agl_py/tables/07_agl_vm_contrasts.csv))*

| Model | Altitude / Contrast | $\kappa$ or $\Delta\kappa$ [90% HDI] | $R$ or $\Delta R$ [90% HDI] | $P(\Delta\kappa > 0)$ | $\mu$ or $\Delta\mu$ (°) [90% HDI] |
| --- | --- | --- | --- | ---: | --- |
| `B_cat_rs` | **10 m** | `0.166 [0.059, 0.278]` | `0.082 [0.030, 0.138]` | — | `+20.3° [-58.0°, +93.5°]` |
| `B_cat_rs` | **100 m** | `0.273 [0.036, 0.476]` | `0.134 [0.018, 0.231]` | — | `-15.7° [-63.8°, +37.7°]` |
| `B_cat_rs` | **1000 m** | `0.123 [0.012, 0.231]` | `0.061 [0.006, 0.114]` | — | `+27.1° [-59.9°, +108.4°]` |
| `B_cat_rs` | `100 m - 10 m` | `+0.107 [-0.107, +0.327]` | `+0.052 [-0.052, +0.157]` | 0.776 | `-32.4° [-99.0°, +31.4°]` |
| `B_cat_rs` | `1000 m - 100 m` | `-0.150 [-0.398, +0.099]` | `-0.073 [-0.190, +0.049]` | 0.155 | `+39.8° [-39.5°, +121.4°]` |
| `A_simp_rs` | **10 m** | `0.544 [0.250, 0.810]` | `0.260 [0.136, 0.385]` | — | `85.3° [32.8°, 143.1°]` |
| `A_simp_rs` | **100 m** | `0.416 [0.151, 0.658]` | `0.202 [0.083, 0.320]` | — | `85.3° [32.8°, 143.1°]` |
| `A_simp_rs` | **1000 m** | `0.392 [0.150, 0.613]` | `0.191 [0.082, 0.300]` | — | `85.3° [32.8°, 143.1°]` |
| `A_simp_rs` | `1000 m - 10 m` | `-0.152 [-0.411, +0.101]` | `-0.069 [-0.182, +0.048]` | 0.155 | — |

````carousel
![Posterior straightness and precision contrasts across AGL](C:/Users/Edward/.gemini/antigravity/brain/9ec78d18-ea63-4555-be15-475761527284/figures/exp2/09_agl_posterior_straightness_and_contrasts.png)
<!-- slide -->
![Posterior circular orientation kappa and mu across AGL](C:/Users/Edward/.gemini/antigravity/brain/9ec78d18-ea63-4555-be15-475761527284/figures/exp2/10_agl_posterior_circular_kappa_and_mu.png)
````

---

## 6. Reproducibility Commands

```powershell
# Re-run full Experiment 2 AGL pipeline (complete-design 11 moths)
.\.venv\Scripts\python.exe -u python/vr_agl_straightness.py --cores 15

# Include all 14 QC90 moths (not restricted to complete 3-altitude design)
.\.venv\Scripts\python.exe -u python/vr_agl_straightness.py --all-animals --cores 15

# Run with an externally QC-curated trial/animal CSV
.\.venv\Scripts\python.exe -u python/vr_agl_straightness.py --include-csv path/to/agl_qc.csv --no-auto-qc --cores 15
```
