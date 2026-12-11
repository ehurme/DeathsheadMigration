# Experiment 1 Report: Visual Cue & Milky Way Orientation in Virtual Reality (*Acherontia atropos*)

> [!NOTE]
> **Analysis Pipeline**: Python `jgraving/unwrap` (`git 62dc003`, incorporating PR #227/#234 adaptive-quadrature PSIS-LOIO with concentration random slopes, PR #239 optional JAX backend, and PR #245 chunked `graph_log_likelihood`) · `bambi 0.22.0` · `pymc 6.4.0` · `arviz 1.3.0` · `nutpie 0.16.11` · Seed `20261205`.
> **Primary Script**: [vr_unwrap_heading.py](file:///c:/Users/Edward/Desktop/Github/DeathsheadMigration/python/vr_unwrap_heading.py) · **Shared Engine**: [vr_unwrap_common.py](file:///c:/Users/Edward/Desktop/Github/DeathsheadMigration/python/vr_unwrap_common.py) · **Extraction**: [vr_extract_trials.R](file:///c:/Users/Edward/Desktop/Github/DeathsheadMigration/R/vr_extract_trials.R).

---

## 1. Executive Summary

We analysed **4,794 quality-controlled VR flight trials** (6,806 pre-QC) from **30 Death's-head hawkmoths** (*Acherontia atropos*) across **82 recording sessions** in a full within-animal **2 × 2 × 2 factorial** visual-cue arena: **Landscape (`L`) × Stars (`S`) × Milky Way (`M`)** (`None`, `L`, `S`, `M`, `LS`, `LM`, `SM`, `LSM`).

1. **Heading retention (menotaxis) dominates over a shared world-frame compass across the full cohort.** Models predicting final heading relative to each trial's starting heading (`B_full`, `B_main`, `B_rslope`) decisively outperform world-frame geographic heading models (`A_simp`, `A_base`) on **Adaptive Individual PSIS-LOIO** ($\Delta\text{ELPD}_{B_{\text{full}} - A_{\text{simp}}} = +132.18 \pm 40.85$, $z = 3.24$, 22/30 moths better) and Trial PSIS-LOO ($\Delta\text{ELPD} = +166.72$).
2. **Stars (`S`) drive single-cue heading retention, and the full nocturnal sky + terrain (`LSM`) shows strong 3-way synergy.**
   - In **Model `B_full` (Heading Retention)**, Stars alone more than double concentration over darkness ($\Delta\kappa_{S - \text{None}} = +0.214$ [90% HDI: `0.107, 0.320`], $P(\Delta\kappa > 0) = 0.9997$; $\Delta R = +0.103$), and the complete sky + horizon (`LSM`) yields the strongest orientation of any condition ($\kappa = 0.512$ [`0.357, 0.675`], $R = 0.247$; $\Delta\kappa_{\text{LSM} - \text{None}} = +0.346$ [`0.203, 0.482`], $P > 0.9999$), supported by a strong positive 3-way interaction (`L × S × M`: $+0.308$ [`0.142, 0.461`], $P = 0.9999$).
   - In **Model `A_simp` (World-Frame Compass)**, individual cues alone produce weak geographic alignment ($\kappa \le 0.084$), whereas combining Landscape + Stars (`LS`: $\kappa = 0.179$, $\Delta\kappa_{LS - S} = +0.095$, $P = 0.972$) and especially all three cues (`LSM`: $\kappa = 0.319$ [`0.190, 0.450`], $\Delta\kappa_{\text{LSM} - \text{None}} = +0.263$ [`0.135, 0.393`], $P = 1.000$) produces clear world-frame convergence ($\Delta\text{ELPD}_{A_{\text{simp}} - A_{\text{base}}} = +12.31 \pm 6.90$, driven almost entirely by `LSM`: $+10.51 \pm 4.84$).
3. **180° bipolar / symmetrical Milky Way diagnostics show the highest raw axial alignment under Milky Way alone (`M`), though weak across the unfiltered full 30-moth cohort.** Across all 4,794 QC90 trials, `M` alone yields the highest within-animal 180° axial resultant length (`mean R2 = 0.272` vs. `None = 0.210`), highest sequential 0°/180° bipolar cosine return (`+0.116` vs. `None = -0.010`), and highest 180° opposite-bearing flip rate (`18.3%`, with `SM = 18.0%` vs. `LS = 13.0%`). In the full 30-animal hierarchical models (`A_axial`, `C_seq_axial`), `M - None` is positive in point estimate ($\Delta\kappa = +0.023$, $P = 0.61$ in `A_axial`; $+0.029$, $P = 0.70$ in `C_seq_axial`) but does not yet clear zero on LOIO across all 30 animals (`A_axial - A_axial_base = +0.90 ± 1.03`). As our accompanying [Simulation Report](file:///C:/Users/Edward/.gemini/antigravity/brain/9ec78d18-ea63-4555-be15-475761527284/report_simulation_model_behavior.md) proves mathematically, doubled-angle models require well-flying animals with sharp bearings ($\kappa_{\text{axis}} \gtrsim 1.5\text{–}2.5$) — making targeted QC subsetting (`--milkyway-dir-only`, `--include-csv`) the key next step.
4. **All 12/12 hierarchical circular models passed every hard MCMC convergence gate** (`0` divergences, circular $\hat{R} \le 1.0027$, worst linear $\hat{R} \le 1.0099$, minimum bulk ESS $\ge 521$, minimum tail ESS $\ge 445$).

---

## 2. Experimental Design, Data & Quality Control

Raw VR logs from both `Nextcloud/DeathsHeadHawkMoth/2026Season/Jaman/Milkyway` (17 session folders, 1,150 trials, 9 animals, dates `2026-11-25` to `2026-11-27`) and `.../Jaman/Selwyn RunData` were extracted by [vr_extract_trials.R](file:///c:/Users/Edward/Desktop/Github/DeathsheadMigration/R/vr_extract_trials.R) into `cache/vr_trials_summary.csv` (8,250 total VR trials across 70 animals; 6,806 cue-experiment trials pre-QC).

- **Angle convention verified against raw VR CSVs**: `0° = North (+Z)`, increasing clockwise (`+90° = East`), with a 5 s post-onset burn-in (`mean_hdg_b5`).
- **Automated QC90 filter**: `prop_flying >= 0.90`, `n_flight_stops <= 2`, `duration_sec >= 20.0`, finite settled & starting headings → **4,794 QC90 trials** (**30 animals**, **82 sessions**, overall pass rate `70.4%`).

### Table 1. Pre-QC & QC90 Design Summary by Visual Cue Condition
*(Source: [01_condition_design_qc.csv](file:///c:/Users/Edward/Desktop/Github/DeathsheadMigration/cache/vr_plots/unwrap_py/tables/01_condition_design_qc.csv))*

| Condition | L | S | M | Pre-QC $N$ | QC90 $N$ | Pass % | Animals (QC90) | $R_{\text{start}}$ | $R_{\text{world}}$ | $R_{2,\text{axial}}$ | $R_{\text{ret}}$ | Median $R_{\text{rot5}}$ |
| --- | :-: | :-: | :-: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **None** | 0 | 0 | 0 | 780 | 534 | 68.5% | 27 | 0.247 | 0.015 | 0.013 | 0.006 | 0.224 |
| **L** | 1 | 0 | 0 | 770 | 520 | 67.5% | 27 | 0.284 | 0.052 | 0.039 | 0.146 | 0.493 |
| **S** | 0 | 1 | 0 | 858 | 627 | 73.1% | 30 | 0.190 | 0.048 | 0.026 | 0.235 | 0.516 |
| **M** | 0 | 0 | 1 | 770 | 537 | 69.7% | 27 | 0.153 | 0.092 | 0.052 | 0.108 | 0.488 |
| **LS** | 1 | 1 | 0 | 842 | 617 | 73.3% | 30 | 0.225 | 0.065 | 0.035 | 0.120 | 0.436 |
| **LM** | 1 | 0 | 1 | 906 | 606 | 66.9% | 30 | 0.128 | 0.072 | 0.071 | 0.048 | 0.472 |
| **SM** | 0 | 1 | 1 | 1,058 | 745 | 70.4% | 30 | 0.103 | 0.015 | 0.060 | 0.149 | 0.506 |
| **LSM** | 1 | 1 | 1 | 822 | 608 | 74.0% | 30 | 0.560 | 0.146 | 0.060 | 0.200 | 0.551 |

> [!IMPORTANT]
> Notice that starting headings in `LSM` are somewhat non-uniform ($R_{\text{start}} = 0.560$), which is why comparing **Model B** ($y_{\text{ret}} = \text{wrap}(y_{\text{world}} - \text{start})$) directly against **Model A** ($y_{\text{world}}$) is essential: `B` explicitly removes starting-heading structure, whereas `A` tests geographic convergence regardless of initial heading. Notice also how within-trial straightness (`Median R_rot5`) more than doubles as soon as *any* visual cue is visible (`0.224` in `None` → `0.436–0.551` with cues).

![Raw headings by condition](C:/Users/Edward/.gemini/antigravity/brain/9ec78d18-ea63-4555-be15-475761527284/figures/exp1/01_raw_headings_by_condition.png)

---

## 3. Initial vs. Final Heading, 180° Bipolar Flights & Trial-Order Convergence

To examine (a) how strongly moths follow their initial heading vs. converge on a consistent bearing across trials, (b) whether symmetrical Milky Way cues elicit 180° opposite-bearing flips, and (c) how orientation evolves with trial order inside a session, we computed per-condition descriptive diagnostics ([04a_initial_vs_final_and_bipolar.csv](file:///c:/Users/Edward/Desktop/Github/DeathsheadMigration/cache/vr_plots/unwrap_py/tables/04a_initial_vs_final_and_bipolar.csv), [04c_trial_order_convergence.csv](file:///c:/Users/Edward/Desktop/Github/DeathsheadMigration/cache/vr_plots/unwrap_py/tables/04c_trial_order_convergence.csv)) and exported trial-level sequential flip labels ([04b_bipolar_sequential_flights.csv](file:///c:/Users/Edward/Desktop/Github/DeathsheadMigration/cache/vr_plots/unwrap_py/tables/04b_bipolar_sequential_flights.csv)).

### Table 2. Initial-vs-Final Retention, Within-Animal Convergence, and Sequential 0°/180° Matches
| Condition | M | $N_{\text{QC}}$ | $\mathbb{E}[\cos(y_{\text{ret}})]$ (initial hold) | Within-animal $R_1$ (unipolar) | Within-animal $R_2$ (180° axial) | Seq $\mathbb{E}[\cos \Delta y]$ (0° only) | Seq $\mathbb{E}[\cos 2\Delta y]$ (0°/180°) | Same $\pm 30^\circ$ | 180° flip $\pm 30^\circ$ | Total 0°/180° match |
| --- | :-: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **None** | 0 | 534 | `0.001` | 0.213 | 0.210 | +0.044 | `-0.010` | 18.7% | 15.5% | 34.3% |
| **L** | 0 | 520 | `+0.143` | 0.261 | 0.257 | +0.070 | `+0.085` | 23.1% | 17.3% | 40.4% |
| **S** | 0 | 627 | **`+0.234`** | 0.272 | 0.212 | +0.132 | `+0.054` | 22.6% | 14.1% | 36.6% |
| **M** | 1 | 537 | `+0.093` | 0.227 | **`0.272`** | +0.053 | **`+0.116`** | 21.3% | **`18.3%`** | 39.6% |
| **LS** | 0 | 617 | `+0.120` | **`0.312`** | 0.241 | +0.106 | `+0.051` | 22.9% | 13.0% | 35.8% |
| **LM** | 1 | 606 | `+0.041` | 0.266 | 0.258 | +0.071 | `+0.021` | 19.5% | 15.1% | 34.6% |
| **SM** | 1 | 745 | `+0.148` | 0.228 | 0.213 | +0.002 | `+0.060` | 19.3% | **`18.0%`** | 37.3% |
| **LSM** | 1 | 608 | `+0.199` | 0.267 | 0.221 | **`+0.134`** | `+0.035` | **`23.2%`** | 13.8% | 37.1% |

- **Initial vs. final heading**: `S` (`+0.234`) and `LSM` (`+0.199`) show the strongest initial-heading retention, whereas `LS` (`0.312`) shows the highest within-animal unipolar convergence across trials.
- **180° bipolar signature under Milky Way**: Under `M` alone, within-animal 180° axial concentration (`R2 = 0.272`), sequential 0°/180° bipolar return (`+0.116`), and 180° flip frequency (`18.3%`, compared to a uniform expectation of `16.7%` within $\pm 30^\circ$) all peak together — with `SM` (`18.0%`) showing the second-highest 180° flip rate.
- **Trial-order pattern** ([04c_trial_order_convergence.csv](file:///c:/Users/Edward/Desktop/Github/DeathsheadMigration/cache/vr_plots/unwrap_py/tables/04c_trial_order_convergence.csv)): Under `M = 1`, early trials `3` show negative sequential bipolar return (`-0.034`), rising sharply across trials `4` (`+0.151`, `29.7%` same-bearing), `5` (`+0.120`, `33.3%` 180° flips!), and `6–8` (`+0.172`, `25.9%` 180° flips) before moderating over long sessions (`9+`: `+0.051`).

````carousel
![Settled vs initial heading by condition](C:/Users/Edward/.gemini/antigravity/brain/9ec78d18-ea63-4555-be15-475761527284/figures/exp1/03_settled_vs_start_heading.png)
<!-- slide -->
![Bipolar 180-degree flights and trial-order convergence](C:/Users/Edward/.gemini/antigravity/brain/9ec78d18-ea63-4555-be15-475761527284/figures/exp1/04_bipolar_and_trial_order.png)
````

---

## 4. Hierarchical Circular (`unwrap`) Model Suite & Convergence Gates

All 12 models use the von Mises family (`identity` link on $\mu$, `softplus` link on $\kappa$), `CircularUniformPrior()` on `Intercept`, circular `VonMises(0, kappa=LogNormal(..., 0.5))` animal intercepts on $\mu$ (`noncentered=False`, enabling closed-form analytical integration in Adaptive LOIO), non-centered Normal random intercepts on $\kappa$ for `animal_id`, and centered (`B_*`/`A_simp`/`A_base`) or non-centered (`A_axial*`/`C_seq_*`) session concentration intercepts `(1 | session_id)`. Models were sampled via `nutpie` (`adaptation="low_rank"`, 4 chains, `draws=2500–3000`, `tune=1500–2000`, `target_accept=0.92–0.94`).

### Table 3. MCMC Convergence Gate Audit (12 / 12 Models Passed)
*(Source: [02_mcmc_diagnostics.csv](file:///c:/Users/Edward/Desktop/Github/DeathsheadMigration/cache/vr_plots/unwrap_py/tables/02_mcmc_diagnostics.csv))*

| Model | Response | Structure | Div. | Max TD | Worst Circ $\hat{R}$ | Worst $\hat{R}$ | Min Bulk ESS | Min Tail ESS | Gate |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | :-: |
| `B_full` | `y_ret` | Full `L*S*M` on $\mu$ & $\kappa$ + `(1|animal)` + `(1|session)` | 0 | 6 | 1.0023 | 1.0045 | 625 | 513 | **PASS** |
| `B_main` | `y_ret` | Main effects `L+S+M` on $\mu$ & $\kappa$ | 0 | 7 | 1.0023 | 1.0039 | 681 | 706 | **PASS** |
| `B_rslope` | `y_ret` | `B_full` + random slopes `(1+L+S+M|animal)` on $\kappa$ | 0 | 6 | 1.0014 | 1.0032 | 583 | 724 | **PASS** |
| `B_tod` | `y_ret` | `B_full` + circadian `tod_sin1 + tod_cos1` on $\kappa$ | 0 | 8 | 1.0010 | 1.0051 | 873 | 1,205 | **PASS** |
| `B_base` | `y_ret` | No-cue baseline (`vr_c`, `trial_order_z`) | 0 | 10 | 1.0014 | 1.0099 | 591 | 545 | **PASS** |
| `A_simp` | `y_world` | Shared compass $\mu$ + `L*S*M` on $\kappa$ | 0 | 8 | 1.0012 | 1.0038 | 622 | 742 | **PASS** |
| `A_base` | `y_world` | No-cue world-frame baseline | 0 | 9 | 1.0018 | 1.0068 | 521 | 445 | **PASS** |
| `A_axial` | `2·y_world` | 180° axial world-frame + `L*S*M` on $\kappa$ | 0 | 10 | 1.0013 | 1.0016 | 2,793 | 2,373 | **PASS** |
| `A_axial_base` | `2·y_world` | No-cue 180° axial baseline | 0 | 8 | 1.0010 | 1.0015 | 2,577 | 2,820 | **PASS** |
| `C_seq_axial` | `2·y_seq` | 0°/180° sequential + `L*S*M` on $\kappa$ ($N=4,712$) | 0 | 6 | 1.0027 | 1.0027 | 2,021 | 3,189 | **PASS** |
| `C_seq_order` | `2·y_seq` | `C_seq_axial` + `trial_order_z:milkyway` on $\kappa$ | 0 | 7 | 1.0023 | 1.0024 | 2,002 | 2,928 | **PASS** |
| `C_seq_axial_base` | `2·y_seq` | No-cue 0°/180° sequential baseline | 0 | 7 | 1.0013 | 1.0031 | 1,951 | 3,092 | **PASS** |

---

## 5. Model Comparison: Trial PSIS-LOO & Adaptive Individual PSIS-LOIO

### Table 4. Adaptive Individual PSIS-LOIO (`unwrap` PR #227/#234) vs. Trial PSIS-LOO
*(Sources: [03b_loio_comparison.csv](file:///c:/Users/Edward/Desktop/Github/DeathsheadMigration/cache/vr_plots/unwrap_py/tables/03b_loio_comparison.csv), [03_loo_comparison.csv](file:///c:/Users/Edward/Desktop/Github/DeathsheadMigration/cache/vr_plots/unwrap_py/tables/03_loo_comparison.csv))*

| Model | Family | Adaptive LOIO ELPD | $\Delta\text{ELPD}_{\text{LOIO}} \pm \text{SE}$ | LOIO $k > 0.7$ (max $k$) | Trial LOO ELPD | Trial $k > 0.7$ |
| --- | --- | ---: | ---: | :---: | ---: | ---: |
| **`B_rslope`** | Unipolar/Axial ($N=4,794$) | **-8,654.12** | `0.00 ± 0.00` | `1/30` (0.999) | -8,601.99 | 63 |
| **`B_main`** | Unipolar/Axial | **-8,654.17** | `-0.05 ± 3.00` | **`0/30`** (0.625) | -8,605.47 | 31 |
| **`B_full`** | Unipolar/Axial | **-8,654.54** | `-0.42 ± 0.88` | `2/30` (0.925) | -8,601.61 | 52 |
| `B_tod` | Unipolar/Axial | -8,656.97 | `-2.85 ± 6.17` | `2/30` (1.015) | **-8,598.41** | 37 |
| `B_base` | Unipolar/Axial | -8,664.29 | `-10.16 ± 7.91` | `1/30` (0.743) | -8,619.89 | 31 |
| `A_simp` | Unipolar/Axial | -8,786.73 | `-132.60 ± 41.08` | `1/30` (0.700) | -8,768.33 | 47 |
| `A_base` | Unipolar/Axial | -8,799.03 | `-144.91 ± 42.79` | `0/30` (0.355) | -8,783.65 | 10 |
| `A_axial` | Unipolar/Axial | -8,811.04 | `-156.92 ± 44.33` | `0/30` (0.461) | -8,810.19 | 0 |
| `A_axial_base` | Unipolar/Axial | -8,811.94 | `-157.82 ± 44.10` | `0/30` (0.261) | -8,811.65 | 0 |
| **`C_seq_axial_base`** | Sequential 0°/180° ($N=4,712$) | **-8,652.04** | `0.00 ± 0.00` | `0/30` (0.256) | **-8,652.20** | 10 |
| `C_seq_axial` | Sequential 0°/180° | -8,653.93 | `-1.89 ± 1.11` | `0/30` (0.316) | -8,653.74 | 105 |
| `C_seq_order` | Sequential 0°/180° | -8,653.99 | `-1.95 ± 1.19` | `0/30` (0.454) | -8,653.95 | 140 |

### Key Paired LOIO Contrasts ([03c_loio_paired_contrasts.csv](file:///c:/Users/Edward/Desktop/Github/DeathsheadMigration/cache/vr_plots/unwrap_py/tables/03c_loio_paired_contrasts.csv))
- **Retention vs. World-Frame**: `B_full - A_simp` = **`+132.18 ± 40.85`** ($z = 3.24$, 22/30 moths); `B_base - A_base` = **`+134.75 ± 40.57`** ($z = 3.32$, 21/30 moths).
- **Visual Cues vs. No-Cue (Retention)**: `B_rslope - B_base` = `+10.16 ± 7.91` (16/30), `B_main - B_base` = `+10.11 ± 6.27` (17/30, `0/30` Pareto-k > 0.7), `B_full - B_base` = `+9.74 ± 7.72` (16/30). Condition-stratified LOIO ([03d_elpd_stratified_by_condition.csv](file:///c:/Users/Edward/Desktop/Github/DeathsheadMigration/cache/vr_plots/unwrap_py/tables/03d_elpd_stratified_by_condition.csv)) shows gains concentrated in **`LSM`** (`+4.10 ± 3.06`), **`S`** (`+4.02 ± 1.90`, $z = 2.12$), **`LM`** (`+3.40 ± 1.09`, $z = 3.12$), and **`None`** (`+2.90 ± 0.88`, $z = 3.29$).
- **Visual Cues vs. No-Cue (World-Frame)**: `A_simp - A_base` = **`+12.31 ± 6.90`** ($z = 1.78$, 16/30 moths), driven overwhelmingly by **`LSM`** (`+10.51 ± 4.84`, $z = 2.17$) and **`LS`** (`+2.48 ± 1.78`).
- **Time-of-day (`B_tod`)**: Slightly better in-sample / trial-level LOO (`+3.19 ± 1.46`) but **worse out-of-sample across new animals** (`B_tod - B_full = -2.43 ± 6.03`), indicating circadian variation is session-specific rather than generalising across individuals.
- **Random slopes (`B_rslope`)**: Virtually tied with `B_full` (`+0.42 ± 0.88`, 15/30 moths), showing population-level cue shifts capture most cross-individual generalisation.
- **Posterior Predictive Checks (PPC)**: `B_full` achieved `6/8` condition $R$, `7/8` condition $\mu$, `30/30` animal $R$, and `30/30` animal $\mu$ inside 90% posterior predictive intervals; `A_simp` achieved `7/8` condition $R$, `7/8` condition $\mu$, `28/30` animal $R$, and `30/30` animal $\mu$.

````carousel
![Model comparison Trial LOO and Adaptive LOIO](C:/Users/Edward/.gemini/antigravity/brain/9ec78d18-ea63-4555-be15-475761527284/figures/exp1/12_elpd_loo_loio_comparison.png)
<!-- slide -->
![PPC Model B_full Heading Retention](C:/Users/Edward/.gemini/antigravity/brain/9ec78d18-ea63-4555-be15-475761527284/figures/exp1/06_ppc_model_B_retention.png)
<!-- slide -->
![PPC Model A_simp World-Frame](C:/Users/Edward/.gemini/antigravity/brain/9ec78d18-ea63-4555-be15-475761527284/figures/exp1/07_ppc_model_A_world.png)
````

---

## 6. Posterior Parameter Estimates, Contrasts & Synergistic Interactions

### Table 5. Posterior Predicted Concentration ($\kappa$, Mean Resultant Length $R$, and 90% HDI)
*(Source: [04_predicted_conditions.csv](file:///c:/Users/Edward/Desktop/Github/DeathsheadMigration/cache/vr_plots/unwrap_py/tables/04_predicted_conditions.csv))*

| Condition | `B_full` $\kappa$ [90% HDI] | `B_full` $R$ | `B_full` $\mu_{\text{turn}}$ (°) | `A_simp` $\kappa$ [90% HDI] | `A_simp` $R$ | `A_axial` $\kappa_{2x}$ [90% HDI] | `C_seq_axial` $\kappa_{2x}$ [90% HDI] |
| --- | --- | ---: | ---: | --- | ---: | --- | --- |
| **None** | `0.166 [0.094, 0.236]` | 0.083 | -15.5° | `0.056 [0.020, 0.092]` | 0.028 | `0.104 [0.029, 0.177]` | `0.097 [0.040, 0.148]` |
| **L** | `0.203 [0.109, 0.293]` | 0.101 | -9.8° | `0.066 [0.020, 0.107]` | 0.033 | `0.064 [0.007, 0.118]` | `0.084 [0.016, 0.146]` |
| **S** | **`0.379 [0.243, 0.501]`** | **0.186** | -3.5° | `0.084 [0.029, 0.136]` | 0.042 | `0.045 [0.005, 0.085]` | `0.084 [0.023, 0.142]` |
| **M** | `0.130 [0.062, 0.197]` | 0.065 | -16.8° | `0.037 [0.011, 0.065]` | 0.018 | **`0.127 [0.013, 0.233]`** | **`0.125 [0.033, 0.216]`** |
| **LS** | `0.316 [0.200, 0.429]` | 0.156 | -4.1° | **`0.179 [0.074, 0.276]`** | **0.089** | `0.024 [0.001, 0.051]` | `0.076 [0.008, 0.137]` |
| **LM** | `0.142 [0.070, 0.209]` | 0.071 | -21.3° | `0.065 [0.019, 0.107]` | 0.032 | `0.072 [0.003, 0.143]` | `0.070 [0.016, 0.123]` |
| **SM** | `0.293 [0.179, 0.397]` | 0.145 | -11.2° | `0.060 [0.019, 0.103]` | 0.030 | `0.044 [0.002, 0.090]` | `0.097 [0.017, 0.169]` |
| **LSM** | **`0.512 [0.357, 0.675]`** | **0.247** | -13.6° | **`0.319 [0.190, 0.450]`** | **0.157** | `0.020 [0.000, 0.045]` | `0.055 [0.003, 0.104]` |

*(World-frame population mean direction in `A_simp`: `-158.0°` [90% HDI: `-186.2°, -131.4°`], i.e., **SSW (~202°)**, consistent with autumn migratory direction across the Alps; `A_axial` population axis: `-54.0°` / `126.0°`; `C_seq_axial` sequential shift: `+3.6°` [`-9.0°, +16.5°`], centred on 0°/180°.)*

### Table 6. Key Pairwise Contrasts & Factorial Interactions ($\Delta\kappa$, 90% HDI)
*(Sources: [05_contrasts_kappa_mu.csv](file:///c:/Users/Edward/Desktop/Github/DeathsheadMigration/cache/vr_plots/unwrap_py/tables/05_contrasts_kappa_mu.csv), [06_factorial_interactions.csv](file:///c:/Users/Edward/Desktop/Github/DeathsheadMigration/cache/vr_plots/unwrap_py/tables/06_factorial_interactions.csv))*

| Contrast / Interaction | `B_full` (Retention) $\Delta\kappa$ [90% HDI] ($P>0$) | `A_simp` (World-Frame) $\Delta\kappa$ [90% HDI] ($P>0$) | `A_axial` (180° World) $\Delta\kappa$ [90% HDI] ($P>0$) | `C_seq_axial` (0/180° Seq) $\Delta\kappa$ [90% HDI] ($P>0$) |
| --- | --- | --- | --- | --- |
| **`S - None`** | **`+0.214 [+0.107, +0.320]` (0.9997)** | `+0.028 [-0.019, +0.076]` (0.844) | `-0.059 [-0.132, +0.008]` (0.064) | `-0.012 [-0.078, +0.055]` (0.365) |
| **`L - None`** | `+0.037 [-0.039, +0.111]` (0.798) | `+0.010 [-0.032, +0.053]` (0.646) | `-0.040 [-0.121, +0.037]` (0.177) | `-0.013 [-0.079, +0.058]` (0.349) |
| **`M - None`** | `-0.036 [-0.099, +0.028]` (0.172) | `-0.019 [-0.051, +0.013]` (0.139) | `+0.023 [-0.069, +0.121]` (0.610) | `+0.029 [-0.052, +0.110]` (0.702) |
| **`LSM - None`** | **`+0.346 [+0.203, +0.482]` (1.0000)** | **`+0.263 [+0.135, +0.393]` (1.0000)** | `-0.083 [-0.170, -0.007]` (0.030) | `-0.041 [-0.125, +0.037]` (0.192) |
| **`LSM - SM`** (adding Landscape) | **`+0.219 [+0.089, +0.363]` (0.9980)** | **`+0.258 [+0.137, +0.380]` (1.0000)** | `-0.024 [-0.076, +0.017]` (0.151) | `-0.042 [-0.126, +0.039]` (0.186) |
| **`LSM - LS`** (adding Milky Way) | **`+0.196 [+0.057, +0.332]` (0.9933)** | **`+0.140 [+0.013, +0.274]` (0.9617)** | `-0.004 [-0.037, +0.028]` (0.381) | `-0.021 [-0.094, +0.050]` (0.305) |
| **`LS - S`** (Landscape + Stars vs S) | `-0.063 [-0.175, +0.046]` (0.162) | **`+0.095 [+0.001, +0.185]` (0.9722)** | `-0.020 [-0.066, +0.017]` (0.159) | `-0.008 [-0.080, +0.061]` (0.394) |
| **2-way `L × S`** | `+0.053 [-0.048, +0.151]` (0.814) | **`+0.158 [+0.074, +0.239]` (0.9998)** | `+0.025 [-0.045, +0.099]` (0.720) | `+0.009 [-0.057, +0.071]` (0.592) |
| **2-way `L × M`** | **`+0.128 [+0.024, +0.234]` (0.9795)** | **`+0.091 [+0.018, +0.166]` (0.9803)** | `-0.009 [-0.063, +0.045]` (0.411) | `-0.038 [-0.104, +0.024]` (0.164) |
| **2-way `S × M`** | **`+0.103 [+0.001, +0.203]` (0.9571)** | `+0.068 [-0.001, +0.142]` (0.9443) | `-0.018 [-0.080, +0.042]` (0.336) | `-0.011 [-0.073, +0.047]` (0.384) |
| **3-way `L × S × M`** | **`+0.308 [+0.142, +0.461]` (0.9999)** | **`+0.146 [+0.026, +0.258]` (0.9832)** | `+0.011 [-0.054, +0.081]` (0.587) | `+0.009 [-0.058, +0.081]` (0.585) |

> [!TIP]
> **Biological synthesis of the Milky Way (`M`) effect across models**:
> Adding the Milky Way to Landscape + Stars (`LSM - LS`) **significantly increases both heading retention** (`+0.196 [+0.057, +0.332]`, $P = 0.993$) **and world-frame compass precision** (`+0.140 [+0.013, +0.274]`, $P = 0.962$). Meanwhile, when presented **alone** (`M`), the Milky Way does *not* drive unipolar orientation across the full cohort — instead, `M` alone is the **only** condition whose point estimate exceeds `None` in both 180° bipolar/axial models (`A_axial` & `C_seq_axial`) and raw 180° flip rates (`18.3%`), consistent with a symmetrical band requiring Stars or Landscape to break its 180° ambiguity!

````carousel
![Predicted kappa and MRL across 2x2x2 design](C:/Users/Edward/.gemini/antigravity/brain/9ec78d18-ea63-4555-be15-475761527284/figures/exp1/08_predicted_kappa_mrl_2x2x2.png)
<!-- slide -->
![Posterior pairwise contrasts](C:/Users/Edward/.gemini/antigravity/brain/9ec78d18-ea63-4555-be15-475761527284/figures/exp1/09_posterior_contrasts.png)
<!-- slide -->
![Per-animal directions and alignment](C:/Users/Edward/.gemini/antigravity/brain/9ec78d18-ea63-4555-be15-475761527284/figures/exp1/10_animal_directions_and_alignment.png)
<!-- slide -->
![180-degree bipolar axial models](C:/Users/Edward/.gemini/antigravity/brain/9ec78d18-ea63-4555-be15-475761527284/figures/exp1/13_bipolar_axial_models.png)
````

---

## 7. Caveats, Skipped Optional Suites & Reproducibility

- **What ran**: Full 12-model core + 180° axial + sequential bipolar suite on all 4,794 QC90 trials (30 animals, 82 sessions).
- **What was skipped in this run (available via CLI)**: The optional 6-model QC/burn-in/`trial_order >= 3` sensitivity suite (`--skip-sensitivity` was passed) and the complete-design random-slope suite (`--skip-complete-rslope`), plus a focused run restricted only to the `Jaman/Milkyway` folder or externally QC-curated well-flying moths.
- **Pareto-$k$ note**: In Adaptive LOIO, `B_main`, `A_base`, `A_axial*`, and `C_seq_*` had `0/30` Pareto-$k > 0.7`; `B_rslope`, `B_base`, and `A_simp` had `1/30`; `B_full` and `B_tod` had `2/30` (max $k = 0.925\text{–}1.015$). The `B_main - B_base` (`0/30` $k>0.7$) and `B_full - B_base` gains agree to within `0.4` ELPD units.

```powershell
# Re-run full Experiment 1 pipeline (including sensitivity & complete-design suites)
.\.venv\Scripts\python.exe -u python/vr_unwrap_heading.py --cores 15

# Focused Milkyway directory run (skipping first 2 warm-up trials)
.\.venv\Scripts\python.exe -u python/vr_unwrap_heading.py --milkyway-dir-only --min-session-trial 3 --cores 15

# Externally QC-filtered subset (CSV with date/animal/trial/session columns)
.\.venv\Scripts\python.exe -u python/vr_unwrap_heading.py --include-csv path/to/good_fliers.csv --no-auto-qc --cores 15
```
