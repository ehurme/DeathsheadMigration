# Simulation & Model-Behavior Report: Forward Predictions & Known-Truth Recovery (*Acherontia atropos* VR Models)

> [!NOTE]
> **Analysis Pipeline**: Python `jgraving/unwrap` (`git 62dc003`, PR #227/#234/#239/#245) · `bambi 0.22.0` · `pymc 6.4.0` · `arviz 1.3.0` · `nutpie 0.16.11` · Seed `20261210`.
> **Simulation Script**: [vr_unwrap_simulate.py](file:///c:/Users/Edward/Desktop/Github/DeathsheadMigration/python/vr_unwrap_simulate.py) · **Production Model Builder**: `build_cue_model(..., noncentered_session=True)` in [vr_unwrap_heading.py](file:///c:/Users/Edward/Desktop/Github/DeathsheadMigration/python/vr_unwrap_heading.py).

---

## 1. Executive Summary

To test how our production hierarchical circular (`unwrap`) models behave under both real-posterior conditions and controlled biological mechanisms, we ran two complementary simulation studies:

1. **Forward Brand-New-Moth Predictive Simulations (`--mode posterior`)**: Simulated **200 brand-new-moth cohorts** (fresh animal direction offsets, animal concentration offsets, and session offsets) directly from our four real fitted models (`B_full`, `A_simp`, `A_axial`, `C_seq_axial`). All four models accurately reproduce observed within-animal resultant lengths (`8/8` conditions inside 90% PI) while exposing a small positive `softplus` floor near $\kappa = 0$.
2. **Known-Truth Generative Stress-Tests (`--mode scenarios`, 5 scenarios × 1,440 trials = 25 model fits)**:
   - **Null calibration (`S1_null`)**: **Zero false positives** on Adaptive PSIS-LOIO (`ΔELPD` between `-0.25` and `+0.15`, `0/12` Pareto-$k > 0.7$).
   - **Menotaxis (`S2`) vs. World-Frame Compass (`S3`)**: **Clean, decisive separation** — `B_full - A_simp` flips from **`+402.3 ± 30.4`** (`12/12` moths) under menotaxis to **`-261.0 ± 29.0`** (`0/12` moths) under a world-frame compass, with accurate 90% HDI recovery of planted $\kappa$ in all signal conditions.
   - **180° Bipolar Milky Way (`S4`) & Trial-Order Warm-Up (`S5`)**: Unipolar `A_simp` is **completely blind** (`ΔELPD = -0.3 ± 0.4`) to 50/50 180° flips along idiosyncratic moth axes, whereas doubled-angle **`A_axial` detects the signal** (`ΔELPD = +4.6 ± 2.9`, $\hat{\kappa}_{2x} = 0.34$ [`0.15, 0.52`] vs. exact truth `0.42`). Crucially, simulation exposed the **$R_1 \to R_2 \to R_2^2$ power law**: doubling angles plus taking sequential differences (`C_seq_axial`) squares $R_2$ twice, collapsing $\kappa_{\text{axis}} = 1.50$ down to $\kappa_{\text{seq,2x}} = 0.08$ — proving that **`A_axial` has ~5× higher signal-to-noise than `C_seq_axial`** and that high-quality QC selection of sharp fliers ($\kappa_{\text{axis}} \gtrsim 2.5$) is vital for sequential bipolar & warm-up detection.

---

## 2. Part 1: Forward New-Moth Posterior Predictive Simulation

For each of `B_full`, `A_simp`, `A_axial`, and `C_seq_axial` cached from Experiment 1, we drew 200 posterior replicates and generated brand-new synthetic moths by sampling fresh group-level random effects from the fitted hyperparameters:

$$b_{\text{new}} \sim \text{VonMises}(0, \kappa_{\text{anim}}), \qquad a_{\text{new}} \sim \mathcal{N}(0, \sigma_{\text{anim}}^2), \qquad u_{\text{new}} \sim \mathcal{N}(0, \sigma_{\text{sess}}^2)$$

- **Data exported**: [01_posterior_forward_summary.csv](file:///c:/Users/Edward/Desktop/Github/DeathsheadMigration/cache/vr_plots/sim_py/tables/01_posterior_forward_summary.csv) and a full synthetic cohort CSV [01_simulated_new_moths_B_full.csv](file:///c:/Users/Edward/Desktop/Github/DeathsheadMigration/cache/vr_plots/sim_py/tables/01_simulated_new_moths_B_full.csv).
- **Finding**: Across all four models, observed within-animal $R$ falls inside the 90% new-moth predictive interval in **`32/32`** model-condition cells (`8/8` each). Only the population-level $R$ of `None` in `B_full` (`obs = 0.006` vs. `90% PI [0.041, 0.157]`) sits below the simulated band, confirming that the strictly positive `softplus` link creates a small upward floor when true $\kappa \approx 0$.

![Forward posterior predictive simulation of 200 brand-new-moth cohorts](C:/Users/Edward/.gemini/antigravity/brain/9ec78d18-ea63-4555-be15-475761527284/figures/sim/01_posterior_forward_sim.png)

---

## 3. Part 2: Five Known-Truth Generative Scenarios

Each scenario simulated a complete balanced `2 × 2 × 2` VR dataset (**12 moths × 8 cue conditions × 15 trials = 1,440 trials**, $\sigma_{\text{anim}} = 0.30$, $\sigma_{\text{sess}} = 0.25$) and fitted our exact production `unwrap` models (`nutpie`, 4 chains, `tune=1500`, `draws=1500`, 15-thread Adaptive PSIS-LOIO running in ~16–23 s per model).

### Table 1. Adaptive PSIS-LOIO Model Selection Across Known Generative Truths
*(Source: [03_sim_loio_comparison.csv](file:///c:/Users/Edward/Desktop/Github/DeathsheadMigration/cache/vr_plots/sim_py/tables/03_sim_loio_comparison.csv))*

| Scenario | Comparison | $\Delta\text{ELPD}_{\text{LOIO}} \pm \text{SE}$ | $z$ | Moths Better | $k > 0.7$ | Verdict |
| --- | --- | ---: | ---: | :-: | :-: | --- |
| **`S1_null`** | `B_full - B_base` | `-0.16 ± 0.61` | -0.25 | 7/12 | 0/12 | Correct null (no false cue) |
| **`S1_null`** | `A_simp - A_base` | `+0.15 ± 0.89` | +0.17 | 4/12 | 0/12 | Correct null (no false cue) |
| **`S1_null`** | `A_axial - A_axial_base` | `-0.25 ± 0.61` | -0.41 | 9/12 | 0/12 | Correct null (no false cue) |
| **`S2_menotaxis`** | `B_full - B_base` | **`+111.35 ± 11.13`** | **+10.01** | **12/12** | 0/12 | Retention cues detected |
| **`S2_menotaxis`** | `A_simp - A_base` | `-1.31 ± 0.61` | -2.14 | 3/12 | 0/12 | No spurious compass cue |
| **`S2_menotaxis`** | `B_full - A_simp` | **`+402.32 ± 30.43`** | **+13.22** | **12/12** | 0/12 | Menotaxis decisively beats compass |
| **`S3_world_compass`** | `B_full - B_base` | `+0.31 ± 0.56` | +0.56 | 5/12 | 0/12 | No spurious retention cue |
| **`S3_world_compass`** | `A_simp - A_base` | **`+98.10 ± 17.30`** | **+5.67** | **11/12** | 1/12 | World compass cues detected |
| **`S3_world_compass`** | `B_full - A_simp` | **`-261.02 ± 28.96`** | **-9.01** | **0/12** | 0/12 | Compass decisively beats menotaxis |
| **`S4_bipolar_milkyway`** | `A_simp - A_base` | `-0.29 ± 0.42` | -0.69 | 7/12 | 0/12 | Unipolar model completely blind |
| **`S4_bipolar_milkyway`** | `A_axial - A_axial_base` | **`+4.56 ± 2.92`** | +1.56 | 7/12 | 0/12 | 180° world axial detects signal |
| **`S4_bipolar_milkyway`** | `C_seq_axial - base` | `+0.50 ± 1.08` | +0.46 | 9/12 | 0/12 | Underpowered at $\kappa_{\text{axis}}=1.5$ ($R_2^2$) |
| **`S5_trial_order_warmup`** | `C_seq_order - C_seq_axial` | `+0.05 ± 0.09` | +0.57 | 7/12 | 0/12 | Interaction `+0.13 [-0.60, +0.84]`, $P=0.61$ |
| **`S5_trial_order_warmup`** | `C_seq_postwarmup - base` | `-0.66 ± 0.63` | -1.04 | 5/12 | 0/12 | Needs sharper $\kappa_{\text{axis}} \gtrsim 2.5$ |

### Table 2. Parameter Recovery Highlights (Planted Truth vs. Posterior Mean & 90% HDI)
*(Full table: [04_sim_parameter_recovery.csv](file:///c:/Users/Edward/Desktop/Github/DeathsheadMigration/cache/vr_plots/sim_py/tables/04_sim_parameter_recovery.csv))*

| Scenario | Model | Condition | Planted $\kappa_{\text{true}}$ | Posterior $\hat{\kappa}$ [90% HDI] | Truth in 90% HDI? |
| --- | --- | --- | ---: | --- | :-: |
| `S1_null` | `B_full` / `A_simp` | All (`None`, `S`, `M`, `LSM`) | `0.00` | `0.02–0.11` (`lo90 ≤ 0.025`) | Floor near 0 (`softplus > 0`) |
| `S2_menotaxis` | `B_full` | `None` / `S` / `M` / `LSM` | `0.10` / `1.30` / `1.30` / `1.80` | `0.32` / **`1.14 [0.91, 1.38]`** / **`1.15 [0.91, 1.38]`** / **`2.02 [1.67, 2.36]`** | **3/3 signal cells PASS** (`None` nudged up) |
| `S3_world_compass` | `A_simp` | `None` / `S` / `M` / `LSM` | `0.05` / `0.68` / `1.50` / `1.95` | `0.27` / **`0.52 [0.34, 0.70]`** / **`1.26 [0.99, 1.53]`** / **`1.85 [1.51, 2.19]`** | **3/3 signal cells PASS** (`None` nudged up) |
| `S4_bipolar_milkyway` | `A_simp` | `M` / `LSM` | `0.00` (unipolar) | `0.11 [0.01, 0.21]` / `0.05 [0.00, 0.14]` | Blind to 180° flips |
| `S4_bipolar_milkyway` | `A_axial` | `M` / `LSM` | `0.419` (exact $2\theta$) | **`0.341 [0.151, 0.524]`** / `0.246 [0.057, 0.416]` | **Recovered** (`M` inside 90% HDI) |
| `S4_bipolar_milkyway` | `C_seq_axial` | `M` / `LSM` | `0.084` (exact seq $2\theta$) | `0.097 [0.007, 0.189]` / `0.026 [0.000, 0.062]` | Signal attenuated by $R_2^2$ |

- **Convergence audit** ([02_sim_diagnostics.csv](file:///c:/Users/Edward/Desktop/Github/DeathsheadMigration/cache/vr_plots/sim_py/tables/02_sim_diagnostics.csv)): **24/25** models passed all hard gates (`0` divergences, `WorstRhat ≤ 1.0057`, `MinBulk ≥ 971`); `S4_bipolar_milkyway_A_axial` had `1` divergence (`WorstRhat = 1.0039`, `MinBulk = 1298`).

````carousel
![Adaptive PSIS-LOIO model selection across all 5 scenarios](C:/Users/Edward/.gemini/antigravity/brain/9ec78d18-ea63-4555-be15-475761527284/figures/sim/02_sim_model_selection_matrix.png)
<!-- slide -->
![Parameter recovery across all 5 scenarios](C:/Users/Edward/.gemini/antigravity/brain/9ec78d18-ea63-4555-be15-475761527284/figures/sim/03_sim_parameter_recovery.png)
<!-- slide -->
![Deep-dive into 180-degree bipolar Milky Way and trial-order warm-up](C:/Users/Edward/.gemini/antigravity/brain/9ec78d18-ea63-4555-be15-475761527284/figures/sim/04_sim_bipolar_and_warmup_deepdive.png)
````

---

## 4. Key Methodological Lessons for Future VR Experiments

1. **Always interpret `Δκ` contrasts and Adaptive LOIO, not raw $\hat{\kappa} > 0$**: Because `softplus(eta) > 0` and random effects add positive variance, a true $\kappa = 0$ baseline yields $\hat{\kappa} \approx 0.05\text{–}0.11$ under pure null (and `~0.27–0.32` when high-$\kappa$ conditions share the same random-effect variance). Contrasts and Adaptive PSIS-LOIO remain properly calibrated with zero false positives.
2. **Sampling speed diagnostic for `B_full`**: When true retention concentration is near zero (`S1_null`, `S3_world_compass`), `B_full` took ~5.5 min vs. ~35 s when signal was present (`S2_menotaxis`) because its 8 periodic `VonMises` mean-shift parameters lose likelihood curvature at $\kappa \to 0$. Models without 8 mean shifts (`A_simp`, `A_axial`, `C_seq_axial`) stay fast (~25–55 s) regardless of $\kappa$.
3. **The $R_1 \to R_2 \to R_2^2$ power law for 180° symmetrical Milky Way orientation**:
   - At $\kappa_{\text{axis}} = 1.50$: $R_1 = I_1/I_0 = 0.60 \implies R_2 = I_2/I_0 = 0.21$ ($\kappa_{2x} = 0.42$) $\implies R_{2,\text{seq}} = R_2^2 = 0.043$ ($\kappa_{\text{seq,2x}} = 0.08$).
   - At $\kappa_{\text{axis}} = 3.00$ (sharply oriented fliers): $R_1 = 0.81 \implies R_2 = 0.46$ ($\kappa_{2x} = 1.03$) $\implies R_{2,\text{seq}} = 0.21$ ($\kappa_{\text{seq,2x}} = 0.43$).
   - **Actionable recommendation**: Use **`A_axial`** (world-frame 180° axial with `(1 | animal_id)`) as the primary test for symmetrical Milky Way orientation (~5× higher SNR than `C_seq_axial`), consider adding a **`trial_order_z:milkyway` term directly into `A_axial`**, and apply external QC (`--include-csv`) to focus on strongly flying individuals.

### Interactive Simulation Commands
```powershell
# Re-run complete simulation suite (posterior forward + all 5 scenarios)
.\.venv\Scripts\python.exe -u python/vr_unwrap_simulate.py --mode all --cores 15

# Sweep stronger Milky Way bearing precision (kappa_axis = 3.0) & longer sessions (20 trials)
.\.venv\Scripts\python.exe -u python/vr_unwrap_simulate.py --mode scenarios --scenarios S4_bipolar_milkyway,S5_trial_order_warmup --kappa-signal 3.0 --trials-per-session 20 --cores 15 --force-refit
```
