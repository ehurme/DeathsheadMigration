# Evaluation Note — Changes to `lagerveld_flight_profile.R`

This note records the bug fixes made to `../SigfoxTagPrep/R/lagerveld_flight_profile.R` and flags the methodological assumptions from **Lagerveld et al. (2024)** (*Movement Ecology* 12:81, doi:10.1186/s40462-024-00520-7 — originally developed for migratory *Pipistrellus nathusii* bats crossing the North Sea) that should be formally evaluated before applying the framework to *Acherontia atropos*.

---

## 1. Changes Made

### A. Spherical great-circle bearing in `compute_night_profiles()`
- **Before**: `hdg_deg <- (atan2(arr[1] - dep[1], arr[2] - dep[2]) * 180 / pi + 360) %% 360`
- **After**: Standard spherical great-circle initial bearing (`atan2(sin(dlon) * cos(lat2), cos(lat1) * sin(lat2) - sin(lat1) * cos(lat2) * cos(dlon))`).
- **Why**: Treating raw longitude/latitude differences as planar without multiplying $\Delta\text{lon}$ by $\cos(\text{lat})$ introduced a systematic ~10–11° heading bias at European migration latitudes (~47°N, where $\cos 47^\circ \approx 0.68$), biasing tailwind, crosswind, and required airspeed $v_a(z)$.

### B. Wind-direction convention & Eq. 4 feasibility filter in `compute_airspeed_alt_profile()`
- **Before**:
  - `interpolate_wind_to_altgrid()` stored meteorological **FROM** direction (`wind_heading_deg = atan2(-u, -v)`).
  - `compute_airspeed_alt_profile()` subtracted animal **TO** heading (`bat_hdg_deg`) from `wind_heading_deg` (a 180° convention mismatch), plugged `va_required` into `asin(va_required / vw)`, and used `90°` when `vw <= va_required`.
  - Consequence: pure tailwinds stronger than airspeed gave `angle = 180°` and were marked **`feasible = FALSE`**, while headwinds gave `0°` and were marked `TRUE`.
- **After**:
  - Added `wind_to_deg = (atan2(u, v) * 180 / pi + 360) %% 360` (direction wind blows **TO**, matching Lagerveld et al. 2024 Eqs. 2–4; kept `wind_heading_deg` for backwards compatibility).
  - Computed `angle_wind_track` between `wind_to_deg` and `ground_heading_deg`, and evaluated `alpha_max_deg = ifelse(vw > 0 & vmr_z < vw, asin(pmin(1, vmr_z / vw)) * 180 / pi, 180)` so `feasible = is.na(va_required) | angle_wind_track <= alpha_max_deg`.

### C. `NaN` guard on `p0_est` in `compute_night_profiles()`
- Guarded `mean(c(r1$era5_msl, r2$era5_msl), na.rm = TRUE) / 100` so all-`NA` pairs fall back cleanly to `1013.25` hPa instead of `NaN`.

---

## 2. Items to Evaluate Against Lagerveld et al. (2024) for Moths

1. **Feasibility airspeed ceiling ($v_a$ in Eq. 4)**:
   - Currently uses altitude-adjusted maximum-range speed `vmr_z` ($V_{\text{mr}}$). Check against Lagerveld et al. (2024) whether Eq. 4 should instead use a species-specific **maximum sustainable airspeed** $v_{a,\max}$, and whether altitudes with $v_{a,\text{req}} > v_{a,\max}$ should also be flagged infeasible even when $v_w \le v_{a,\max}$.
2. **Insect vs. bat aerodynamic parameters**:
   - `vmp_use = 4.5` m/s comes from Dreyer et al. (2021) for *A. atropos* ($V_{\text{mr}} = 4.5 \times 3^{1/4} \approx 5.92$ m/s), **but** `vmp_sd = 1.0` and `vmr_sd = 1.1` in `moth_all_tracks.R` / `moth_move2.R` are still the *Pipistrellus nathusii* bat wind-tunnel SDs from Troxell et al. (2019). Replace with hawkmoth-appropriate uncertainty bounds (and check whether the $3^{1/4}$ ratio from vertebrate fixed-wing/Pennycuick theory holds for flapping hawkmoth aerodynamics).
3. **Minimum airspeed vs. minimum Cost of Transport (CoT)**:
   - `summarise_optimal_altitudes()` currently defines optimal altitude as `which.min(va_required_ms)`. Because flapping flight power $P(v_a)$ is U-shaped, flying much slower than $V_{\text{mp}}(z)$ (e.g., in an extreme tailwind where $v_{a,\text{req}} \to 0$) does **not** minimize power or CoT, and does not account for climbing energy ($m g \dot{z}$) or cold-temperature flight limits aloft.
4. **Sigfox position error & interval length**:
   - Lagerveld et al. (2024) applied this profile to high-precision coastal telemetry over open sea. On 3-hourly Sigfox fixes (2–10 km radius) that may mix flight and roosting time, `gs_ms = dist_m / dt_s` can be biased low (if part of the interval was spent resting) or spiked high (by location error), shifting `va_required_ms` across all altitudes.
