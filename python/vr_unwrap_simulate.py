"""Generative simulation & model-behavior explorer for Death's-head hawkmoth VR models.

Two complementary ways to explore how our Bayesian `unwrap` circular models behave:

1. **Forward Posterior Predictive Simulation (`--mode posterior` or `all`)**:
   Draws synthetic VR trials directly from our already-fitted cached models
   (`B_full`, `A_simp`, `A_axial`, `C_seq_axial`), both for observed moths and
   for *brand-new* unobserved moths (fresh animal direction & concentration
   offsets + fresh session offsets), exporting a synthetic CSV dataset and
   comparing real vs. simulated distributions.

2. **Known-Truth Generative Stress-Test Scenarios (`--mode scenarios` or `all`)**:
   Generates synthetic 2x2x2 (Landscape x Stars x Milky Way) VR datasets with
   exact planted biological mechanisms, fits our exact production `unwrap`
   models (`build_cue_model`), checks hard convergence gates, runs Adaptive
   PSIS-LOIO, and tests parameter recovery & model-selection separation:
     - `S1_null`             : Pure uniform random flight (kappa = 0; false-positive check)
     - `S2_menotaxis`        : Pure initial-heading retention under S & M (B should crush A)
     - `S3_world_compass`    : Pure geographic compass under M & LSM (A should crush B)
     - `S4_bipolar_milkyway` : Symmetrical 180-deg bipolar Milky Way (50/50 flips along
                               animal-specific axes; unipolar A_simp is blind while
                               A_axial & C_seq_axial recover the true signal)
     - `S5_trial_order_warmup`: Moths fly randomly on trials 1..W then lock onto a
                               Milky Way bearing (showing warm-up dilution vs.
                               C_seq_order and post-warm-up filtering)

Usage (from repository root DeathsheadMigration/):
  .venv/Scripts/python.exe -u python/vr_unwrap_simulate.py --cores 15
  .venv/Scripts/python.exe -u python/vr_unwrap_simulate.py --mode posterior
  .venv/Scripts/python.exe -u python/vr_unwrap_simulate.py --scenarios S4_bipolar_milkyway,S5_trial_order_warmup --n-animals 15 --trials-per-session 20
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import Any

import arviz as az
import matplotlib.gridspec as gridspec
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import xarray as xr
from joblib import Parallel, delayed
from scipy.special import iv

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from vr_unwrap_common import (  # noqa: E402
    AMBER,
    BLUE,
    COND_COLS,
    COND_LEVELS,
    DATA,
    GREY,
    INK,
    MUTED,
    RIM_RING,
    RULE,
    A_of_kappa,
    apply_unwrap_style,
    check_gates,
    circ_mean_rad,
    compute_loio_vonmises,
    dataframe_hash,
    fit_or_load_bambi,
    inverse_softplus,
    record_environment,
    resultant,
    ring_axes,
    ring_curve,
    safe_inverse_A1,
    save_fig,
    softplus,
    von_mises_kde,
    wrap_pi,
)
from vr_unwrap_heading import (  # noqa: E402
    BIPOLAR_TOL_DEG,
    INPUT_CSV,
    build_cue_model,
    prepare_vr_cue_data,
    summarise_posteriors,
)

# ── Configuration ─────────────────────────────────────────────────────────────

CACHE_DIR = Path("cache")
SIM_CACHE_DIR = CACHE_DIR / "sim_py"
PLOT_DIR = CACHE_DIR / "vr_plots" / "sim_py"
TABLE_DIR = PLOT_DIR / "tables"

SEED = 20261210
CHAINS = 4
DRAWS = 1500
TUNE = 1500
TARGET_ACCEPT = 0.92

COND_FACTORS: dict[str, tuple[int, int, int]] = {
    "None": (0, 0, 0),
    "L":    (1, 0, 0),
    "S":    (0, 1, 0),
    "M":    (0, 0, 1),
    "LS":   (1, 1, 0),
    "LM":   (1, 0, 1),
    "SM":   (0, 1, 1),
    "LSM":  (1, 1, 1),
}

ALL_SCENARIOS = [
    "S1_null",
    "S2_menotaxis",
    "S3_world_compass",
    "S4_bipolar_milkyway",
    "S5_trial_order_warmup",
]


# ── Helpers: Theoretical axial & sequential kappa ─────────────────────────────

def theoretical_axial_kappa(kappa_axis: float) -> tuple[float, float]:
    """Exact doubled-angle (2*theta) equivalent kappa & R2 for a von Mises / 180-deg bipolar flight.

    For y = theta_0 + eps (+ pi with any probability p), E[cos(2*(y - theta_0))]
    = I2(kappa_axis) / I0(kappa_axis) = R2, regardless of the 180-deg flip rate.
    """
    if kappa_axis <= 1e-9:
        return 0.0, 0.0
    r2 = float(iv(2, kappa_axis) / iv(0, kappa_axis))
    return float(safe_inverse_A1(r2)), r2


def theoretical_seq_axial_kappa(kappa_axis: float) -> tuple[float, float]:
    """Exact sequential doubled-angle (2*(y_t - y_{t-1})) equivalent kappa & R2_seq."""
    if kappa_axis <= 1e-9:
        return 0.0, 0.0
    r2 = float(iv(2, kappa_axis) / iv(0, kappa_axis))
    r2_seq = r2 * r2
    return float(safe_inverse_A1(r2_seq)), r2_seq


# ── Part 1: Forward Posterior Predictive Simulation from Real Fitted Models ───

def simulate_from_posterior_new_moths(
    idata: az.InferenceData,
    model: Any,
    df_template: pd.DataFrame,
    *,
    n_rep: int = 200,
    seed: int = SEED,
    group_col: str = "animal_id",
    session_col: str = "session_id",
    axial: bool = False,
) -> dict[str, Any]:
    """Generate synthetic datasets for *brand-new* moths from a fitted `unwrap` posterior.

    Unlike standard in-sample PPC (which reuses fitted animal/session offsets),
    this draws fresh population-level random effects for every simulated moth
    and session:
      b_new ~ VonMises(0, 1|animal_id_kappa)
      a_new ~ Normal(0, kappa_1|animal_id_sigma)
      u_new ~ Normal(0, kappa_1|session_id_sigma)
    """
    rng = np.random.default_rng(seed)
    post = idata.posterior
    nc, nd = int(post.sizes["chain"]), int(post.sizes["draw"])
    per_chain = max(1, int(np.ceil(n_rep / nc)))
    draw_sel = np.linspace(0, nd - 1, min(nd, per_chain), dtype=int)
    sub_idata = xr.DataTree.from_dict({"posterior": post.isel(draw=draw_sel)})

    pred_pop = model.predict(
        sub_idata, kind="response_params", include_group_specific=False, inplace=False
    )
    mu_pop = wrap_pi(pred_pop.posterior["mu"].values).reshape(-1, len(df_template))[:n_rep]
    eta_pop = inverse_softplus(pred_pop.posterior["kappa"].values).reshape(-1, len(df_template))[:n_rep]
    del pred_pop

    def _get_param(name: str, default: float) -> np.ndarray:
        if name in sub_idata.posterior.data_vars:
            return sub_idata.posterior[name].transpose("chain", "draw").values.reshape(-1)[:n_rep]
        return np.full(n_rep, default, dtype=float)

    k_anim = _get_param(f"1|{group_col}_kappa", 1e6)
    sd_anim = _get_param(f"kappa_1|{group_col}_sigma", 0.0)
    sd_sess = _get_param(f"kappa_1|{session_col}_sigma", 0.0)

    anim_codes, anim_uniques = pd.factorize(df_template[group_col].astype(str), sort=True)
    sess_codes, sess_uniques = pd.factorize(df_template[session_col].astype(str), sort=True)
    n_a, n_s = len(anim_uniques), len(sess_uniques)

    y_sim = np.empty((n_rep, len(df_template)), dtype=float)
    for r in range(n_rep):
        b_new = rng.vonmises(0.0, max(float(k_anim[r]), 1e-6), size=n_a) if k_anim[r] < 1e5 else np.zeros(n_a)
        a_new = rng.normal(0.0, max(float(sd_anim[r]), 0.0), size=n_a)
        u_new = rng.normal(0.0, max(float(sd_sess[r]), 0.0), size=n_s)
        mu_r = wrap_pi(mu_pop[r] + b_new[anim_codes])
        kap_r = softplus(eta_pop[r] + a_new[anim_codes] + u_new[sess_codes])
        y_sim[r] = wrap_pi(rng.vonmises(mu_r, np.maximum(kap_r, 1e-8)))

    # Summarize condition-level & per-animal R across simulated replications
    cond_rows = []
    for c in COND_LEVELS:
        idx = np.flatnonzero(df_template["condition"].astype(str).to_numpy() == c)
        if idx.size == 0:
            continue
        r_reps = np.array([resultant(y_sim[r, idx]) for r in range(n_rep)])
        # Within-animal mean R across new moths
        anim_r_reps = []
        sub_anim = anim_codes[idx]
        uniq_a = np.unique(sub_anim)
        for r in range(n_rep):
            ar = [resultant(y_sim[r, idx[sub_anim == a]]) for a in uniq_a if np.sum(sub_anim == a) >= 3]
            anim_r_reps.append(float(np.mean(ar)) if ar else np.nan)
        anim_r_reps = np.asarray(anim_r_reps)
        cond_rows.append(
            {
                "condition": c,
                "n_trials": int(idx.size),
                "sim_R_pop_mean": float(np.nanmean(r_reps)),
                "sim_R_pop_lo90": float(np.nanquantile(r_reps, 0.05)),
                "sim_R_pop_hi90": float(np.nanquantile(r_reps, 0.95)),
                "sim_R_anim_mean": float(np.nanmean(anim_r_reps)),
                "sim_R_anim_lo90": float(np.nanquantile(anim_r_reps, 0.05)),
                "sim_R_anim_hi90": float(np.nanquantile(anim_r_reps, 0.95)),
            }
        )

    # Export one full synthetic cohort DataFrame (draw 0) for external inspection
    sample_df = df_template[
        ["experiment_date", "animal_id", "session_id", "condition", "landscape", "stars", "milkyway", "session_trial_order", "start_heading_deg"]
    ].copy()
    sample_df["animal_id"] = "SIM_" + sample_df["animal_id"].astype(str)
    sample_df["sim_angle_rad"] = y_sim[0]
    sample_df["sim_angle_deg"] = np.rad2deg(y_sim[0] / 2.0 if axial else y_sim[0])

    return {
        "y_sim": y_sim,
        "cond_summary": pd.DataFrame(cond_rows),
        "sample_df": sample_df,
    }


def run_posterior_forward_simulations(raw_trials: pd.DataFrame, n_rep: int = 200) -> pd.DataFrame | None:
    """Run forward new-moth simulations from cached real fits (`B_full`, `A_simp`, `A_axial`, `C_seq_axial`)."""
    df_qc, _ = prepare_vr_cue_data(raw_trials, "mean_hdg_b5")
    df_seq = df_qc[np.isfinite(df_qc["y_seq_axial"])].copy().reset_index(drop=True)
    df_seq["animal_id"] = pd.Categorical(df_seq["animal_id"].astype(str))
    df_seq["session_id"] = pd.Categorical(df_seq["session_id"].astype(str))

    specs = [
        ("B_full",      "Model B_full (Heading Retention)",      df_qc,  "y_ret",       False),
        ("A_simp",      "Model A_simp (World-Frame Compass)",    df_qc,  "y_world",     False),
        ("A_axial",     "Model A_axial (World 180-deg Axial)",   df_qc,  "y_axial",     True),
        ("C_seq_axial", "Model C_seq_axial (0/180-deg Seq)",     df_seq, "y_seq_axial", True),
    ]

    all_summaries = []
    sim_store: dict[str, dict[str, Any]] = {}
    for nm, lbl, df_use, ycol, is_ax in specs:
        nc_path = CACHE_DIR / f"py_vr_unwrap_{nm}.nc"
        if not nc_path.exists():
            print(f"  Skipping posterior forward sim for {nm}: {nc_path} not found.")
            continue
        print(f"Forward-simulating {n_rep} brand-new-moth cohorts from cached {nm}...")
        idata = az.from_netcdf(nc_path)
        model, _, _, _ = build_cue_model(nm, df_use)
        sim = simulate_from_posterior_new_moths(
            idata, model, df_use, n_rep=n_rep, seed=SEED + len(sim_store) * 17, axial=is_ax
        )
        # Attach observed R for direct comparison
        obs_pop, obs_anim = [], []
        for c in sim["cond_summary"]["condition"]:
            sub = df_use[df_use["condition"].astype(str) == c]
            obs_pop.append(resultant(sub[ycol].to_numpy(float)))
            ar = [resultant(g[ycol].to_numpy(float)) for _, g in sub.groupby("animal_id", observed=True) if len(g) >= 3]
            obs_anim.append(float(np.mean(ar)) if ar else np.nan)
        cs = sim["cond_summary"].copy()
        cs.insert(0, "model", lbl)
        cs["obs_R_pop"] = obs_pop
        cs["obs_R_anim"] = obs_anim
        all_summaries.append(cs)
        sim_store[nm] = {"sim": sim, "summary": cs, "df": df_use, "ycol": ycol, "label": lbl, "axial": is_ax}
        if nm == "B_full":
            sim["sample_df"].to_csv(TABLE_DIR / "01_simulated_new_moths_B_full.csv", index=False)

    if not all_summaries:
        return None

    full_tbl = pd.concat(all_summaries, ignore_index=True)
    full_tbl.to_csv(TABLE_DIR / "01_posterior_forward_summary.csv", index=False)

    # Figure 01: Observed vs. New-Moth Posterior Forward Simulations
    fig = plt.figure(figsize=(11.8, 7.6))
    gs = gridspec.GridSpec(2, 2, figure=fig, wspace=0.28, hspace=0.38)
    x = np.arange(len(COND_LEVELS))
    for i, nm in enumerate(["B_full", "A_simp", "A_axial", "C_seq_axial"]):
        if nm not in sim_store:
            continue
        ax = fig.add_subplot(gs[i // 2, i % 2])
        cs = sim_store[nm]["summary"].set_index("condition").reindex(COND_LEVELS).reset_index()
        ax.errorbar(
            x - 0.12, cs["sim_R_anim_mean"],
            yerr=[cs["sim_R_anim_mean"] - cs["sim_R_anim_lo90"], cs["sim_R_anim_hi90"] - cs["sim_R_anim_mean"]],
            fmt="o", color=BLUE, capsize=3, lw=1.4, ms=5, label="Simulated new moths (within-animal R, 90% PI)",
        )
        ax.scatter(x - 0.12, cs["obs_R_anim"], marker="D", s=34, color=AMBER, edgecolor=INK, lw=0.6, zorder=5,
                   label="Observed moths (within-animal R)")
        ax.errorbar(
            x + 0.15, cs["sim_R_pop_mean"],
            yerr=[cs["sim_R_pop_mean"] - cs["sim_R_pop_lo90"], cs["sim_R_pop_hi90"] - cs["sim_R_pop_mean"]],
            fmt="s", color=GREY, capsize=2.5, lw=1.1, ms=4.2, label="Simulated population R (90% PI)",
        )
        ax.scatter(x + 0.15, cs["obs_R_pop"], marker="^", s=30, color=INK, zorder=5, label="Observed population R")
        ax.set_xticks(x)
        ax.set_xticklabels(COND_LEVELS)
        ax.set_ylim(0.0, max(0.55, float(np.nanmax(cs[["sim_R_anim_hi90", "obs_R_anim"]].to_numpy())) * 1.15))
        ax.set_ylabel("Mean resultant length R")
        ax.set_title(sim_store[nm]["label"], fontweight="bold", loc="left")
        if i == 0:
            ax.legend(loc="upper left", fontsize=7.2)

    fig.suptitle(
        f"Forward Posterior Predictive Simulation ({n_rep} brand-new-moth cohorts from fitted unwrap models)",
        fontweight="bold", fontsize=11, y=0.99,
    )
    save_fig(fig, PLOT_DIR, "01_posterior_forward_sim")
    return full_tbl


# ── Part 2: Known-Truth Generative VR Simulator ───────────────────────────────

def simulate_vr_experiment(
    scenario: str,
    *,
    n_animals: int = 12,
    trials_per_session: int = 15,
    kappa_signal: float = 1.5,
    flip180_prob: float = 0.50,
    warmup_trials: int = 4,
    sigma_anim_k: float = 0.30,
    sigma_sess_k: float = 0.25,
    seed: int = SEED,
) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Simulate a complete 2x2x2 VR hawkmoth experiment under a known biological mechanism.

    Returns (df_sim, truth_meta) where `df_sim` has the exact column schema expected
    by `vr_unwrap_heading.build_cue_model`.
    """
    rng = np.random.default_rng(seed)
    rows: list[dict[str, Any]] = []

    # Animal-level latent traits
    anim_ids = [f"SIM_{i + 1:02d}" for i in range(n_animals)]
    anim_k_eff = rng.normal(0.0, sigma_anim_k, size=n_animals)
    # Turning bias for menotaxis (tight around 0 deg, kappa=6)
    anim_turn_bias = rng.vonmises(0.0, 6.0, size=n_animals)
    # World compass bearing for S3 (clustered around 180 deg S, kappa=3)
    anim_compass_mu = wrap_pi(np.pi + rng.vonmises(0.0, 3.0, size=n_animals))
    # Idiosyncratic Milky Way axis for S4/S5 (uniform across [0, 360) per moth!)
    anim_bipolar_axis = rng.uniform(-np.pi, np.pi, size=n_animals)

    truth_kappa_by_cond: dict[str, float] = {c: 0.0 for c in COND_LEVELS}
    truth_target_family = "null"
    truth_note = ""

    for ai, aid in enumerate(anim_ids):
        vr_arena = "VR1" if ai % 2 == 0 else "VR2"
        vr_c = -0.5 if vr_arena == "VR1" else 0.5
        for cond in COND_LEVELS:
            L, S, M = COND_FACTORS[cond]
            sess_id = f"20261201_{vr_arena}_{aid}_{cond}"
            sess_k_eff = float(rng.normal(0.0, sigma_sess_k))

            for tr in range(1, trials_per_session + 1):
                start_rad = float(rng.uniform(-np.pi, np.pi))

                if scenario == "S1_null":
                    truth_target_family = "null"
                    truth_note = "Uniform random flight (kappa = 0 across all 8 cue combinations)"
                    y_world = float(rng.uniform(-np.pi, np.pi))

                elif scenario == "S2_menotaxis":
                    truth_target_family = "B_retention"
                    truth_note = (
                        f"Pure menotaxis (holds start_heading): S & M boost kappa_ret "
                        f"(None=0.10, S={0.8*kappa_signal:.2f}, M={0.8*kappa_signal:.2f}, LSM={1.2*kappa_signal:.2f})"
                    )
                    base_k = 0.10 + (0.8 * kappa_signal if S else 0.0) + (0.8 * kappa_signal if M else 0.0)
                    if L and S and M:
                        base_k = 1.2 * kappa_signal
                    truth_kappa_by_cond[cond] = base_k
                    eta = float(inverse_softplus(max(base_k, 1e-4))) + anim_k_eff[ai] + sess_k_eff
                    kap = float(softplus(eta))
                    y_ret_draw = float(rng.vonmises(anim_turn_bias[ai], max(kap, 1e-8)))
                    y_world = float(wrap_pi(start_rad + y_ret_draw))

                elif scenario == "S3_world_compass":
                    truth_target_family = "A_world"
                    truth_note = (
                        f"Pure geographic compass (180 deg S, kappa_anim=3): "
                        f"M={kappa_signal:.2f}, LSM={1.3*kappa_signal:.2f}, ignores start heading"
                    )
                    base_k = 0.05
                    if M and not (L and S):
                        base_k = kappa_signal
                    elif L and S and M:
                        base_k = 1.3 * kappa_signal
                    elif S and not M:
                        base_k = 0.45 * kappa_signal
                    truth_kappa_by_cond[cond] = base_k
                    eta = float(inverse_softplus(max(base_k, 1e-4))) + anim_k_eff[ai] + sess_k_eff
                    kap = float(softplus(eta))
                    y_world = float(wrap_pi(rng.vonmises(anim_compass_mu[ai], max(kap, 1e-8))))

                elif scenario == "S4_bipolar_milkyway":
                    truth_target_family = "A_axial_and_C_seq"
                    k2_eq, r2_eq = theoretical_axial_kappa(kappa_signal)
                    ks_eq, rs_eq = theoretical_seq_axial_kappa(kappa_signal)
                    truth_note = (
                        f"Symmetrical 180-deg bipolar Milky Way (M=1: kappa_axis={kappa_signal:.2f}, "
                        f"flip={100*flip180_prob:.0f}%, idiosyncratic moth axes -> "
                        f"true 2x kappa={k2_eq:.2f}, seq 2x kappa={ks_eq:.2f})"
                    )
                    if M == 1:
                        truth_kappa_by_cond[cond] = k2_eq
                        eta = float(inverse_softplus(kappa_signal)) + anim_k_eff[ai] + sess_k_eff
                        kap = float(softplus(eta))
                        flip = np.pi if rng.random() < flip180_prob else 0.0
                        y_world = float(wrap_pi(rng.vonmises(anim_bipolar_axis[ai] + flip, max(kap, 1e-8))))
                    else:
                        truth_kappa_by_cond[cond] = 0.0
                        y_world = float(rng.uniform(-np.pi, np.pi))

                elif scenario == "S5_trial_order_warmup":
                    truth_target_family = "C_seq_order"
                    ks_eq, _ = theoretical_seq_axial_kappa(kappa_signal)
                    truth_note = (
                        f"Trial-order warm-up: M=1 random on trials 1..{warmup_trials}, "
                        f"then locks onto bipolar axis (kappa_axis={kappa_signal:.2f}, "
                        f"flip={100*flip180_prob:.0f}%, post-warmup seq 2x kappa={ks_eq:.2f})"
                    )
                    if M == 1 and tr > warmup_trials:
                        truth_kappa_by_cond[cond] = ks_eq
                        eta = float(inverse_softplus(kappa_signal)) + anim_k_eff[ai] + sess_k_eff
                        kap = float(softplus(eta))
                        flip = np.pi if rng.random() < flip180_prob else 0.0
                        y_world = float(wrap_pi(rng.vonmises(anim_bipolar_axis[ai] + flip, max(kap, 1e-8))))
                    else:
                        if M == 0:
                            truth_kappa_by_cond[cond] = 0.0
                        y_world = float(rng.uniform(-np.pi, np.pi))
                else:
                    raise ValueError(f"Unknown scenario: {scenario}")

                rows.append(
                    {
                        "experiment_date": "2026-12-01",
                        "source_folder": sess_id,
                        "session_id": sess_id,
                        "animal_id": aid,
                        "vr": vr_arena,
                        "vr_c": vr_c,
                        "condition": cond,
                        "landscape": L,
                        "stars": S,
                        "milkyway": M,
                        "L_c": L - 0.5,
                        "S_c": S - 0.5,
                        "M_c": M - 0.5,
                        "current_trial": tr,
                        "session_trial_order": tr,
                        "start_rad": start_rad,
                        "start_heading_deg": float(np.rad2deg(start_rad)),
                        "y_world": y_world,
                        "y_ret": float(wrap_pi(y_world - start_rad)),
                        "y_axial": float(wrap_pi(2.0 * y_world)),
                    }
                )

    df = pd.DataFrame(rows)
    df = df.sort_values(["animal_id", "session_id", "session_trial_order"], kind="stable").reset_index(drop=True)
    df["prev_y_world"] = df.groupby("session_id", observed=True)["y_world"].shift(1)
    df["y_seq"] = wrap_pi(df["y_world"].to_numpy(float) - df["prev_y_world"].to_numpy(float))
    df["y_seq_deg"] = np.rad2deg(df["y_seq"])
    df["y_seq_axial"] = wrap_pi(2.0 * df["y_seq"].to_numpy(float))
    abs_seq = np.abs(df["y_seq_deg"].to_numpy(float))
    df["is_same_bearing_30"] = np.isfinite(abs_seq) & (abs_seq <= BIPOLAR_TOL_DEG)
    df["is_bipolar_flip_180_30"] = np.isfinite(abs_seq) & (np.abs(180.0 - abs_seq) <= BIPOLAR_TOL_DEG)

    df["condition"] = pd.Categorical(df["condition"], categories=COND_LEVELS, ordered=True)
    df["animal_id"] = pd.Categorical(df["animal_id"].astype(str))
    df["session_id"] = pd.Categorical(df["session_id"].astype(str))
    sto = df["session_trial_order"].to_numpy(float)
    df["trial_order_z"] = (sto - np.mean(sto)) / max(float(np.std(sto, ddof=1)), 1e-8)

    truth = {
        "scenario": scenario,
        "target_family": truth_target_family,
        "note": truth_note,
        "n_animals": n_animals,
        "trials_per_session": trials_per_session,
        "kappa_signal": kappa_signal,
        "flip180_prob": flip180_prob,
        "warmup_trials": warmup_trials,
        "sigma_anim_k": sigma_anim_k,
        "sigma_sess_k": sigma_sess_k,
        "kappa_by_cond": truth_kappa_by_cond,
    }
    return df, truth


# ── Worker for Parallel Model Fitting inside Scenarios ────────────────────────

def _fit_sim_model_worker(
    tag: str,
    spec: str,
    df_use: pd.DataFrame,
    d_hash: str,
    seed: int,
    draws: int,
    tune: int,
    chains: int,
    cores_per_model: int,
    force_refit: bool,
) -> dict[str, Any]:
    model, circ_v, y_col, slopes = build_cue_model(spec, df_use, noncentered_session=True)
    idata = fit_or_load_bambi(
        tag,
        model,
        cache_dir=SIM_CACHE_DIR,
        prefix="sim",
        data_hash=d_hash,
        seed=seed,
        draws=draws,
        tune=tune,
        chains=chains,
        cores=cores_per_model,
        target_accept=TARGET_ACCEPT,
        force_refit=force_refit,
    )
    dg = check_gates(idata, tag, circ_var_names=circ_v, family="vonmises")
    return {"tag": tag, "spec": spec, "y_col": y_col, "slopes": slopes, "diag": dg}


def _prep_seq_df(df: pd.DataFrame, min_trial: int | None = None) -> pd.DataFrame:
    d = df[np.isfinite(df["y_seq_axial"])].copy()
    if min_trial is not None:
        d = d[d["session_trial_order"] >= min_trial].copy()
    d = d.reset_index(drop=True)
    d["animal_id"] = pd.Categorical(d["animal_id"].astype(str))
    d["session_id"] = pd.Categorical(d["session_id"].astype(str))
    sto = d["session_trial_order"].to_numpy(float)
    d["trial_order_z"] = (sto - np.mean(sto)) / max(float(np.std(sto, ddof=1)), 1e-8)
    return d


def run_scenario(
    scenario: str,
    *,
    n_animals: int,
    trials_per_session: int,
    kappa_signal: float,
    flip180_prob: float,
    warmup_trials: int,
    n_jobs: int,
    loio_backend: str,
    loio_float32: bool,
    force_refit: bool,
    seed_offset: int,
) -> dict[str, Any]:
    """Generate synthetic data for one scenario, fit candidate models, and run Adaptive LOIO."""
    print(f"\n{'=' * 78}\nScenario {scenario}\n{'=' * 78}")
    df_sim, truth = simulate_vr_experiment(
        scenario,
        n_animals=n_animals,
        trials_per_session=trials_per_session,
        kappa_signal=kappa_signal,
        flip180_prob=flip180_prob,
        warmup_trials=warmup_trials,
        seed=SEED + seed_offset * 100,
    )
    print(f"  Truth: {truth['note']}")
    print(
        f"  Simulated {len(df_sim)} trials ({df_sim['animal_id'].nunique()} animals, "
        f"{df_sim['session_id'].nunique()} sessions)"
    )

    df_seq = _prep_seq_df(df_sim)
    df_seq_post = _prep_seq_df(df_sim, min_trial=warmup_trials + 1)

    h_full = dataframe_hash(df_sim, ["animal_id", "session_id", "condition", "y_ret", "y_world", "y_axial", "trial_order_z"])
    h_seq = dataframe_hash(df_seq, ["animal_id", "session_id", "condition", "y_seq_axial", "trial_order_z"])
    h_post = dataframe_hash(df_seq_post, ["animal_id", "session_id", "condition", "y_seq_axial", "trial_order_z"])

    # Candidate models tailored to each scenario
    if scenario == "S1_null":
        jobs = [
            ("B_full", "B_full", df_sim, h_full, False),
            ("B_base", "B_base", df_sim, h_full, False),
            ("A_simp", "A_simp", df_sim, h_full, False),
            ("A_base", "A_base", df_sim, h_full, False),
            ("A_axial", "A_axial", df_sim, h_full, True),
            ("A_axial_base", "A_axial_base", df_sim, h_full, True),
        ]
    elif scenario in ("S2_menotaxis", "S3_world_compass"):
        jobs = [
            ("B_full", "B_full", df_sim, h_full, False),
            ("B_base", "B_base", df_sim, h_full, False),
            ("A_simp", "A_simp", df_sim, h_full, False),
            ("A_base", "A_base", df_sim, h_full, False),
        ]
    elif scenario == "S4_bipolar_milkyway":
        jobs = [
            ("A_simp", "A_simp", df_sim, h_full, False),
            ("A_base", "A_base", df_sim, h_full, False),
            ("A_axial", "A_axial", df_sim, h_full, True),
            ("A_axial_base", "A_axial_base", df_sim, h_full, True),
            ("C_seq_axial", "C_seq_axial", df_seq, h_seq, True),
            ("C_seq_axial_base", "C_seq_axial_base", df_seq, h_seq, True),
        ]
    elif scenario == "S5_trial_order_warmup":
        jobs = [
            ("C_seq_axial", "C_seq_axial", df_seq, h_seq, True),
            ("C_seq_order", "C_seq_order", df_seq, h_seq, True),
            ("C_seq_axial_base", "C_seq_axial_base", df_seq, h_seq, True),
            ("C_seq_postwarmup", "C_seq_axial", df_seq_post, h_post, True),
            ("C_seq_postwarmup_base", "C_seq_axial_base", df_seq_post, h_post, True),
        ]
    else:
        raise ValueError(scenario)

    n_par = max(1, min(len(jobs), n_jobs // CHAINS))
    cores_each = max(1, min(CHAINS, n_jobs // n_par))
    if n_par > 1:
        fit_results = Parallel(n_jobs=n_par, prefer="processes")(
            delayed(_fit_sim_model_worker)(
                f"{scenario}_{mname}",
                spec,
                df_m,
                hm,
                SEED + seed_offset * 100 + idx + 1,
                DRAWS,
                TUNE,
                CHAINS,
                cores_each,
                force_refit,
            )
            for idx, (mname, spec, df_m, hm, _) in enumerate(jobs)
        )
    else:
        fit_results = [
            _fit_sim_model_worker(
                f"{scenario}_{mname}",
                spec,
                df_m,
                hm,
                SEED + seed_offset * 100 + idx + 1,
                DRAWS,
                TUNE,
                CHAINS,
                cores_each,
                force_refit,
            )
            for idx, (mname, spec, df_m, hm, _) in enumerate(jobs)
        ]

    # Reload fitted models, compute Adaptive PSIS-LOIO & posterior summaries
    diags: list[dict[str, Any]] = []
    loios: dict[str, dict[str, Any]] = {}
    posts: dict[str, dict[str, Any]] = {}
    idatas_map: dict[str, az.InferenceData] = {}

    for item, (mname, spec, df_m, hm, is_ax) in zip(fit_results, jobs):
        tag = item["tag"]
        dg = dict(item["diag"]["summary"])
        dg["scenario"] = scenario
        dg["short_model"] = mname
        diags.append(dg)

        model, _, y_col, slopes = build_cue_model(spec, df_m, noncentered_session=True)
        idata = az.from_netcdf(SIM_CACHE_DIR / f"sim_{tag}.nc")
        idatas_map[mname] = idata

        loios[mname] = compute_loio_vonmises(
            idata,
            model,
            df_m,
            y_col,
            tag,
            group_col="animal_id",
            session_col="session_id",
            slope_cols=slopes,
            n_nodes=7,
            method="adaptive",
            cache_path=SIM_CACHE_DIR / f"sim_loio_{tag}_{hm}.pkl",
            force=force_refit,
            n_jobs=n_jobs,
            backend=loio_backend,
            float32=loio_float32,
        )

        if not mname.endswith("_base"):
            posts[mname] = summarise_posteriors(idata, model, df_m, f"{scenario}:{mname}", axial=is_ax)

    # Paired Adaptive PSIS-LOIO comparisons tailored to each scenario
    def _pair(a: str, b: str, label: str) -> dict[str, Any]:
        d = loios[a]["elpd_i"] - loios[b]["elpd_i"]
        se = float(np.sqrt(len(d) * np.var(d, ddof=1)))
        return {
            "scenario": scenario,
            "comparison": label,
            "model_a": a,
            "model_b": b,
            "delta_elpd": float(d.sum()),
            "se_delta": se,
            "z_score": float(d.sum() / se) if se > 0 else np.nan,
            "n_anim_better": int(np.sum(d > 0)),
            "n_anim_total": int(len(d)),
            "max_k_a": float(np.max(loios[a]["pareto_k"])),
            "n_k_gt_07_a": int(loios[a]["needs_refit"].size),
        }

    pair_rows: list[dict[str, Any]] = []
    if scenario == "S1_null":
        pair_rows += [
            _pair("B_full", "B_base", "B_full - B_base (Retention cues vs null)"),
            _pair("A_simp", "A_base", "A_simp - A_base (World cues vs null)"),
            _pair("A_axial", "A_axial_base", "A_axial - A_axial_base (180-deg cues vs null)"),
        ]
    elif scenario in ("S2_menotaxis", "S3_world_compass"):
        pair_rows += [
            _pair("B_full", "B_base", "B_full - B_base (Retention cues vs null)"),
            _pair("A_simp", "A_base", "A_simp - A_base (World cues vs null)"),
            _pair("B_full", "A_simp", "B_full - A_simp (Retention vs World-Frame)"),
        ]
    elif scenario == "S4_bipolar_milkyway":
        pair_rows += [
            _pair("A_simp", "A_base", "A_simp - A_base (Unipolar world — blind to 180-deg)"),
            _pair("A_axial", "A_axial_base", "A_axial - A_axial_base (180-deg world axial)"),
            _pair("C_seq_axial", "C_seq_axial_base", "C_seq_axial - C_seq_axial_base (0/180-deg sequential)"),
        ]
    elif scenario == "S5_trial_order_warmup":
        pair_rows += [
            _pair("C_seq_axial", "C_seq_axial_base", "C_seq_axial - base (all trials, diluted)"),
            _pair("C_seq_order", "C_seq_axial", "C_seq_order - C_seq_axial (trial_order x MilkyWay)"),
            _pair("C_seq_postwarmup", "C_seq_postwarmup_base", f"C_seq_postwarmup - base (trials > {warmup_trials})"),
        ]

    # Parameter recovery rows (compare posterior kappa / M - None vs planted truth)
    rec_rows: list[dict[str, Any]] = []
    for mname, pres in posts.items():
        cond_df = pres["cond"].set_index("condition")
        cont_df = pres["contrasts"].set_index("contrast")
        for c in ("None", "S", "M", "LSM"):
            if c not in cond_df.index:
                continue
            r = cond_df.loc[c]
            # Exact planted truth in the target space of `mname`
            if scenario == "S1_null":
                k_true = 0.0
            elif scenario == "S2_menotaxis":
                k_true = truth["kappa_by_cond"][c] if mname.startswith("B") else 0.0
            elif scenario == "S3_world_compass":
                k_true = truth["kappa_by_cond"][c] if mname.startswith("A") else 0.0
            elif scenario == "S4_bipolar_milkyway":
                if mname == "A_simp":
                    k_true = 0.0
                elif mname == "A_axial":
                    k_true = truth["kappa_by_cond"][c]
                else:
                    k_true = theoretical_seq_axial_kappa(kappa_signal)[0] if COND_FACTORS[c][2] == 1 else 0.0
            elif scenario == "S5_trial_order_warmup":
                k_full_post = theoretical_seq_axial_kappa(kappa_signal)[0]
                if COND_FACTORS[c][2] == 0:
                    k_true = 0.0
                elif mname == "C_seq_postwarmup":
                    k_true = k_full_post
                else:
                    # Exact diluted resultant length across trials 2..T (warmup trials 2..W have R=0)
                    r2_post = theoretical_seq_axial_kappa(kappa_signal)[1]
                    n_seq_tot = max(trials_per_session - 1, 1)
                    n_seq_locked = max(trials_per_session - warmup_trials - 1, 0)
                    k_true = float(safe_inverse_A1(r2_post * n_seq_locked / n_seq_tot))
            else:
                k_true = np.nan

            in_hdi = bool(r["kappa_lo90"] <= k_true <= r["kappa_hi90"]) if np.isfinite(k_true) else False
            rec_rows.append(
                {
                    "scenario": scenario,
                    "model": mname,
                    "condition": c,
                    "kappa_true": k_true,
                    "kappa_post_mean": float(r["kappa_mean"]),
                    "kappa_lo90": float(r["kappa_lo90"]),
                    "kappa_hi90": float(r["kappa_hi90"]),
                    "in_90hdi": in_hdi,
                    "dkappa_M_vs_None": float(cont_df.loc["M - None", "dkappa"]) if "M - None" in cont_df.index else np.nan,
                    "p_M_gt_None": float(cont_df.loc["M - None", "p_dk_gt0"]) if "M - None" in cont_df.index else np.nan,
                }
            )

    # Extra slope diagnostic for S5 C_seq_order (trial_order_z:milkyway)
    order_slope_info = None
    if scenario == "S5_trial_order_warmup" and "C_seq_order" in idatas_map:
        post_o = idatas_map["C_seq_order"].posterior
        if "kappa_trial_order_z:milkyway" in post_o.data_vars:
            slp = post_o["kappa_trial_order_z:milkyway"].values.reshape(-1)
            order_slope_info = {
                "mean": float(np.mean(slp)),
                "lo90": float(np.quantile(slp, 0.05)),
                "hi90": float(np.quantile(slp, 0.95)),
                "p_gt0": float(np.mean(slp > 0)),
            }
            print(
                f"  C_seq_order interaction (trial_order_z:milkyway): "
                f"{order_slope_info['mean']:+.3f} [{order_slope_info['lo90']:+.3f}, {order_slope_info['hi90']:+.3f}], "
                f"P(>0) = {order_slope_info['p_gt0']:.4f}"
            )

    return {
        "scenario": scenario,
        "df_sim": df_sim,
        "truth": truth,
        "diags": diags,
        "pairs": pair_rows,
        "recovery": rec_rows,
        "posts": posts,
        "order_slope": order_slope_info,
    }


# ── Visualization of Scenario Results ─────────────────────────────────────────

def plot_scenario_summary_figures(results: dict[str, dict[str, Any]]) -> None:
    """Create Figures 02, 03, and 04 illustrating model selection, recovery, and bipolar/warmup behavior."""
    pair_df = pd.concat([pd.DataFrame(r["pairs"]) for r in results.values() if r["pairs"]], ignore_index=True)
    rec_df = pd.concat([pd.DataFrame(r["recovery"]) for r in results.values() if r["recovery"]], ignore_index=True)

    # ── Figure 02: Adaptive PSIS-LOIO Model Selection Across Scenarios ────────
    fig, ax = plt.subplots(figsize=(10.2, max(4.2, 0.42 * len(pair_df) + 1.4)))
    ax.axvline(0.0, color=RULE, ls="--", lw=0.9)
    y = np.arange(len(pair_df))[::-1]
    scen_colors = {
        "S1_null": GREY,
        "S2_menotaxis": BLUE,
        "S3_world_compass": "#1b9e77",
        "S4_bipolar_milkyway": "#7570b3",
        "S5_trial_order_warmup": AMBER,
    }
    labels = []
    for i, r in pair_df.iterrows():
        col = scen_colors.get(r["scenario"], INK)
        ax.errorbar(
            r["delta_elpd"], y[i],
            xerr=1.645 * r["se_delta"] if np.isfinite(r["se_delta"]) else 0.0,
            fmt="o", color=col, capsize=3, lw=1.6, ms=6,
        )
        txt = f"Δ={r['delta_elpd']:+.1f} ± {r['se_delta']:.1f} ({int(r['n_anim_better'])}/{int(r['n_anim_total'])} moths)"
        x_off = r["delta_elpd"] + (1.645 * r["se_delta"] if np.isfinite(r["se_delta"]) else 0.0)
        ax.text(x_off + 2.0, y[i], txt, va="center", ha="left", fontsize=7.5, color=INK)
        labels.append(f"[{r['scenario']}] {r['comparison']}")
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=8.0)
    ax.set_xlabel("Adaptive PSIS-LOIO ΔELPD (± 1.645 SE; positive favors first model)")
    ax.set_title("Model selection behavior under known generative truths (Adaptive PSIS-LOIO)", fontweight="bold", loc="left")
    ax.margins(x=0.32)
    fig.tight_layout()
    save_fig(fig, PLOT_DIR, "02_sim_model_selection_matrix")

    # ── Figure 03: Parameter Recovery (Planted Truth vs. Posterior 90% HDI) ───
    scen_present = [s for s in ALL_SCENARIOS if s in results]
    n_sc = len(scen_present)
    ncols = min(3, n_sc)
    nrows = int(np.ceil(n_sc / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(4.4 * ncols, 3.8 * nrows), squeeze=False)
    for idx, sc in enumerate(scen_present):
        ax = axes[idx // ncols, idx % ncols]
        sub = rec_df[rec_df["scenario"] == sc].copy()
        models_u = list(dict.fromkeys(sub["model"].tolist()))
        conds_u = ["None", "S", "M", "LSM"]
        x_base = np.arange(len(conds_u))
        offsets = np.linspace(-0.22, 0.22, max(len(models_u), 1)) if len(models_u) > 1 else [0.0]
        m_cols = [BLUE, "#1b9e77", "#7570b3", AMBER, "#d95f02"]
        for mi, mnm in enumerate(models_u):
            sm = sub[sub["model"] == mnm].set_index("condition").reindex(conds_u).reset_index()
            col = m_cols[mi % len(m_cols)]
            ax.errorbar(
                x_base + offsets[mi], sm["kappa_post_mean"],
                yerr=[
                    np.maximum(0.0, sm["kappa_post_mean"] - sm["kappa_lo90"]),
                    np.maximum(0.0, sm["kappa_hi90"] - sm["kappa_post_mean"]),
                ],
                fmt="o", color=col, capsize=2.5, lw=1.3, ms=4.8, label=mnm,
            )
            ax.scatter(
                x_base + offsets[mi], sm["kappa_true"],
                marker="_", s=110, lw=2.2, color=INK, zorder=6,
                label="True κ" if mi == 0 else None,
            )
        ax.set_xticks(x_base)
        ax.set_xticklabels(conds_u)
        ax.set_ylim(-0.05, None)
        ax.set_ylabel("Concentration κ (90% HDI)")
        ax.set_title(sc, fontweight="bold", loc="left")
        ax.legend(loc="upper left", fontsize=7.0)
    for j in range(n_sc, nrows * ncols):
        axes[j // ncols, j % ncols].axis("off")
    fig.suptitle(
        "Parameter recovery: planted true κ (black bars) vs. posterior mean & 90% HDI",
        fontweight="bold", fontsize=11, y=0.99,
    )
    fig.tight_layout()
    save_fig(fig, PLOT_DIR, "03_sim_parameter_recovery")

    # ── Figure 04: Deep-Dive into Bipolar 180-deg Milky Way & Trial-Order Warm-Up ──
    has_s4 = "S4_bipolar_milkyway" in results
    has_s5 = "S5_trial_order_warmup" in results
    if has_s4 or has_s5:
        fig = plt.figure(figsize=(11.6, 5.2))
        gs = gridspec.GridSpec(1, 3, figure=fig, wspace=0.32)
        grid_t = np.linspace(-np.pi, np.pi, 361)

        if has_s4:
            df4 = results["S4_bipolar_milkyway"]["df_sim"]
            # Pick one simulated moth under M=1 to show raw bipolar vs doubled-angle
            m1_one = df4[(df4["milkyway"] == 1) & (df4["animal_id"] == df4["animal_id"].cat.categories[0])]
            ax0 = ring_axes(fig, gs[0, 0], labels=("0° N", "90° E", "180° S", "−90° W"))
            ring_curve(ax0, grid_t, von_mises_kde(m1_one["y_world"].to_numpy(), grid_t, kappa=6.0), "#7570b3", alpha=0.28)
            ax0.scatter(m1_one["y_world"].to_numpy(), np.full(len(m1_one), 1.03), s=10, color=INK, alpha=0.65, zorder=4)
            r1 = resultant(m1_one["y_world"].to_numpy())
            r2 = resultant(m1_one["y_axial"].to_numpy())
            ax0.set_title(
                f"A. Single moth under 180° Milky Way\n(Unipolar R={r1:.2f} vs Axial R₂={r2:.2f})",
                fontweight="bold", fontsize=8.8, pad=10,
            )

            # Sequential heading change (0 deg & 180 deg peaks!) across all moths when M=1 vs M=0
            ax1 = ring_axes(fig, gs[0, 1], labels=("0° same", "+90°", "180° flip", "−90°"))
            seq_m1 = df4[(df4["milkyway"] == 1) & np.isfinite(df4["y_seq"])]["y_seq"].to_numpy()
            seq_m0 = df4[(df4["milkyway"] == 0) & np.isfinite(df4["y_seq"])]["y_seq"].to_numpy()
            ring_curve(ax1, grid_t, von_mises_kde(seq_m0, grid_t, kappa=5.0), GREY, alpha=0.18, lw=1.2)
            ring_curve(ax1, grid_t, von_mises_kde(seq_m1, grid_t, kappa=5.0), BLUE, alpha=0.28, lw=1.8)
            p_flip = 100.0 * float(np.mean(np.abs(180.0 - np.abs(np.rad2deg(seq_m1))) <= BIPOLAR_TOL_DEG))
            p_same = 100.0 * float(np.mean(np.abs(np.rad2deg(seq_m1)) <= BIPOLAR_TOL_DEG))
            ax1.set_title(
                f"B. S4 sequential Δheading (M=1 blue vs M=0 grey)\n(Same±30°={p_same:.0f}%, 180° flip±30°={p_flip:.0f}%)",
                fontweight="bold", fontsize=8.8, pad=10,
            )

        if has_s5:
            df5 = results["S5_trial_order_warmup"]["df_sim"]
            w_tr = results["S5_trial_order_warmup"]["truth"]["warmup_trials"]
            ax2 = fig.add_subplot(gs[0, 2])
            for m_val, col, lbl in [(1, "#7570b3", "Milky Way ON (M=1)"), (0, GREY, "Milky Way OFF (M=0)")]:
                sub = df5[(df5["milkyway"] == m_val) & np.isfinite(df5["y_seq_axial"])]
                grp = sub.groupby("session_trial_order")["y_seq_axial"].apply(lambda s: float(np.mean(np.cos(s.to_numpy()))))
                ax2.plot(grp.index.to_numpy(), grp.values, "-o", color=col, lw=1.6, ms=4.5, label=lbl)
            ax2.axvline(w_tr + 0.5, color=AMBER, ls="--", lw=1.2, label=f"Decision locked (after trial {w_tr})")
            ax2.axhline(0.0, color=RULE, ls=":", lw=0.8)
            ax2.set_xlabel("Session trial order")
            ax2.set_ylabel("Mean cos(2·Δheading_seq) [0°/180° match]")
            slp_info = results["S5_trial_order_warmup"].get("order_slope")
            stitle = "C. S5 trial-order warm-up & convergence"
            if slp_info is not None:
                stitle += f"\n(C_seq_order slope={slp_info['mean']:+.2f}, P[>0]={slp_info['p_gt0']:.3f})"
            ax2.set_title(stitle, fontweight="bold", loc="left", fontsize=8.8)
            ax2.legend(loc="upper left", fontsize=7.2)

        fig.suptitle(
            "Simulated Milky Way behavior: 180° bipolar symmetry & trial-order decision warm-up",
            fontweight="bold", fontsize=10.8, y=1.01,
        )
        save_fig(fig, PLOT_DIR, "04_sim_bipolar_and_warmup_deepdive")


# ── CLI Entry Point ───────────────────────────────────────────────────────────

def main() -> None:
    parser = argparse.ArgumentParser(
        description="Posterior forward simulation & known-truth recovery suite for VR unwrap models."
    )
    parser.add_argument(
        "--mode",
        type=str,
        choices=["all", "posterior", "scenarios"],
        default="all",
        help="Run forward posterior simulations, known-truth scenarios, or both (default: all).",
    )
    parser.add_argument(
        "--scenarios",
        type=str,
        default=",".join(ALL_SCENARIOS),
        help=f"Comma-separated scenarios to run from: {', '.join(ALL_SCENARIOS)}.",
    )
    parser.add_argument("--n-animals", type=int, default=12, help="Simulated moths per scenario (default: 12).")
    parser.add_argument("--trials-per-session", type=int, default=15, help="Trials per condition session (default: 15).")
    parser.add_argument("--kappa-signal", type=float, default=1.5, help="Planted cue concentration kappa (default: 1.5).")
    parser.add_argument("--flip180-prob", type=float, default=0.50, help="180-deg flip probability in S4/S5 (default: 0.50).")
    parser.add_argument("--warmup-trials", type=int, default=4, help="Random warm-up trials in S5 before lock-in (default: 4).")
    parser.add_argument("--n-posterior-reps", type=int, default=200, help="New-moth cohorts in posterior forward sim (default: 200).")
    parser.add_argument("--cores", type=int, default=15, help="Max CPU cores (up to 15).")
    parser.add_argument("--loio-backend", type=str, choices=["auto", "jax", "numpy"], default="auto")
    parser.add_argument("--loio-float32", action="store_true")
    parser.add_argument("--force-refit", action="store_true", help="Ignore cached simulation fits.")
    args = parser.parse_args()

    apply_unwrap_style()
    PLOT_DIR.mkdir(parents=True, exist_ok=True)
    TABLE_DIR.mkdir(parents=True, exist_ok=True)
    SIM_CACHE_DIR.mkdir(parents=True, exist_ok=True)

    record_environment(TABLE_DIR, SEED)

    if args.mode in ("all", "posterior"):
        if INPUT_CSV.exists():
            raw_trials = pd.read_csv(INPUT_CSV, low_memory=False)
            run_posterior_forward_simulations(raw_trials, n_rep=args.n_posterior_reps)
        else:
            print(f"Skipping posterior forward sim: {INPUT_CSV} not found.")

    if args.mode in ("all", "scenarios"):
        selected = [s.strip() for s in args.scenarios.split(",") if s.strip()]
        for s in selected:
            if s not in ALL_SCENARIOS:
                raise ValueError(f"Unknown scenario {s!r}; expected one of {ALL_SCENARIOS}")

        results: dict[str, dict[str, Any]] = {}
        for idx, sc in enumerate(selected):
            results[sc] = run_scenario(
                sc,
                n_animals=args.n_animals,
                trials_per_session=args.trials_per_session,
                kappa_signal=args.kappa_signal,
                flip180_prob=args.flip180_prob,
                warmup_trials=args.warmup_trials,
                n_jobs=args.cores,
                loio_backend=args.loio_backend,
                loio_float32=args.loio_float32,
                force_refit=args.force_refit,
                seed_offset=idx + 1,
            )

        diag_df = pd.concat([pd.DataFrame(r["diags"]) for r in results.values()], ignore_index=True)
        pair_df = pd.concat([pd.DataFrame(r["pairs"]) for r in results.values()], ignore_index=True)
        rec_df = pd.concat([pd.DataFrame(r["recovery"]) for r in results.values()], ignore_index=True)

        diag_df.to_csv(TABLE_DIR / "02_sim_diagnostics.csv", index=False)
        pair_df.to_csv(TABLE_DIR / "03_sim_loio_comparison.csv", index=False)
        rec_df.to_csv(TABLE_DIR / "04_sim_parameter_recovery.csv", index=False)

        print("\n" + "=" * 78)
        print("SIMULATION DIAGNOSTICS SUMMARY:")
        print(
            diag_df[["scenario", "short_model", "divergences", "worst_rhat", "min_ess_bulk", "gate_pass"]].to_string(
                index=False
            )
        )
        print("\nADAPTIVE PSIS-LOIO MODEL SELECTION ACROSS SCENARIOS:")
        print(
            pair_df[["scenario", "comparison", "delta_elpd", "se_delta", "z_score", "n_anim_better", "n_anim_total", "n_k_gt_07_a"]].to_string(
                index=False
            )
        )
        print("\nPARAMETER RECOVERY (TRUE vs POSTERIOR 90% HDI):")
        print(
            rec_df[["scenario", "model", "condition", "kappa_true", "kappa_post_mean", "kappa_lo90", "kappa_hi90", "in_90hdi"]].to_string(
                index=False
            )
        )

        plot_scenario_summary_figures(results)

    print(f"\nSimulation suite complete. Figures in {PLOT_DIR} | Tables in {TABLE_DIR}")


if __name__ == "__main__":
    main()
