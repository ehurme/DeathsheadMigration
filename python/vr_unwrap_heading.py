"""Bayesian circular (von Mises) regression of Death's-head hawkmoth
(Acherontia atropos) visual cue orientation in the MATREX closed-loop VR arena.

Python implementation using the latest `jgraving/unwrap` framework
(Bambi >= 0.22 + PyMC >= 6.3 + nutpie + PR #227/#234 adaptive-quadrature
PSIS-LOIO with concentration random slopes + PR #239 optional JAX LOIO backend
+ PR #245 chunked `graph_log_likelihood`).

Hierarchical circular model suites of the 2 x 2 x 2 (Landscape x Stars x
Milky Way) within-animal factorial design:
  * Model B (Heading Retention / Initial-vs-Final Menotaxis):
      y_ret = wrap(mean_hdg_b5 - start_heading_deg) in [-pi, pi),
      0 = held starting heading, positive = clockwise turn.
  * Model A (World-Frame Compass Heading, Unipolar):
      y_world = wrap(mean_hdg_b5) in [-pi, pi),
      0 = geographic North (+Z), increasing clockwise.
  * Model A_axial (World-Frame Bipolar / 180-deg Axial Orientation):
      y_axial = wrap(2 * y_world) in [-pi, pi); halves back to axis in [0, 180).
      Captures symmetrical Milky Way alignment where theta and theta + 180 deg
      are equivalent.
  * Model C_seq_axial (Sequential Trial-to-Trial Unipolar + 180-deg Bipolar
      Bearing Maintenance):
      y_seq = wrap(y_world_t - y_world_{t-1}), y_seq_axial = wrap(2 * y_seq).
      0 rad in doubled space = flew either the SAME bearing (0 deg) or 180 deg
      OPPOSITE to the previous trial's bearing. Also tests trial-order x Milky Way
      convergence (`C_seq_order`).

Supports user-supplied QC subsetting via CLI flags or an external CSV:
  --dates, --animals, --sessions, --trials, --min-session-trial,
  --max-session-trial, --include-csv, --source-dir, --milkyway-dir-only,
  --no-auto-qc, --cores (up to 15).

Usage (from repository root DeathsheadMigration/):
  .venv/Scripts/python.exe -u python/vr_unwrap_heading.py --cores 15
  .venv/Scripts/python.exe -u python/vr_unwrap_heading.py --milkyway-dir-only --cores 15
  .venv/Scripts/python.exe -u python/vr_unwrap_heading.py --dates 2026-11-25,2026-11-26 --min-session-trial 3
  .venv/Scripts/python.exe -u python/vr_unwrap_heading.py --include-csv my_qc_selection.csv --no-auto-qc
"""

from __future__ import annotations

import argparse
import os
import re
import sys
from pathlib import Path
from typing import Any

import arviz as az
import bambi as bmb
import matplotlib.gridspec as gridspec
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import xarray as xr
from scipy.stats import chi2_contingency

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from vr_unwrap_common import (  # noqa: E402
    AMBER,
    BAMBI_LINKS,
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
    CircularUniformPrior,
    add_selection_cli_args,
    apply_selection_filter,
    apply_unwrap_style,
    check_gates,
    circ_mean_rad,
    compare_loio_dict,
    compare_trial_loo,
    compute_circular_residual_autocorrelation,
    compute_loio_vonmises,
    compute_trial_loo,
    dataframe_hash,
    deg2rad_wrap,
    fit_or_load_bambi,
    interval_row,
    inverse_softplus,
    rad2deg_180,
    record_environment,
    resolve_raw_vr_dir,
    resultant,
    ring_axes,
    ring_curve,
    safe_inverse_A1,
    save_fig,
    softplus,
    verify_raw_angle_convention,
    von_mises_kde,
    wrap_pi,
)

# ── 0. Configuration ──────────────────────────────────────────────────────────

INPUT_CSV = Path("cache/vr_trials_summary.csv")
CACHE_DIR = Path("cache")
PLOT_DIR = CACHE_DIR / "vr_plots" / "unwrap_py"
TABLE_DIR = PLOT_DIR / "tables"

SEED = 20261205
CHAINS = 4
CORES_MCMC = 4
DRAWS = 2500
TUNE = 1500
TARGET_ACCEPT = 0.92
N_PRIOR_SIM = 400
N_PPC_DRAWS = 400

MIN_PROP_FLYING = 0.90
MAX_FLIGHT_STOPS = 2
MIN_DURATION_SEC = 20.0

CUE_REGEX = re.compile(r"^choice_([L_])([S_])([M_])\.json$")
PILOT_DIR = "20261125_115743"
BIPOLAR_TOL_DEG = 30.0


# ── 1. Data Preparation, Sequential/Bipolar Derivation & Design Audit ─────────

def prepare_vr_cue_data(
    raw_df: pd.DataFrame,
    hdg_col: str = "mean_hdg_b5",
    min_fly: float = MIN_PROP_FLYING,
    max_stops: int = MAX_FLIGHT_STOPS,
    min_dur: float = MIN_DURATION_SEC,
    apply_qc: bool = True,
    drop_na_angles: bool | None = None,
    selection_kwargs: dict[str, Any] | None = None,
) -> tuple[pd.DataFrame, str]:
    """Derive 2x2x2 cue factors, angles, sequential/bipolar transitions, and QC flags."""
    if drop_na_angles is None:
        drop_na_angles = apply_qc

    d = raw_df.copy()
    d["cfg_base"] = d["config_file"].astype(str).map(lambda s: Path(s).name)
    m = d["cfg_base"].str.extract(CUE_REGEX)
    keep = m[0].notna() & (d["source_folder"].astype(str) != PILOT_DIR)
    if "planned_s" in d.columns:
        keep = keep & (pd.to_numeric(d["planned_s"], errors="coerce") == 60)
    d = d.loc[keep].copy()
    m = m.loc[keep]

    d["landscape"] = (m[0] == "L").astype(int)
    d["stars"] = (m[1] == "S").astype(int)
    d["milkyway"] = (m[2] == "M").astype(int)

    cond_map = {
        (0, 0, 0): "None",
        (1, 0, 0): "L",
        (0, 1, 0): "S",
        (0, 0, 1): "M",
        (1, 1, 0): "LS",
        (1, 0, 1): "LM",
        (0, 1, 1): "SM",
        (1, 1, 1): "LSM",
    }
    d["condition"] = pd.Categorical(
        [cond_map[k] for k in zip(d["landscape"], d["stars"], d["milkyway"])],
        categories=COND_LEVELS,
        ordered=True,
    )

    # Effect-coded cues (-0.5/+0.5) on mu anchor Intercept at grand mean
    d["L_c"] = d["landscape"] - 0.5
    d["S_c"] = d["stars"] - 0.5
    d["M_c"] = d["milkyway"] - 0.5
    d["any_cue"] = ((d["landscape"] == 1) | (d["stars"] == 1) | (d["milkyway"] == 1)).astype(int)
    d["vr_c"] = np.where(d["vr"].astype(str) == "VR2", 0.5, -0.5)

    # Angles in radians in [-pi, pi): 0 = North (+Z), clockwise
    d["y_world"] = deg2rad_wrap(d[hdg_col].to_numpy(dtype=float))
    d["y_axial"] = wrap_pi(2.0 * d["y_world"].to_numpy(dtype=float))
    d["start_rad"] = deg2rad_wrap(d["start_heading_deg"].to_numpy(dtype=float))
    d["y_ret"] = wrap_pi(d["y_world"].to_numpy(dtype=float) - d["start_rad"].to_numpy(dtype=float))
    if "early_bearing" in d.columns and "late_bearing" in d.columns:
        early_r = deg2rad_wrap(pd.to_numeric(d["early_bearing"], errors="coerce").to_numpy(dtype=float))
        late_r = deg2rad_wrap(pd.to_numeric(d["late_bearing"], errors="coerce").to_numpy(dtype=float))
        d["y_turn"] = wrap_pi(late_r - early_r)
        d["y_turn_axial"] = wrap_pi(2.0 * d["y_turn"].to_numpy(dtype=float))

    d["pass_qc"] = (
        d["prop_flying"].notna()
        & (d["prop_flying"] >= min_fly)
        & d["n_flight_stops"].notna()
        & (d["n_flight_stops"] <= max_stops)
        & d["duration_sec"].notna()
        & (d["duration_sec"] >= min_dur)
    )
    d["is_placeholder_id"] = d["animal_id"].astype(str).str.contains(":VR", regex=False)

    # Apply user-supplied selection filter (dates, animals, sessions, trials, include_csv, source_dir)
    d, filter_tag = apply_selection_filter(d, **(selection_kwargs or {}))

    if apply_qc:
        d = d.loc[d["pass_qc"]].copy()
    elif "late_ok" in d.columns:
        # Reconciled bilateral-screen dataset: require valid second-half flight eligibility
        d = d.loc[d["late_ok"].astype(bool)].copy()
    if drop_na_angles:
        d = d.loc[np.isfinite(d["y_world"]) & np.isfinite(d["start_rad"])].copy()

    # Sort chronologically within session to compute sequential & 180-deg bipolar flight shifts
    d = d.sort_values(["animal_id", "session_id", "session_trial_order"], kind="stable").reset_index(drop=True)
    d["prev_y_world"] = d.groupby("session_id", observed=True)["y_world"].shift(1)
    d["prev_condition"] = d.groupby("session_id", observed=True)["condition"].shift(1)
    d["prev_trial_gap"] = d["session_trial_order"] - d.groupby("session_id", observed=True)["session_trial_order"].shift(1)

    # Sequential heading change from previous valid trial in same session:
    #   y_seq ~ 0 deg   -> maintained same bearing (unipolar)
    #   y_seq ~ +-180   -> flipped 180 deg opposite (bipolar, e.g. symmetrical Milky Way)
    #   y_seq_axial = wrap(2 * y_seq) -> 0 rad for BOTH 0 deg and 180 deg!
    d["y_seq"] = wrap_pi(d["y_world"].to_numpy(float) - d["prev_y_world"].to_numpy(float))
    d["y_seq_deg"] = np.rad2deg(d["y_seq"])
    d["y_seq_axial"] = wrap_pi(2.0 * d["y_seq"].to_numpy(float))
    abs_seq = np.abs(d["y_seq_deg"].to_numpy(float))
    d["is_same_bearing_30"] = np.isfinite(abs_seq) & (abs_seq <= BIPOLAR_TOL_DEG)
    d["is_bipolar_flip_180_30"] = np.isfinite(abs_seq) & (np.abs(180.0 - abs_seq) <= BIPOLAR_TOL_DEG)
    d["is_axial_match_30"] = d["is_same_bearing_30"] | d["is_bipolar_flip_180_30"]

    d["animal_id"] = pd.Categorical(d["animal_id"].astype(str))
    d["session_id"] = pd.Categorical(d["session_id"].astype(str))
    sto = d["session_trial_order"].to_numpy(dtype=float)
    if len(sto) > 0 and np.any(np.isfinite(sto)):
        mean_sto = float(np.nanmean(sto))
        std_sto = float(np.nanstd(sto, ddof=1)) if np.sum(np.isfinite(sto)) > 1 else 1.0
        d["trial_order_z"] = (sto - mean_sto) / (std_sto if std_sto > 0 else 1.0)
    else:
        d["trial_order_z"] = np.zeros(len(sto), dtype=float)
    return d, filter_tag


def build_design_and_bipolar_tables(cue_all: pd.DataFrame, df_qc: pd.DataFrame) -> dict[str, Any]:
    rows = []
    bipolar_rows = []
    for cond in COND_LEVELS:
        sub_all = cue_all[cue_all["condition"] == cond]
        sub_qc = df_qc[df_qc["condition"] == cond]
        sub_seq = sub_qc[np.isfinite(sub_qc["y_seq"])]
        anim_r1 = [
            resultant(g["y_world"].to_numpy())
            for _, g in sub_qc.groupby("animal_id", observed=True)
            if len(g) >= 3
        ]
        anim_r2 = [
            resultant(2.0 * g["y_world"].to_numpy())
            for _, g in sub_qc.groupby("animal_id", observed=True)
            if len(g) >= 3
        ]
        rows.append(
            {
                "condition": cond,
                "landscape": int(sub_all["landscape"].iloc[0]) if len(sub_all) else 0,
                "stars": int(sub_all["stars"].iloc[0]) if len(sub_all) else 0,
                "milkyway": int(sub_all["milkyway"].iloc[0]) if len(sub_all) else 0,
                "n_pre_qc": int(len(sub_all)),
                "n_qc90": int(len(sub_qc)),
                "pct_qc90": round(100.0 * len(sub_qc) / max(len(sub_all), 1), 1),
                "n_anim_all": int(sub_all["animal_id"].nunique()),
                "n_anim_qc": int(sub_qc["animal_id"].nunique()),
                "R_start": round(resultant(sub_qc["start_rad"].to_numpy()), 3),
                "R_world": round(resultant(sub_qc["y_world"].to_numpy()), 3),
                "R2_world_axial": round(resultant(2.0 * sub_qc["y_world"].to_numpy()), 3),
                "R_ret": round(resultant(sub_qc["y_ret"].to_numpy()), 3),
                "med_R_rot5": round(float(np.nanmedian(sub_qc["R_rot_b5"])), 3) if len(sub_qc) else np.nan,
            }
        )
        bipolar_rows.append(
            {
                "condition": cond,
                "milkyway": int(sub_qc["milkyway"].iloc[0]) if len(sub_qc) else 0,
                "n_qc": int(len(sub_qc)),
                "n_seq": int(len(sub_seq)),
                "mean_cos_ret_initial": round(float(np.mean(np.cos(sub_qc["y_ret"]))), 3) if len(sub_qc) else np.nan,
                "mean_R1_within_anim": round(float(np.mean(anim_r1)), 3) if anim_r1 else np.nan,
                "mean_R2_axial_within_anim": round(float(np.mean(anim_r2)), 3) if anim_r2 else np.nan,
                "seq_E_cos_unipolar": round(float(np.mean(np.cos(sub_seq["y_seq"]))), 3) if len(sub_seq) else np.nan,
                "seq_E_cos_bipolar2x": round(float(np.mean(np.cos(sub_seq["y_seq_axial"]))), 3) if len(sub_seq) else np.nan,
                "pct_same_bearing_30deg": round(100.0 * float(sub_seq["is_same_bearing_30"].mean()), 1) if len(sub_seq) else np.nan,
                "pct_bipolar_flip180_30deg": round(100.0 * float(sub_seq["is_bipolar_flip_180_30"].mean()), 1) if len(sub_seq) else np.nan,
                "pct_total_axial_match_30deg": round(100.0 * float(sub_seq["is_axial_match_30"].mean()), 1) if len(sub_seq) else np.nan,
            }
        )

    cond_tbl = pd.DataFrame(rows)
    bipolar_tbl = pd.DataFrame(bipolar_rows)

    anim_pre = pd.crosstab(cue_all["animal_id"], cue_all["condition"]).reindex(
        columns=COND_LEVELS, fill_value=0
    )
    anim_pre["total_pre_qc"] = anim_pre.sum(axis=1)
    anim_qc = pd.crosstab(df_qc["animal_id"], df_qc["condition"]).reindex(
        columns=COND_LEVELS, fill_value=0
    )
    anim_qc["total_qc90"] = anim_qc.sum(axis=1)

    # Trial-order convergence table (binned 1, 2, 3, 4, 5, 6-8, 9+)
    df_ord = df_qc.copy()
    df_ord["order_bin"] = pd.cut(
        df_ord["session_trial_order"],
        bins=[0, 1, 2, 3, 4, 5, 8, 1000],
        labels=["1", "2", "3", "4", "5", "6-8", "9+"],
    )
    ord_rows = []
    for mw in (0, 1):
        for ob in ["1", "2", "3", "4", "5", "6-8", "9+"]:
            sub = df_ord[(df_ord["milkyway"] == mw) & (df_ord["order_bin"] == ob)]
            sub_s = sub[np.isfinite(sub["y_seq"])]
            ord_rows.append(
                {
                    "milkyway": mw,
                    "order_bin": ob,
                    "n_trials": int(len(sub)),
                    "n_seq": int(len(sub_s)),
                    "mean_R_rot5": float(sub["R_rot_b5"].mean()) if len(sub) else np.nan,
                    "mean_cos_ret": float(np.mean(np.cos(sub["y_ret"]))) if len(sub) else np.nan,
                    "seq_cos_unipolar": float(np.mean(np.cos(sub_s["y_seq"]))) if len(sub_s) else np.nan,
                    "seq_cos_bipolar2x": float(np.mean(np.cos(sub_s["y_seq_axial"]))) if len(sub_s) else np.nan,
                    "pct_same_30": 100.0 * float(sub_s["is_same_bearing_30"].mean()) if len(sub_s) else np.nan,
                    "pct_flip180_30": 100.0 * float(sub_s["is_bipolar_flip_180_30"].mean()) if len(sub_s) else np.nan,
                }
            )
    ord_tbl = pd.DataFrame(ord_rows)

    # Export trial-level sequential & bipolar flip log for easy external visual inspection
    seq_cols = [
        c
        for c in [
            "experiment_date",
            "source_folder",
            "session_id",
            "animal_id",
            "vr",
            "current_trial",
            "session_trial_order",
            "condition",
            "landscape",
            "stars",
            "milkyway",
            "start_heading_deg",
            "mean_hdg_b5",
            "R_rot_b5",
            "prev_condition",
            "y_seq_deg",
            "is_same_bearing_30",
            "is_bipolar_flip_180_30",
            "is_axial_match_30",
        ]
        if c in df_qc.columns
    ]
    df_qc.loc[np.isfinite(df_qc["y_seq"]), seq_cols].to_csv(
        TABLE_DIR / "04b_bipolar_sequential_flights.csv", index=False
    )

    cond_tbl.to_csv(TABLE_DIR / "01_condition_design_qc.csv", index=False)
    anim_pre.reset_index().to_csv(TABLE_DIR / "01_animal_x_condition_pre_qc.csv", index=False)
    anim_qc.reset_index().to_csv(TABLE_DIR / "01_animal_x_condition_qc90.csv", index=False)
    bipolar_tbl.to_csv(TABLE_DIR / "04a_initial_vs_final_and_bipolar.csv", index=False)
    ord_tbl.to_csv(TABLE_DIR / "04c_trial_order_convergence.csv", index=False)

    ct = pd.crosstab(cue_all["condition"], cue_all["pass_qc"])
    chi2, pval = (chi2_contingency(ct)[:2] if ct.shape[1] == 2 else (np.nan, np.nan))
    n_sess_per_anim = df_qc.groupby("animal_id", observed=True)["session_id"].nunique()
    print(
        f"Design audit: {len(cue_all)} pre-QC -> {len(df_qc)} QC90 trials "
        f"({df_qc['animal_id'].nunique()} animals, {df_qc['session_id'].nunique()} sessions; "
        f"animals with >1 session: {int((n_sess_per_anim > 1).sum())}); "
        f"QC pass chi2={chi2:.2f} (p={pval:.3f})"
    )
    print("\nInitial-vs-Final & Bipolar (0 deg / 180 deg) Summary by Condition:")
    print(bipolar_tbl.to_string(index=False))
    return {
        "cond": cond_tbl,
        "bipolar": bipolar_tbl,
        "order": ord_tbl,
        "anim_pre": anim_pre,
        "anim_qc": anim_qc,
    }


# ── 2. Phase 1 Raw Circular, Initial-vs-Final, Bipolar & Trial-Order Plots ────

def plot_raw_data_figures(df_qc: pd.DataFrame, design: dict[str, Any]) -> None:
    rng = np.random.default_rng(SEED)
    theta_grid = np.linspace(-np.pi, np.pi, 361)

    # Fig 1: Raw settled headings per condition (ring plots)
    fig = plt.figure(figsize=(10.5, 5.6))
    gs = gridspec.GridSpec(2, 4, figure=fig, wspace=0.28, hspace=0.35)
    for idx, cond in enumerate(COND_LEVELS):
        sub = df_qc[df_qc["condition"] == cond]
        if len(sub) == 0:
            continue
        y_w = sub["y_world"].to_numpy()
        y_r = sub["y_ret"].to_numpy()
        ax = ring_axes(fig, gs[idx // 4, idx % 4])
        dens = von_mises_kde(y_w, theta_grid, kappa=6.0)
        ring_curve(ax, theta_grid, dens, COND_COLS[cond])
        r_dot = RIM_RING + rng.uniform(-0.08, 0.08, size=len(y_w))
        ax.scatter(y_w, r_dot, s=8, color=DATA, alpha=0.22, lw=0, zorder=4)

        anim_means, r1_inds = [], []
        for _, grp in sub.groupby("animal_id", observed=True):
            if len(grp) >= 3:
                anim_means.append(circ_mean_rad(grp["y_world"].to_numpy()))
                r1_inds.append(resultant(grp["y_world"].to_numpy()))
        if anim_means:
            ax.scatter(
                anim_means, np.full(len(anim_means), 2.22), s=22,
                color=COND_COLS[cond], edgecolor="white", lw=0.5, zorder=6, clip_on=False,
            )
        lbl = (
            f"n={len(sub)} ({len(anim_means)} anim)\n"
            f"R1={resultant(y_w):.2f} | R1_ind={np.mean(r1_inds) if r1_inds else np.nan:.2f}\n"
            f"R2={resultant(2*y_w):.2f} | R_ret={resultant(y_r):.2f}"
        )
        ax.text(0.0, 0.0, lbl, ha="center", va="center", fontsize=6.8, color=INK)
        ax.set_title(cond, fontweight="bold", pad=10, fontsize=9.5)
    fig.suptitle(
        "Raw settled headings by cue condition (QC trials, 5 s burn-in)",
        fontweight="bold", fontsize=11, y=0.99,
    )
    save_fig(fig, PLOT_DIR, "01_raw_headings_by_condition")

    # Fig 2: Raw settled headings per animal
    anim_order = df_qc["animal_id"].value_counts().index.astype(str).tolist()
    ncols = 5
    nrows = max(1, int(np.ceil(len(anim_order) / ncols)))
    fig = plt.figure(figsize=(10.5, 2.05 * nrows))
    gs = gridspec.GridSpec(nrows, ncols, figure=fig, wspace=0.28, hspace=0.38)
    for idx, aid in enumerate(anim_order):
        sub = df_qc[df_qc["animal_id"].astype(str) == aid]
        ax = ring_axes(
            fig, gs[idx // ncols, idx % ncols],
            labels=("0°", "90°", "180°", "−90°"), label_size=6.5, outer_ylim=2.25,
        )
        y_w = sub["y_world"].to_numpy()
        y_r = sub["y_ret"].to_numpy()
        r_pos = np.where(sub["condition"].astype(str) == "None", 1.15, 1.85) + rng.uniform(
            -0.06, 0.06, size=len(sub)
        )
        cols = [COND_COLS[str(c)] for c in sub["condition"]]
        ax.scatter(y_w, r_pos, s=11, c=cols, alpha=0.55, lw=0, zorder=4)
        ax.text(
            0.0, 0.0,
            f"n={len(sub)}\nR1={resultant(y_w):.2f} | R2={resultant(2*y_w):.2f}\nR_ret={resultant(y_r):.2f}",
            ha="center", va="center", fontsize=6.0, color=INK,
        )
        ax.set_title(aid, fontweight="bold", pad=7, fontsize=7.8)
    fig.suptitle(
        "Raw settled headings per animal (inner: None; outer: cue conditions; 0° = N)",
        fontweight="bold", fontsize=10.5, y=0.995,
    )
    save_fig(fig, PLOT_DIR, "02_raw_headings_by_animal")

    # Fig 3: Settled heading vs starting heading (initial vs final heading influence)
    fig, axes = plt.subplots(2, 4, figsize=(10.5, 5.4), sharex=True, sharey=True)
    for idx, cond in enumerate(COND_LEVELS):
        ax = axes[idx // 4, idx % 4]
        sub = df_qc[df_qc["condition"] == cond]
        st = rad2deg_180(sub["start_rad"].to_numpy())
        hd = rad2deg_180(sub["y_world"].to_numpy())
        ax.plot([-180, 180], [-180, 180], ls="--", color=AMBER, lw=0.9)
        ax.scatter(st, hd, s=9, color=DATA, alpha=0.28, lw=0)
        e_cos = float(np.mean(np.cos(sub["y_ret"].to_numpy()))) if len(sub) else np.nan
        r2 = resultant(2.0 * sub["y_world"].to_numpy()) if len(sub) else np.nan
        ax.text(
            -170, 165, f"E[cos(ret)] = {e_cos:.2f}\nR2_world = {r2:.2f}",
            ha="left", va="top", fontsize=7.0,
            bbox=dict(facecolor="white", alpha=0.85, edgecolor="none", pad=1.5),
        )
        ax.set_xlim(-180, 180)
        ax.set_ylim(-180, 180)
        ax.set_xticks([-180, -90, 0, 90, 180])
        ax.set_yticks([-180, -90, 0, 90, 180])
        ax.set_aspect("equal")
        ax.set_title(cond, fontweight="bold")
    fig.supxlabel("Initial (starting) heading (deg, 0° = North, clockwise)")
    fig.supylabel("Final (settled) heading after 5 s burn-in (deg)")
    fig.suptitle(
        "Initial vs. final heading by condition (dashed amber = pure start-heading retention)",
        fontweight="bold", fontsize=11, y=0.99,
    )
    fig.tight_layout()
    save_fig(fig, PLOT_DIR, "03_settled_vs_start_heading")

    # Fig 4: Bipolar 180-deg sequential flights & trial-order convergence
    df_seq = df_qc[np.isfinite(df_qc["y_seq"])].copy()
    bip_tbl = design["bipolar"]
    ord_tbl = design["order"]

    fig = plt.figure(figsize=(11.2, 8.2))
    gs = gridspec.GridSpec(2, 2, figure=fig, wspace=0.28, hspace=0.36)

    # Panel A: Sequential heading change KDE (0 deg vs +-180 deg bipolar flips)
    axA = fig.add_subplot(gs[0, 0])
    axA.axvline(0.0, color=BLUE, ls="--", lw=0.8, label="0° (same bearing)")
    axA.axvline(180.0, color=AMBER, ls="--", lw=0.8, label="±180° (bipolar flip)")
    axA.axvline(-180.0, color=AMBER, ls="--", lw=0.8)
    for mw, col, lbl in [(0, GREY, "Milky Way OFF"), (1, BLUE, "Milky Way ON")]:
        vals = df_seq.loc[df_seq["milkyway"] == mw, "y_seq"].to_numpy()
        if len(vals) >= 5:
            dens = von_mises_kde(vals, theta_grid, kappa=8.0)
            axA.plot(np.rad2deg(theta_grid), dens, color=col, lw=1.8, label=f"{lbl} (n={len(vals)})")
            axA.fill_between(np.rad2deg(theta_grid), 0, dens, color=col, alpha=0.18)
    axA.axhline(1.0 / (2.0 * np.pi), color=RULE, ls=":", lw=0.8, label="Uniform")
    axA.set_xlim(-180, 180)
    axA.set_xticks([-180, -90, 0, 90, 180])
    axA.set_xlabel("Sequential heading change Δ_seq = hdg_t − hdg_{t-1} (deg)")
    axA.set_ylabel("Density (per rad)")
    axA.set_title("A. Sequential heading changes (0° same vs. ±180° bipolar flip)", fontweight="bold", loc="left")
    axA.legend(loc="upper right", fontsize=7.5)

    # Panel B: hdg_t vs hdg_{t-1} (Milky Way ON) with 0 deg & +-180 deg diagonals
    axB = fig.add_subplot(gs[0, 1])
    sub_mw = df_seq[df_seq["milkyway"] == 1]
    prev_d = rad2deg_180(sub_mw["prev_y_world"].to_numpy())
    curr_d = rad2deg_180(sub_mw["y_world"].to_numpy())
    axB.plot([-180, 180], [-180, 180], color=BLUE, ls="--", lw=0.9, label="Same bearing (0°)")
    axB.plot([-180, 0], [0, 180], color=AMBER, ls="--", lw=0.9, label="Bipolar flip (±180°)")
    axB.plot([0, 180], [-180, 0], color=AMBER, ls="--", lw=0.9)
    col_pts = np.where(
        sub_mw["is_same_bearing_30"], BLUE,
        np.where(sub_mw["is_bipolar_flip_180_30"], AMBER, DATA),
    )
    axB.scatter(prev_d, curr_d, s=10, c=col_pts, alpha=0.38, lw=0)
    axB.set_xlim(-180, 180)
    axB.set_ylim(-180, 180)
    axB.set_xticks([-180, -90, 0, 90, 180])
    axB.set_yticks([-180, -90, 0, 90, 180])
    axB.set_aspect("equal")
    axB.set_xlabel("Previous trial settled heading hdg_{t-1} (deg)")
    axB.set_ylabel("Current trial settled heading hdg_t (deg)")
    axB.set_title("B. Trial-to-trial heading convergence (Milky Way ON)", fontweight="bold", loc="left")
    axB.legend(loc="lower right", fontsize=7.5)

    # Panel C: Same-bearing (0 deg) + 180-deg bipolar flip rates per condition
    axC = fig.add_subplot(gs[1, 0])
    x_c = np.arange(len(COND_LEVELS))
    bt = bip_tbl.set_index("condition").reindex(COND_LEVELS).reset_index()
    axC.bar(x_c, bt["pct_same_bearing_30deg"], width=0.58, color=BLUE, alpha=0.85, label="Same bearing (|Δ| ≤ 30°)")
    axC.bar(
        x_c, bt["pct_bipolar_flip180_30deg"], bottom=bt["pct_same_bearing_30deg"],
        width=0.58, color=AMBER, alpha=0.85, label="180° bipolar flip (|180°−|Δ|| ≤ 30°)",
    )
    axC.axhline(100.0 * 60.0 / 360.0, color=BLUE, ls=":", lw=0.8)
    axC.axhline(100.0 * 120.0 / 360.0, color=INK, ls="--", lw=0.8, label="Uniform chance (33.3% total)")
    axC.set_xticks(x_c)
    axC.set_xticklabels(COND_LEVELS)
    axC.set_ylabel("Sequential trials (%)")
    axC.set_title("C. Unipolar + 180° bipolar bearing matches by condition", fontweight="bold", loc="left")
    axC.legend(loc="upper left", fontsize=7.2)

    # Panel D: Trial-order convergence (bipolar axial return E[cos(2*Δ_seq)])
    axD = fig.add_subplot(gs[1, 1])
    axD.axhline(0.0, color=RULE, ls="--", lw=0.8)
    bins = ["1", "2", "3", "4", "5", "6-8", "9+"]
    x_b = np.arange(len(bins))
    for mw, col, lbl in [(0, GREY, "Milky Way OFF"), (1, BLUE, "Milky Way ON")]:
        sub = ord_tbl[ord_tbl["milkyway"] == mw].set_index("order_bin").reindex(bins)
        axD.plot(x_b, sub["seq_cos_bipolar2x"], "-o", color=col, lw=1.6, ms=5, label=f"{lbl}: E[cos(2Δ_seq)] (bipolar)")
        axD.plot(x_b, sub["seq_cos_unipolar"], "--s", color=col, lw=1.1, ms=4, alpha=0.75, label=f"{lbl}: E[cos(Δ_seq)] (unipolar)")
    axD.set_xticks(x_b)
    axD.set_xticklabels(bins)
    axD.set_xlabel("Session trial order")
    axD.set_ylabel("Mean sequential cosine return")
    axD.set_title("D. Bearing convergence over trial order (Milky Way ON vs. OFF)", fontweight="bold", loc="left")
    axD.legend(loc="best", fontsize=7.0)

    fig.suptitle(
        "Sequential bearing maintenance, 180° bipolar flips, and trial-order convergence",
        fontweight="bold", fontsize=11, y=0.99,
    )
    save_fig(fig, PLOT_DIR, "04_bipolar_and_trial_order")


# ── 3. Phase 3 Prior Predictive Check ─────────────────────────────────────────

def run_prior_predictive(df_qc: pd.DataFrame, n_sim: int = N_PRIOR_SIM) -> None:
    print(f"Running prior predictive simulation (N_SIM={n_sim})...")
    rng = np.random.default_rng(SEED)

    L_c = df_qc["L_c"].to_numpy()
    S_c = df_qc["S_c"].to_numpy()
    M_c = df_qc["M_c"].to_numpy()
    vr_c = df_qc["vr_c"].to_numpy()
    X_mu = np.column_stack(
        [np.ones(len(df_qc)), L_c, S_c, M_c, L_c * S_c, L_c * M_c, S_c * M_c, L_c * S_c * M_c, vr_c]
    )

    L = df_qc["landscape"].to_numpy(float)
    S = df_qc["stars"].to_numpy(float)
    M = df_qc["milkyway"].to_numpy(float)
    tz = df_qc["trial_order_z"].to_numpy(float)
    X_kap = np.column_stack(
        [np.ones(len(df_qc)), L, S, M, L * S, L * M, S * M, L * S * M, tz, vr_c]
    )
    kap_scales = np.array([1.0, 0.8, 0.8, 0.8, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5])
    kap_loc = np.zeros(X_kap.shape[1])
    kap_loc[0] = inverse_softplus(0.5)

    anim_codes = df_qc["animal_id"].cat.codes.to_numpy()
    sess_codes = df_qc["session_id"].cat.codes.to_numpy()
    n_anim = int(df_qc["animal_id"].cat.categories.size)
    n_sess = int(df_qc["session_id"].cat.categories.size)

    ac_by_cond: dict[str, list[np.ndarray]] = {c: [] for c in COND_LEVELS}
    for (cond, _), grp in df_qc.groupby(["condition", "animal_id"], observed=True):
        if len(grp) >= 3:
            ac_by_cond[str(cond)].append(grp.index.to_numpy())

    def sim_model(log_kmu_loc: float, log_kmu_sd: float) -> dict[str, np.ndarray]:
        out = {c: np.empty(n_sim) for c in COND_LEVELS}
        for s_i in range(n_sim):
            b_mu = np.concatenate(
                [[rng.uniform(-np.pi, np.pi)], rng.vonmises(0.0, 2.0, size=X_mu.shape[1] - 1)]
            )
            k_mu = float(np.exp(rng.normal(log_kmu_loc, log_kmu_sd)))
            u_m = rng.vonmises(0.0, k_mu, size=n_anim)
            mu_s = wrap_pi(X_mu @ b_mu + u_m[anim_codes])

            b_k = rng.normal(kap_loc, kap_scales)
            u_a = rng.normal(0.0, abs(rng.normal(0.0, 0.5)), size=n_anim)
            u_s = rng.normal(0.0, abs(rng.normal(0.0, 0.5)), size=n_sess)
            kap_s = softplus(X_kap @ b_k + u_a[anim_codes] + u_s[sess_codes])
            y_s = wrap_pi(rng.vonmises(mu_s, kap_s))
            for c in COND_LEVELS:
                out[c][s_i] = (
                    float(np.mean([resultant(y_s[idx]) for idx in ac_by_cond[c]]))
                    if ac_by_cond[c]
                    else np.nan
                )
        return out

    pp_B = sim_model(np.log(3.0), 0.5)
    pp_A = sim_model(np.log(1.5), 0.5)

    obs_B = {
        c: (float(np.mean([resultant(df_qc["y_ret"].to_numpy()[idx]) for idx in ac_by_cond[c]])) if ac_by_cond[c] else np.nan)
        for c in COND_LEVELS
    }
    obs_A = {
        c: (float(np.mean([resultant(df_qc["y_world"].to_numpy()[idx]) for idx in ac_by_cond[c]])) if ac_by_cond[c] else np.nan)
        for c in COND_LEVELS
    }

    fig, axes = plt.subplots(2, len(COND_LEVELS), figsize=(11.5, 4.6), sharex=True, sharey=True)
    for row_i, (pp, obs, rlbl) in enumerate(
        [(pp_B, obs_B, "Model B: Retention"), (pp_A, obs_A, "Model A: World-frame")]
    ):
        for col_i, c in enumerate(COND_LEVELS):
            ax = axes[row_i, col_i]
            vals = pp[c][np.isfinite(pp[c])]
            if len(vals):
                ax.hist(vals, bins=24, color=GREY, alpha=0.78, edgecolor="white", lw=0.3)
            if np.isfinite(obs[c]):
                ax.axvline(obs[c], color=AMBER, lw=1.6)
            if row_i == 0:
                ax.set_title(c, fontweight="bold")
            if col_i == 0:
                ax.set_ylabel(rlbl)
            ax.set_xlim(0.0, 1.0)
            ax.set_xticks([0.0, 0.5, 1.0])
    fig.supxlabel("Mean within-animal resultant length (MRL)")
    fig.suptitle(
        f"Prior predictive checks ({n_sim} whole-experiment draws; amber = observed MRL)",
        fontweight="bold", fontsize=10.5, y=0.99,
    )
    fig.tight_layout()
    save_fig(fig, PLOT_DIR, "05_prior_predictive_check")


# ── 4. Bambi Model Builders (Unipolar + Axial/Bipolar 180-deg + Sequential) ───

def build_cue_model(
    spec: str,
    df: pd.DataFrame,
    *,
    noncentered_session: bool | None = None,
) -> tuple[bmb.Model, tuple[str, ...], str, tuple[str, ...]]:
    """Build a Bambi/PyMC von Mises model for the 2x2x2 cue experiment."""
    k_int = bmb.Prior("Normal", mu=float(inverse_softplus(0.5)), sigma=1.0)
    k_main = bmb.Prior("Normal", mu=0.0, sigma=0.8)
    k_small = bmb.Prior("Normal", mu=0.0, sigma=0.5)
    k_re_anim = bmb.Prior("Normal", mu=0.0, sigma=bmb.Prior("HalfNormal", sigma=0.5), noncentered=True)
    # Data-rich unipolar sessions (~58 trials/session, sigma ~ 1.0) mix far better
    # centered; low-kappa axial/bipolar models (or sparse/null simulations) keep
    # session_id non-centered to avoid funnel geometry when session kappa -> 0.
    is_axial_or_seq = spec in ("A_axial", "A_axial_base", "C_seq_axial", "C_seq_order", "C_seq_axial_base")
    nc_sess = is_axial_or_seq if noncentered_session is None else bool(noncentered_session)
    k_re_sess = bmb.Prior(
        "Normal", mu=0.0, sigma=bmb.Prior("HalfNormal", sigma=0.5), noncentered=nc_sess
    )
    k_re_slp = bmb.Prior("Normal", mu=0.0, sigma=bmb.Prior("HalfNormal", sigma=0.35), noncentered=True)
    mu_shift = bmb.Prior("VonMises", mu=0.0, kappa=2.0)
    mu_re_B = bmb.Prior("VonMises", mu=0.0, kappa=bmb.Prior("LogNormal", mu=float(np.log(3.0)), sigma=0.5))
    mu_re_A = bmb.Prior("VonMises", mu=0.0, kappa=bmb.Prior("LogNormal", mu=float(np.log(1.5)), sigma=0.5))

    full_mu_terms = ["L_c", "S_c", "M_c", "L_c:S_c", "L_c:M_c", "S_c:M_c", "L_c:S_c:M_c", "vr_c"]
    main_mu_terms = ["L_c", "S_c", "M_c", "vr_c"]
    full_kap_priors = {
        "Intercept": k_int,
        "landscape": k_main,
        "stars": k_main,
        "milkyway": k_main,
        "landscape:stars": k_small,
        "landscape:milkyway": k_small,
        "stars:milkyway": k_small,
        "landscape:stars:milkyway": k_small,
        "trial_order_z": k_small,
        "vr_c": k_small,
        "1|animal_id": k_re_anim,
        "1|session_id": k_re_sess,
    }
    main_kap_priors = {
        "Intercept": k_int,
        "landscape": k_main,
        "stars": k_main,
        "milkyway": k_main,
        "trial_order_z": k_small,
        "vr_c": k_small,
        "1|animal_id": k_re_anim,
        "1|session_id": k_re_sess,
    }
    base_kap_priors = {
        "Intercept": k_int,
        "trial_order_z": k_small,
        "vr_c": k_small,
        "1|animal_id": k_re_anim,
        "1|session_id": k_re_sess,
    }

    slope_cols: tuple[str, ...] = ()

    if spec in ("B_full", "B_full_ri_c22"):
        y_col = "y_ret"
        form = bmb.Formula(
            "y_ret ~ 1 + L_c + S_c + M_c + vr_c + (1 | animal_id)",
            "kappa ~ 1 + landscape * stars * milkyway + trial_order_z + vr_c + (1 | animal_id) + (1 | session_id)",
        )
        mu_p = {"Intercept": CircularUniformPrior(), "1|animal_id": mu_re_B, **{t: mu_shift for t in main_mu_terms}}
        kap_p = dict(full_kap_priors)
        circ_vars = ("Intercept", *main_mu_terms, "1|animal_id")

    elif spec in ("B_main", "B_main_ri_c22"):
        y_col = "y_ret"
        form = bmb.Formula(
            "y_ret ~ 1 + L_c + S_c + M_c + vr_c + (1 | animal_id)",
            "kappa ~ 1 + landscape + stars + milkyway + trial_order_z + vr_c + (1 | animal_id) + (1 | session_id)",
        )
        mu_p = {"Intercept": CircularUniformPrior(), "1|animal_id": mu_re_B, **{t: mu_shift for t in main_mu_terms}}
        kap_p = dict(main_kap_priors)
        circ_vars = ("Intercept", *main_mu_terms, "1|animal_id")

    elif spec in ("B_rslope", "B_full_rs_c22"):
        y_col = "y_ret"
        slope_cols = ("landscape", "stars", "milkyway")
        form = bmb.Formula(
            "y_ret ~ 1 + L_c + S_c + M_c + vr_c + (1 | animal_id)",
            "kappa ~ 1 + landscape * stars * milkyway + trial_order_z + vr_c + "
            "(1 + landscape + stars + milkyway | animal_id) + (1 | session_id)",
        )
        mu_p = {"Intercept": CircularUniformPrior(), "1|animal_id": mu_re_B, **{t: mu_shift for t in main_mu_terms}}
        kap_p = {
            **full_kap_priors,
            "landscape|animal_id": k_re_slp,
            "stars|animal_id": k_re_slp,
            "milkyway|animal_id": k_re_slp,
        }
        circ_vars = ("Intercept", *main_mu_terms, "1|animal_id")

    elif spec == "B_main_rs_c22":
        y_col = "y_ret"
        slope_cols = ("landscape", "stars", "milkyway")
        form = bmb.Formula(
            "y_ret ~ 1 + L_c + S_c + M_c + vr_c + (1 | animal_id)",
            "kappa ~ 1 + landscape + stars + milkyway + trial_order_z + vr_c + "
            "(1 + landscape + stars + milkyway | animal_id) + (1 | session_id)",
        )
        mu_p = {"Intercept": CircularUniformPrior(), "1|animal_id": mu_re_B, **{t: mu_shift for t in main_mu_terms}}
        kap_p = {
            **main_kap_priors,
            "landscape|animal_id": k_re_slp,
            "stars|animal_id": k_re_slp,
            "milkyway|animal_id": k_re_slp,
        }
        circ_vars = ("Intercept", *main_mu_terms, "1|animal_id")

    elif spec == "B_tod":
        y_col = "y_ret"
        form = bmb.Formula(
            "y_ret ~ 1 + L_c * S_c * M_c + vr_c + (1 | animal_id)",
            "kappa ~ 1 + landscape * stars * milkyway + trial_order_z + vr_c + "
            "tod_sin1 + tod_cos1 + (1 | animal_id) + (1 | session_id)",
        )
        mu_p = {"Intercept": CircularUniformPrior(), "1|animal_id": mu_re_B, **{t: mu_shift for t in full_mu_terms}}
        kap_p = {**full_kap_priors, "tod_sin1": k_small, "tod_cos1": k_small}
        circ_vars = ("Intercept", *full_mu_terms, "1|animal_id")

    elif spec in ("B_base", "B_base_c22"):
        y_col = "y_ret"
        form = bmb.Formula(
            "y_ret ~ 1 + vr_c + (1 | animal_id)",
            "kappa ~ 1 + trial_order_z + vr_c + (1 | animal_id) + (1 | session_id)",
        )
        mu_p = {"Intercept": CircularUniformPrior(), "vr_c": mu_shift, "1|animal_id": mu_re_B}
        kap_p = dict(base_kap_priors)
        circ_vars = ("Intercept", "vr_c", "1|animal_id")

    elif spec == "A_simp":
        y_col = "y_world"
        form = bmb.Formula(
            "y_world ~ 1 + (1 | animal_id)",
            "kappa ~ 1 + landscape * stars * milkyway + trial_order_z + vr_c + (1 | animal_id) + (1 | session_id)",
        )
        mu_p = {"Intercept": CircularUniformPrior(), "1|animal_id": mu_re_A}
        kap_p = dict(full_kap_priors)
        circ_vars = ("Intercept", "1|animal_id")

    elif spec == "A_simp_rs_c22":
        y_col = "y_world"
        slope_cols = ("landscape", "stars", "milkyway")
        form = bmb.Formula(
            "y_world ~ 1 + (1 | animal_id)",
            "kappa ~ 1 + landscape * stars * milkyway + trial_order_z + vr_c + "
            "(1 + landscape + stars + milkyway | animal_id) + (1 | session_id)",
        )
        mu_p = {"Intercept": CircularUniformPrior(), "1|animal_id": mu_re_A}
        kap_p = {
            **full_kap_priors,
            "landscape|animal_id": k_re_slp,
            "stars|animal_id": k_re_slp,
            "milkyway|animal_id": k_re_slp,
        }
        circ_vars = ("Intercept", "1|animal_id")

    elif spec in ("A_base", "A_base_c22"):
        y_col = "y_world"
        form = bmb.Formula(
            "y_world ~ 1 + (1 | animal_id)",
            "kappa ~ 1 + trial_order_z + vr_c + (1 | animal_id) + (1 | session_id)",
        )
        mu_p = {"Intercept": CircularUniformPrior(), "1|animal_id": mu_re_A}
        kap_p = dict(base_kap_priors)
        circ_vars = ("Intercept", "1|animal_id")

    # ── Bipolar / Axial 180-deg Models ────────────────────────────────────────
    elif spec == "A_axial":
        y_col = "y_axial"
        form = bmb.Formula(
            "y_axial ~ 1 + (1 | animal_id)",
            "kappa ~ 1 + landscape * stars * milkyway + trial_order_z + vr_c + (1 | animal_id) + (1 | session_id)",
        )
        mu_p = {"Intercept": CircularUniformPrior(), "1|animal_id": mu_re_A}
        kap_p = dict(full_kap_priors)
        circ_vars = ("Intercept", "1|animal_id")

    elif spec == "A_axial_base":
        y_col = "y_axial"
        form = bmb.Formula(
            "y_axial ~ 1 + (1 | animal_id)",
            "kappa ~ 1 + trial_order_z + vr_c + (1 | animal_id) + (1 | session_id)",
        )
        mu_p = {"Intercept": CircularUniformPrior(), "1|animal_id": mu_re_A}
        kap_p = dict(base_kap_priors)
        circ_vars = ("Intercept", "1|animal_id")

    elif spec == "C_seq_axial":
        y_col = "y_seq_axial"
        form = bmb.Formula(
            "y_seq_axial ~ 1 + (1 | animal_id)",
            "kappa ~ 1 + landscape * stars * milkyway + trial_order_z + vr_c + (1 | animal_id) + (1 | session_id)",
        )
        mu_p = {"Intercept": CircularUniformPrior(), "1|animal_id": mu_re_B}
        kap_p = dict(full_kap_priors)
        circ_vars = ("Intercept", "1|animal_id")

    elif spec == "C_seq_order":
        y_col = "y_seq_axial"
        form = bmb.Formula(
            "y_seq_axial ~ 1 + (1 | animal_id)",
            "kappa ~ 1 + landscape * stars * milkyway + trial_order_z + trial_order_z:milkyway + vr_c + "
            "(1 | animal_id) + (1 | session_id)",
        )
        mu_p = {"Intercept": CircularUniformPrior(), "1|animal_id": mu_re_B}
        kap_p = {**full_kap_priors, "trial_order_z:milkyway": k_small}
        circ_vars = ("Intercept", "1|animal_id")

    elif spec == "C_seq_axial_base":
        y_col = "y_seq_axial"
        form = bmb.Formula(
            "y_seq_axial ~ 1 + (1 | animal_id)",
            "kappa ~ 1 + trial_order_z + vr_c + (1 | animal_id) + (1 | session_id)",
        )
        mu_p = {"Intercept": CircularUniformPrior(), "1|animal_id": mu_re_B}
        kap_p = dict(base_kap_priors)
        circ_vars = ("Intercept", "1|animal_id")

    # ── Within-Trial Course-Holding (late - early) Models (2x2x2 + 180-deg Axial) ─
    elif spec == "D_turn":
        y_col = "y_turn"
        form = bmb.Formula(
            "y_turn ~ 1 + L_c + S_c + M_c + vr_c + (1 | animal_id)",
            "kappa ~ 1 + landscape * stars * milkyway + trial_order_z + vr_c + (1 | animal_id) + (1 | session_id)",
        )
        mu_p = {"Intercept": CircularUniformPrior(), "1|animal_id": mu_re_B, **{t: mu_shift for t in main_mu_terms}}
        kap_p = dict(full_kap_priors)
        circ_vars = ("Intercept", *main_mu_terms, "1|animal_id")

    elif spec == "D_turn_axial":
        y_col = "y_turn_axial"
        form = bmb.Formula(
            "y_turn_axial ~ 1 + (1 | animal_id)",
            "kappa ~ 1 + landscape * stars * milkyway + trial_order_z + vr_c + (1 | animal_id) + (1 | session_id)",
        )
        mu_p = {"Intercept": CircularUniformPrior(), "1|animal_id": mu_re_B}
        kap_p = dict(full_kap_priors)
        circ_vars = ("Intercept", "1|animal_id")

    elif spec == "D_turn_base":
        y_col = "y_turn"
        form = bmb.Formula(
            "y_turn ~ 1 + vr_c + (1 | animal_id)",
            "kappa ~ 1 + trial_order_z + vr_c + (1 | animal_id) + (1 | session_id)",
        )
        mu_p = {"Intercept": CircularUniformPrior(), "vr_c": mu_shift, "1|animal_id": mu_re_B}
        kap_p = dict(base_kap_priors)
        circ_vars = ("Intercept", "vr_c", "1|animal_id")

    else:
        raise ValueError(f"Unknown cue model spec: {spec}")

    model = bmb.Model(
        form,
        df,
        family="vonmises",
        priors={**mu_p, "kappa": kap_p},
        link={"mu": "identity", "kappa": BAMBI_LINKS["softplus"]},
        noncentered=False,
        center_predictors=False,
        categorical=["animal_id", "session_id"],
        dropna=True,
    )
    model.build()
    return model, circ_vars, y_col, slope_cols


# ── 5. Posterior Predictive Checks & Posterior Contrasts ──────────────────────

def run_ppc(
    idata: az.InferenceData,
    model: bmb.Model,
    y_obs: np.ndarray,
    df: pd.DataFrame,
    model_label: str,
    file_stem: str,
    n_draws: int = N_PPC_DRAWS,
) -> dict[str, pd.DataFrame]:
    rng = np.random.default_rng(SEED + 500)
    nc = int(idata.posterior.sizes["chain"])
    nd = int(idata.posterior.sizes["draw"])
    per_chain = max(1, int(np.ceil(n_draws / nc)))
    draw_sel = np.linspace(0, nd - 1, min(nd, per_chain), dtype=int)
    sub_idata = xr.DataTree.from_dict({"posterior": idata.posterior.isel(draw=draw_sel)})
    pred = model.predict(sub_idata, kind="response_params", inplace=False)
    mu_sub = wrap_pi(pred.posterior["mu"].values).reshape(-1, len(df))[:n_draws]
    kap_sub = pred.posterior["kappa"].values.reshape(-1, len(df))[:n_draws]
    del pred, sub_idata
    yrep = wrap_pi(rng.vonmises(mu_sub, kap_sub))

    cond_rows = []
    for c in COND_LEVELS:
        ii = np.flatnonzero(df["condition"].astype(str).to_numpy() == c)
        if len(ii) == 0:
            continue
        obs_mu = circ_mean_rad(y_obs[ii])
        obs_R = resultant(y_obs[ii])
        obs_R2 = resultant(2.0 * y_obs[ii])
        rep_mu = np.arctan2(np.mean(np.sin(yrep[:, ii]), axis=1), np.mean(np.cos(yrep[:, ii]), axis=1))
        rep_R = np.hypot(np.mean(np.cos(yrep[:, ii]), axis=1), np.mean(np.sin(yrep[:, ii]), axis=1))
        rep_R2 = np.hypot(np.mean(np.cos(2.0 * yrep[:, ii]), axis=1), np.mean(np.sin(2.0 * yrep[:, ii]), axis=1))
        iv_mu = interval_row(rep_mu, angular=True, prob=0.90)
        iv_R = interval_row(rep_R, angular=False, prob=0.90)
        iv_R2 = interval_row(rep_R2, angular=False, prob=0.90)
        obs_mu_u = iv_mu["mean"] + float(wrap_pi(obs_mu - iv_mu["mean"]))
        cond_rows.append(
            {
                "condition": c, "n": int(len(ii)),
                "obs_mu_deg": np.rad2deg(obs_mu), "obs_mu_u": np.rad2deg(obs_mu_u),
                "rep_mu_deg": np.rad2deg(iv_mu["mean"]), "rep_mu_lo": np.rad2deg(iv_mu["low"]), "rep_mu_hi": np.rad2deg(iv_mu["high"]),
                "in_mu_90": (iv_mu["low"] <= obs_mu_u <= iv_mu["high"]),
                "obs_R": obs_R, "rep_R_mean": iv_R["mean"], "rep_R_lo": iv_R["low"], "rep_R_hi": iv_R["high"],
                "in_R_90": (iv_R["low"] <= obs_R <= iv_R["high"]),
                "obs_R2": obs_R2, "rep_R2_mean": iv_R2["mean"], "rep_R2_lo": iv_R2["low"], "rep_R2_hi": iv_R2["high"],
                "in_R2_90": (iv_R2["low"] <= obs_R2 <= iv_R2["high"]),
            }
        )
    cond_ppc = pd.DataFrame(cond_rows)

    anim_levels = df["animal_id"].value_counts().index.astype(str).tolist()
    anim_rows = []
    for aid in anim_levels:
        ii = np.flatnonzero(df["animal_id"].astype(str).to_numpy() == aid)
        obs_mu = circ_mean_rad(y_obs[ii])
        obs_R = resultant(y_obs[ii])
        rep_mu = np.arctan2(np.mean(np.sin(yrep[:, ii]), axis=1), np.mean(np.cos(yrep[:, ii]), axis=1))
        rep_R = np.hypot(np.mean(np.cos(yrep[:, ii]), axis=1), np.mean(np.sin(yrep[:, ii]), axis=1))
        iv_mu = interval_row(rep_mu, angular=True, prob=0.90)
        iv_R = interval_row(rep_R, angular=False, prob=0.90)
        obs_mu_u = iv_mu["mean"] + float(wrap_pi(obs_mu - iv_mu["mean"]))
        anim_rows.append(
            {
                "animal_id": aid, "n": int(len(ii)),
                "obs_mu_u": np.rad2deg(obs_mu_u),
                "rep_mu_deg": np.rad2deg(iv_mu["mean"]), "rep_mu_lo": np.rad2deg(iv_mu["low"]), "rep_mu_hi": np.rad2deg(iv_mu["high"]),
                "in_mu_90": (iv_mu["low"] <= obs_mu_u <= iv_mu["high"]),
                "obs_R": obs_R, "rep_R_mean": iv_R["mean"], "rep_R_lo": iv_R["low"], "rep_R_hi": iv_R["high"],
                "in_R_90": (iv_R["low"] <= obs_R <= iv_R["high"]),
            }
        )
    anim_ppc = pd.DataFrame(anim_rows)

    fig = plt.figure(figsize=(10.8, 8.6))
    gs = gridspec.GridSpec(2, 2, figure=fig, height_ratios=[1.0, 1.75], wspace=0.28, hspace=0.32)

    x_c = np.arange(len(cond_ppc))
    axA = fig.add_subplot(gs[0, 0])
    axA.errorbar(
        x_c, cond_ppc["rep_R_mean"],
        yerr=[cond_ppc["rep_R_mean"] - cond_ppc["rep_R_lo"], cond_ppc["rep_R_hi"] - cond_ppc["rep_R_mean"]],
        fmt="o", color=BLUE, capsize=3, lw=1.3, ms=5, label="Predicted (90% HDI)",
    )
    axA.scatter(x_c, cond_ppc["obs_R"], s=34, facecolor="white", edgecolor=DATA, lw=1.2, zorder=5, label="Observed")
    axA.set_xticks(x_c)
    axA.set_xticklabels(cond_ppc["condition"])
    axA.set_ylim(0.0, None)
    axA.set_ylabel("Resultant length (R)")
    axA.set_title("A. Mean resultant length by condition", fontweight="bold", loc="left")
    axA.legend(loc="upper left")

    axB = fig.add_subplot(gs[0, 1])
    axB.axhline(0.0, color=RULE, ls="--", lw=0.8)
    axB.errorbar(
        x_c, cond_ppc["rep_mu_deg"],
        yerr=[cond_ppc["rep_mu_deg"] - cond_ppc["rep_mu_lo"], cond_ppc["rep_mu_hi"] - cond_ppc["rep_mu_deg"]],
        fmt="o", color=BLUE, capsize=3, lw=1.3, ms=5,
    )
    axB.scatter(x_c, cond_ppc["obs_mu_u"], s=34, facecolor="white", edgecolor=DATA, lw=1.2, zorder=5)
    axB.set_xticks(x_c)
    axB.set_xticklabels(cond_ppc["condition"])
    axB.set_ylabel("Mean direction (deg)")
    axB.set_title("B. Circular mean direction by condition", fontweight="bold", loc="left")

    y_a = np.arange(len(anim_ppc))[::-1]
    axC = fig.add_subplot(gs[1, 0])
    axC.errorbar(
        anim_ppc["rep_R_mean"], y_a,
        xerr=[anim_ppc["rep_R_mean"] - anim_ppc["rep_R_lo"], anim_ppc["rep_R_hi"] - anim_ppc["rep_R_mean"]],
        fmt="o", color=BLUE, capsize=2.5, lw=1.0, ms=4,
    )
    axC.scatter(anim_ppc["obs_R"], y_a, s=26, facecolor="white", edgecolor=DATA, lw=1.1, zorder=5)
    axC.set_yticks(y_a)
    axC.set_yticklabels(anim_ppc["animal_id"], fontsize=7.5)
    axC.set_xlabel("Resultant length (R)")
    axC.set_ylabel("Animal ID")
    axC.set_title("C. Per-animal resultant length", fontweight="bold", loc="left")

    axD = fig.add_subplot(gs[1, 1])
    axD.axvline(0.0, color=RULE, ls="--", lw=0.8)
    axD.errorbar(
        anim_ppc["rep_mu_deg"], y_a,
        xerr=[anim_ppc["rep_mu_deg"] - anim_ppc["rep_mu_lo"], anim_ppc["rep_mu_hi"] - anim_ppc["rep_mu_deg"]],
        fmt="o", color=BLUE, capsize=2.5, lw=1.0, ms=4,
    )
    axD.scatter(anim_ppc["obs_mu_u"], y_a, s=26, facecolor="white", edgecolor=DATA, lw=1.1, zorder=5)
    axD.set_yticks(y_a)
    axD.set_yticklabels([])
    axD.set_xlabel("Mean direction (deg)")
    axD.set_title("D. Per-animal circular mean", fontweight="bold", loc="left")

    fig.suptitle(
        f"Posterior predictive checks — {model_label}\n"
        f"Blue: posterior predictive mean & 90% HDI ({n_draws} draws). Open circles: observed.",
        fontweight="bold", fontsize=10.5, y=0.99,
    )
    save_fig(fig, PLOT_DIR, file_stem)
    cond_ppc.to_csv(TABLE_DIR / f"ppc_{file_stem}_condition.csv", index=False)
    print(
        f"PPC [{model_label}] 90% HDI coverage -> Cond R: {int(cond_ppc['in_R_90'].sum())}/{len(cond_ppc)}, "
        f"Cond R2 (axial): {int(cond_ppc['in_R2_90'].sum())}/{len(cond_ppc)}, "
        f"Cond mu: {int(cond_ppc['in_mu_90'].sum())}/{len(cond_ppc)} | Anim R: {int(anim_ppc['in_R_90'].sum())}/{len(anim_ppc)}, "
        f"Anim mu: {int(anim_ppc['in_mu_90'].sum())}/{len(anim_ppc)}"
    )
    return {"cond": cond_ppc, "anim": anim_ppc}


def summarise_posteriors(
    idata: az.InferenceData,
    model: bmb.Model,
    df_qc: pd.DataFrame,
    label: str,
    *,
    axial: bool = False,
) -> dict[str, Any]:
    """Summarise 2x2x2 predictions and contrasts; halves angles when `axial=True`."""
    cond_grid = pd.DataFrame(
        {
            "condition": COND_LEVELS,
            "landscape": [0, 1, 0, 0, 1, 1, 0, 1],
            "stars": [0, 0, 1, 0, 1, 0, 1, 1],
            "milkyway": [0, 0, 0, 1, 0, 1, 1, 1],
            "vr_c": 0.0,
            "trial_order_z": 0.0,
            "tod_sin1": 0.0,
            "tod_cos1": 0.0,
        }
    )
    cond_grid["L_c"] = cond_grid["landscape"] - 0.5
    cond_grid["S_c"] = cond_grid["stars"] - 0.5
    cond_grid["M_c"] = cond_grid["milkyway"] - 0.5

    pred_c = model.predict(
        idata, data=cond_grid, kind="response_params", include_group_specific=False, inplace=False
    )
    kap_draws = pred_c.posterior["kappa"].values.reshape(-1, len(COND_LEVELS))
    R_draws = A_of_kappa(kap_draws)
    mu_draws = wrap_pi(pred_c.posterior["mu"].values.reshape(-1, len(COND_LEVELS)))
    col_idx = {c: i for i, c in enumerate(COND_LEVELS)}
    ang_scale = 0.5 if axial else 1.0

    cond_rows = []
    for j, c in enumerate(COND_LEVELS):
        ik = interval_row(kap_draws[:, j], angular=False, prob=0.90)
        ir = interval_row(R_draws[:, j], angular=False, prob=0.90)
        im = interval_row(mu_draws[:, j], angular=True, prob=0.90)
        cond_rows.append(
            {
                "model": label, "condition": c, "axial": axial,
                "landscape": int(cond_grid.loc[j, "landscape"]),
                "stars": int(cond_grid.loc[j, "stars"]),
                "milkyway": int(cond_grid.loc[j, "milkyway"]),
                "kappa_mean": ik["mean"], "kappa_lo90": ik["low"], "kappa_hi90": ik["high"],
                "R_mean": ir["mean"], "R_lo90": ir["low"], "R_hi90": ir["high"],
                "mu_deg": np.rad2deg(im["mean"]) * ang_scale,
                "mu_lo90": np.rad2deg(im["low"]) * ang_scale,
                "mu_hi90": np.rad2deg(im["high"]) * ang_scale,
            }
        )
    cond_tbl = pd.DataFrame(cond_rows)

    contrast_pairs = {
        "L - None": ("L", "None"), "S - None": ("S", "None"), "M - None": ("M", "None"),
        "LSM - None": ("LSM", "None"), "SM - S": ("SM", "S"), "LSM - SM": ("LSM", "SM"),
        "LS - S": ("LS", "S"), "LSM - LS": ("LSM", "LS"), "LSM - S": ("LSM", "S"),
        "LS - L": ("LS", "L"), "LM - L": ("LM", "L"), "LM - M": ("LM", "M"), "SM - M": ("SM", "M"),
    }
    cont_rows = []
    for nm, (c1, c2) in contrast_pairs.items():
        dk = kap_draws[:, col_idx[c1]] - kap_draws[:, col_idx[c2]]
        dr = R_draws[:, col_idx[c1]] - R_draws[:, col_idx[c2]]
        dm = wrap_pi(mu_draws[:, col_idx[c1]] - mu_draws[:, col_idx[c2]])
        ik = interval_row(dk, angular=False, prob=0.90)
        ir = interval_row(dr, angular=False, prob=0.90)
        im = interval_row(dm, angular=True, prob=0.90)
        cont_rows.append(
            {
                "model": label, "contrast": nm, "axial": axial,
                "dkappa": ik["mean"], "dkappa_lo90": ik["low"], "dkappa_hi90": ik["high"],
                "p_dk_gt0": float(np.mean(dk > 0.0)),
                "dR": ir["mean"], "dR_lo90": ir["low"], "dR_hi90": ir["high"],
                "dmu_deg": np.rad2deg(im["mean"]) * ang_scale,
                "dmu_lo90": np.rad2deg(im["low"]) * ang_scale,
                "dmu_hi90": np.rad2deg(im["high"]) * ang_scale,
            }
        )
    contrast_tbl = pd.DataFrame(cont_rows)

    def _k(c: str) -> np.ndarray:
        return kap_draws[:, col_idx[c]]

    int_draws = {
        "L x S (avg M)": 0.5 * ((_k("LS") - _k("S")) - (_k("L") - _k("None")))
        + 0.5 * ((_k("LSM") - _k("SM")) - (_k("LM") - _k("M"))),
        "L x M (avg S)": 0.5 * ((_k("LM") - _k("M")) - (_k("L") - _k("None")))
        + 0.5 * ((_k("LSM") - _k("SM")) - (_k("LS") - _k("S"))),
        "S x M (avg L)": 0.5 * ((_k("SM") - _k("M")) - (_k("S") - _k("None")))
        + 0.5 * ((_k("LSM") - _k("LM")) - (_k("LS") - _k("L"))),
        "L x S x M (3-way)": ((_k("LSM") - _k("SM")) - (_k("LM") - _k("M")))
        - ((_k("LS") - _k("S")) - (_k("L") - _k("None"))),
    }
    inter_rows = []
    for nm, v in int_draws.items():
        iv = interval_row(v, angular=False, prob=0.90)
        inter_rows.append(
            {
                "model": label, "interaction": nm, "axial": axial,
                "dkappa": iv["mean"], "lo90": iv["low"], "hi90": iv["high"], "p_gt0": float(np.mean(v > 0.0)),
            }
        )
    inter_tbl = pd.DataFrame(inter_rows)

    post = idata.posterior
    mu0 = np.asarray(post["Intercept"].transpose("chain", "draw").values, float).reshape(-1, 1)
    re_da = post["1|animal_id"]
    anim_coords = [str(c) for c in re_da.coords["animal_id__factor_dim"].values]
    re_a = np.asarray(re_da.transpose("chain", "draw", ...).values, float).reshape(-1, len(anim_coords))
    mu_a = wrap_pi(mu0 + re_a)

    counts = df_qc["animal_id"].astype(str).value_counts().to_dict()
    anim_rows = []
    for i, aid in enumerate(anim_coords):
        im = interval_row(mu_a[:, i], angular=True, prob=0.90)
        anim_rows.append(
            {
                "model": label, "animal_id": aid, "axial": axial,
                "mu_deg": np.rad2deg(im["mean"]) * ang_scale,
                "mu_lo90": np.rad2deg(im["low"]) * ang_scale,
                "mu_hi90": np.rad2deg(im["high"]) * ang_scale,
                "n_qc": int(counts.get(aid, 0)),
            }
        )
    anim_tbl = pd.DataFrame(anim_rows)

    r_bet = np.hypot(np.mean(np.cos(mu_a), axis=1), np.mean(np.sin(mu_a), axis=1))
    align = {
        "R_between": interval_row(r_bet, angular=False, prob=0.90),
        "kappa_mu_equiv": interval_row(
            np.asarray([safe_inverse_A1(r) for r in r_bet]), angular=False, prob=0.90
        ),
    }
    return {
        "cond": cond_tbl,
        "contrasts": contrast_tbl,
        "interactions": inter_tbl,
        "animals": anim_tbl,
        "alignment": align,
    }


# ── 6. Result Figures (8, 9, 10, 12, 13) ──────────────────────────────────────

def plot_result_figures(
    res_B: dict[str, Any],
    res_A: dict[str, Any],
    res_A_axial: dict[str, Any] | None,
    res_C_seq: dict[str, Any] | None,
    loos: dict[str, dict[str, Any]],
    loio_res: dict[str, dict[str, Any]],
    loio_pair: pd.DataFrame,
    strat_tbl: pd.DataFrame,
    df_qc: pd.DataFrame,
) -> None:
    # Fig 8: 2x2x2 Interaction Plot
    fig, axes = plt.subplots(2, 2, figsize=(10.8, 7.2))
    panels = [
        (axes[0, 0], res_B["cond"], "A. Heading retention (Model B_full): κ", "kappa"),
        (axes[0, 1], res_B["cond"], "B. Heading retention (Model B_full): R(κ)", "R"),
        (axes[1, 0], res_A["cond"], "C. World-frame (Model A_simp): κ", "kappa"),
        (axes[1, 1], res_A["cond"], "D. World-frame (Model A_simp): R(κ)", "R"),
    ]
    for ax, cdf, title, yvar in panels:
        est_c = "kappa_mean" if yvar == "kappa" else "R_mean"
        lo_c = "kappa_lo90" if yvar == "kappa" else "R_lo90"
        hi_c = "kappa_hi90" if yvar == "kappa" else "R_hi90"
        x_base = {(0, 0): 0.0, (0, 1): 1.0, (1, 0): 2.4, (1, 1): 3.4}
        for mw, col, offset, lbl in [(0, BLUE, -0.10, "Milky Way OFF"), (1, AMBER, +0.10, "Milky Way ON")]:
            for ls in (0, 1):
                sub = cdf[(cdf["landscape"] == ls) & (cdf["milkyway"] == mw)].sort_values("stars")
                xs = [x_base[(ls, int(s))] + offset for s in sub["stars"]]
                ys = sub[est_c].to_numpy()
                ax.errorbar(
                    xs, ys, yerr=[ys - sub[lo_c].to_numpy(), sub[hi_c].to_numpy() - ys],
                    fmt="-o", color=col, lw=1.5, ms=5.2, capsize=3, label=lbl if ls == 0 else None,
                )
        ax.axvline(1.7, color=RULE, ls=":", lw=0.8)
        ax.set_xticks([0.0, 1.0, 2.4, 3.4])
        ax.set_xticklabels(["L0 S0", "L0 S1", "L1 S0", "L1 S1"])
        ax.set_ylim(0.0, None)
        ax.set_ylabel("Predicted κ" if yvar == "kappa" else "Predicted MRL R(κ)")
        ax.set_title(title, fontweight="bold", loc="left")
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=2, frameon=False, bbox_to_anchor=(0.5, 0.01))
    fig.suptitle(
        "2 × 2 × 2 cue effects on directional concentration (posterior mean & 90% HDI)",
        fontweight="bold", fontsize=11, y=0.98,
    )
    fig.tight_layout(rect=[0, 0.04, 1, 0.95])
    save_fig(fig, PLOT_DIR, "08_predicted_kappa_mrl_2x2x2")

    # Fig 9: Contrasts in kappa, mu & factorial interactions
    key_c = [
        "L - None", "S - None", "M - None", "LSM - None",
        "SM - S", "LS - S", "LSM - SM", "LSM - LS", "LSM - S",
    ]
    c_sub = res_B["contrasts"].set_index("contrast").loc[key_c].reset_index()
    y_pos = np.arange(len(key_c))[::-1]
    fig = plt.figure(figsize=(10.8, 7.2))
    gs = gridspec.GridSpec(2, 2, figure=fig, height_ratios=[1.6, 1.0], wspace=0.28, hspace=0.35)

    axA = fig.add_subplot(gs[0, 0])
    axA.axvline(0.0, color=RULE, ls="--", lw=0.8)
    for i, r in c_sub.iterrows():
        sig = (r["dkappa_lo90"] > 0) or (r["dkappa_hi90"] < 0)
        axA.errorbar(
            r["dkappa"], y_pos[i],
            xerr=[[r["dkappa"] - r["dkappa_lo90"]], [r["dkappa_hi90"] - r["dkappa"]]],
            fmt="o", color=(BLUE if sig else GREY), capsize=3, lw=1.4, ms=5,
        )
        axA.text(r["dkappa_hi90"] + 0.04, y_pos[i], f"P(>0)={r['p_dk_gt0']:.2f}", va="center", fontsize=7.5)
    axA.set_yticks(y_pos)
    axA.set_yticklabels(c_sub["contrast"])
    axA.set_xlabel("Δκ (90% HDI)")
    axA.set_title("A. Concentration contrasts Δκ (Model B_full)", fontweight="bold", loc="left")
    axA.margins(x=0.22)

    axB = fig.add_subplot(gs[0, 1])
    axB.axvline(0.0, color=RULE, ls="--", lw=0.8)
    axB.errorbar(
        c_sub["dmu_deg"], y_pos,
        xerr=[c_sub["dmu_deg"] - c_sub["dmu_lo90"], c_sub["dmu_hi90"] - c_sub["dmu_deg"]],
        fmt="o", color=AMBER, capsize=3, lw=1.4, ms=5,
    )
    axB.set_yticks(y_pos)
    axB.set_yticklabels([])
    axB.set_xlabel("Δμ (deg, 90% HDI)")
    axB.set_title("B. Wrapped mean-direction contrasts Δμ (Model B_full)", fontweight="bold", loc="left")

    inter = res_B["interactions"]
    y_i = np.arange(len(inter))[::-1]
    axC = fig.add_subplot(gs[1, :])
    axC.axvline(0.0, color=RULE, ls="--", lw=0.8)
    axC.errorbar(
        inter["dkappa"], y_i,
        xerr=[inter["dkappa"] - inter["lo90"], inter["hi90"] - inter["dkappa"]],
        fmt="o", color=BLUE, capsize=3, lw=1.4, ms=5,
    )
    for idx, r in inter.iterrows():
        axC.text(r["hi90"] + 0.04, y_i[idx], f"P(>0)={r['p_gt0']:.2f}", va="center", fontsize=7.8)
    axC.set_yticks(y_i)
    axC.set_yticklabels(inter["interaction"])
    axC.set_xlabel("Difference-in-differences in κ (90% HDI)")
    axC.set_title("C. Factorial interaction contrasts on predicted κ", fontweight="bold", loc="left")
    axC.margins(x=0.18)

    fig.suptitle(
        "Cue contrasts in heading retention concentration (κ) and turning bias (μ)",
        fontweight="bold", fontsize=11, y=0.99,
    )
    save_fig(fig, PLOT_DIR, "09_posterior_contrasts")

    # Fig 10: Per-animal directions
    anim_ord = res_B["animals"].sort_values("n_qc", ascending=False)["animal_id"].tolist()
    aB = res_B["animals"].set_index("animal_id").loc[anim_ord].reset_index()
    aA = res_A["animals"].set_index("animal_id").loc[anim_ord].reset_index()
    y_a = np.arange(len(anim_ord))[::-1]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.0, 6.5), sharey=True)
    ax1.axvline(0.0, color=RULE, ls="--", lw=0.8)
    ax1.errorbar(
        aB["mu_deg"], y_a,
        xerr=[aB["mu_deg"] - aB["mu_lo90"], aB["mu_hi90"] - aB["mu_deg"]],
        fmt="none", ecolor=BLUE, capsize=2.5, lw=1.1,
    )
    ax1.scatter(aB["mu_deg"], y_a, s=12 + 0.5 * aB["n_qc"], color=BLUE, zorder=4)
    ax1.set_yticks(y_a)
    ax1.set_yticklabels(aB["animal_id"], fontsize=7.8)
    ax1.set_xlabel("Predicted mean turn from start (deg, 90% HDI)")
    ax1.set_ylabel("Animal ID")
    rb = res_B["alignment"]["R_between"]
    ax1.set_title(
        f"A. Per-animal turning bias μ_ret (Model B_full)\n"
        f"Between-animal R = {rb['mean']:.2f} (90% HDI {rb['low']:.2f}–{rb['high']:.2f})",
        fontweight="bold", loc="left", fontsize=9.2,
    )

    mu360 = np.mod(aA["mu_deg"].to_numpy(), 360.0)
    lo360 = mu360 + (aA["mu_lo90"].to_numpy() - aA["mu_deg"].to_numpy())
    hi360 = mu360 + (aA["mu_hi90"].to_numpy() - aA["mu_deg"].to_numpy())
    ax2.axvline(180.0, color=AMBER, ls="--", lw=0.8)
    ax2.errorbar(mu360, y_a, xerr=[mu360 - lo360, hi360 - mu360], fmt="none", ecolor="#555555", capsize=2.5, lw=1.1)
    ax2.scatter(mu360, y_a, s=12 + 0.5 * aA["n_qc"], color="#555555", zorder=4)
    ax2.set_xticks([0, 90, 180, 270, 360])
    ax2.set_xticklabels(["0° N", "90° E", "180° S", "270° W", "360° N"])
    ax2.set_xlabel("Predicted world-frame bearing (deg, 90% HDI)")
    ra = res_A["alignment"]["R_between"]
    ax2.set_title(
        f"B. Per-animal world-frame μ_world (Model A_simp)\n"
        f"Between-animal R = {ra['mean']:.2f} (90% HDI {ra['low']:.2f}–{ra['high']:.2f})",
        fontweight="bold", loc="left", fontsize=9.2,
    )
    fig.tight_layout()
    save_fig(fig, PLOT_DIR, "10_animal_directions_and_alignment")

    # Fig 12: Paired pointwise Trial LOO vs Adaptive Individual PSIS-LOIO
    comps = ["B_full - B_base", "B_main - B_base", "B_full - B_main", "A_simp - A_base"]
    if "B_rslope" in loio_res:
        comps.insert(0, "B_rslope - B_base")
        comps.insert(1, "B_rslope - B_full")
    if "A_axial" in loio_res and "A_axial_base" in loio_res:
        comps.append("A_axial - A_axial_base")

    fig = plt.figure(figsize=(11.2, 9.2))
    gs = gridspec.GridSpec(2, 2, figure=fig, height_ratios=[1.15, 1.55], wspace=0.30, hspace=0.36)

    axA = fig.add_subplot(gs[0, 0])
    axA.axvline(0.0, color=RULE, ls="--", lw=0.8)
    y_c = np.arange(len(comps))[::-1]
    for ci, cname in enumerate(comps):
        a_nm, b_nm = cname.split(" - ")
        if a_nm in loos and b_nm in loos:
            d_tr = loos[a_nm]["elpd_i"] - loos[b_nm]["elpd_i"]
            de_t = float(d_tr.sum())
            se_t = float(np.sqrt(len(d_tr) * np.var(d_tr, ddof=1)))
            axA.errorbar(
                de_t, y_c[ci] - 0.16, xerr=1.645 * se_t, fmt="o", color=AMBER,
                capsize=3, lw=1.4, ms=5, label="Trial PSIS-LOO" if ci == 0 else None,
            )
        if a_nm in loio_res and b_nm in loio_res:
            d_io = loio_res[a_nm]["elpd_i"] - loio_res[b_nm]["elpd_i"]
            de_i = float(d_io.sum())
            se_i = float(np.sqrt(len(d_io) * np.var(d_io, ddof=1)))
            axA.errorbar(
                de_i, y_c[ci] + 0.16, xerr=1.645 * se_i, fmt="o", color=BLUE,
                capsize=3, lw=1.4, ms=5, label="Adaptive Individual PSIS-LOIO" if ci == 0 else None,
            )
    axA.set_yticks(y_c)
    axA.set_yticklabels(comps)
    axA.set_xlabel("ΔELPD (± 1.645 SE, 90% interval)")
    axA.set_title("A. Overall out-of-sample ELPD gain", fontweight="bold", loc="left")
    axA.legend(loc="lower right", fontsize=7.8)

    axB = fig.add_subplot(gs[0, 1])
    axB.axvline(0.0, color=RULE, ls="--", lw=0.8)
    groups = loio_res["B_full"]["groups"]
    d_bf = loio_res["B_full"]["elpd_i"] - loio_res["B_base"]["elpd_i"]
    d_bm = loio_res["B_main"]["elpd_i"] - loio_res["B_base"]["elpd_i"]
    ord_i = np.argsort(d_bf)
    y_i = np.arange(len(groups))
    axB.scatter(d_bf[ord_i], y_i + 0.14, s=20, color=BLUE, label="B_full - B_base")
    axB.scatter(d_bm[ord_i], y_i - 0.14, s=20, color=AMBER, label="B_main - B_base")
    axB.set_yticks(y_i)
    axB.set_yticklabels(groups[ord_i], fontsize=7.0)
    axB.set_xlabel("Individual paired ΔELPD_i")
    axB.set_ylabel("Animal ID")
    axB.set_title(f"B. Per-individual paired LOIO ΔELPD ({len(groups)} moths)", fontweight="bold", loc="left")
    axB.legend(loc="lower right", fontsize=7.8)

    gs_bot = gridspec.GridSpecFromSubplotSpec(2, 2, subplot_spec=gs[1, :], wspace=0.22, hspace=0.35)
    strat_comps = ["B_full - B_base", "B_main - B_base", "B_full - B_main", "A_simp - A_base"]
    x_pos = np.arange(len(COND_LEVELS))
    for si, cname in enumerate(strat_comps):
        axS = fig.add_subplot(gs_bot[si // 2, si % 2])
        axS.axhline(0.0, color=RULE, ls="--", lw=0.7)
        for lvl, col, dx in [("Individual PSIS-LOIO", BLUE, -0.14), ("Trial PSIS-LOO", AMBER, +0.14)]:
            sub = strat_tbl[(strat_tbl["comparison"] == cname) & (strat_tbl["level"] == lvl)]
            sub = sub.set_index("condition").reindex(COND_LEVELS).reset_index()
            axS.errorbar(
                x_pos + dx, sub["delta_elpd"], yerr=1.645 * sub["se_delta"],
                fmt="o", color=col, capsize=2.5, lw=1.2, ms=4.2,
            )
        axS.set_xticks(x_pos)
        axS.set_xticklabels(COND_LEVELS, fontsize=7.8)
        axS.set_title(cname, fontweight="bold", fontsize=8.8)
        if si % 2 == 0:
            axS.set_ylabel("Paired ΔELPD")

    fig.suptitle(
        "Model selection via Trial PSIS-LOO and Adaptive Individual PSIS-LOIO (unwrap PR #227/#234)",
        fontweight="bold", fontsize=11, y=0.99,
    )
    save_fig(fig, PLOT_DIR, "12_elpd_loo_loio_comparison")

    # Fig 13: Bipolar / Axial 180-deg Models (World-Frame Axial & Sequential Bipolar)
    if res_A_axial is not None or res_C_seq is not None:
        fig, axes = plt.subplots(2, 2, figsize=(10.8, 7.2))
        x_base = {(0, 0): 0.0, (0, 1): 1.0, (1, 0): 2.4, (1, 1): 3.4}
        for row_i, (res_m, ttl_l, ttl_r) in enumerate(
            [
                (res_A_axial, "A. World-frame 180° axial κ (A_axial)", "B. World-frame axial Δκ contrasts"),
                (res_C_seq, "C. Sequential 0°/180° bipolar κ (C_seq_axial)", "D. Sequential bipolar Δκ contrasts"),
            ]
        ):
            axL, axR = axes[row_i, 0], axes[row_i, 1]
            if res_m is None:
                axL.axis("off")
                axR.axis("off")
                continue
            cdf = res_m["cond"]
            for mw, col, offset, lbl in [(0, BLUE, -0.10, "Milky Way OFF"), (1, AMBER, +0.10, "Milky Way ON")]:
                for ls in (0, 1):
                    sub = cdf[(cdf["landscape"] == ls) & (cdf["milkyway"] == mw)].sort_values("stars")
                    xs = [x_base[(ls, int(s))] + offset for s in sub["stars"]]
                    ys = sub["kappa_mean"].to_numpy()
                    axL.errorbar(
                        xs, ys, yerr=[ys - sub["kappa_lo90"].to_numpy(), sub["kappa_hi90"].to_numpy() - ys],
                        fmt="-o", color=col, lw=1.5, ms=5.0, capsize=3, label=lbl if ls == 0 else None,
                    )
            axL.axvline(1.7, color=RULE, ls=":", lw=0.8)
            axL.set_xticks([0.0, 1.0, 2.4, 3.4])
            axL.set_xticklabels(["L0 S0", "L0 S1", "L1 S0", "L1 S1"])
            axL.set_ylim(0.0, None)
            axL.set_ylabel("Predicted axial κ (90% HDI)")
            axL.set_title(ttl_l, fontweight="bold", loc="left")
            if row_i == 0:
                axL.legend(loc="upper left", fontsize=7.8)

            c_ax = res_m["contrasts"].set_index("contrast").loc[key_c].reset_index()
            axR.axvline(0.0, color=RULE, ls="--", lw=0.8)
            for i, r in c_ax.iterrows():
                sig = (r["dkappa_lo90"] > 0) or (r["dkappa_hi90"] < 0)
                axR.errorbar(
                    r["dkappa"], y_pos[i],
                    xerr=[[r["dkappa"] - r["dkappa_lo90"]], [r["dkappa_hi90"] - r["dkappa"]]],
                    fmt="o", color=(BLUE if sig else GREY), capsize=2.8, lw=1.3, ms=4.6,
                )
                axR.text(r["dkappa_hi90"] + 0.03, y_pos[i], f"P(>0)={r['p_dk_gt0']:.2f}", va="center", fontsize=7.2)
            axR.set_yticks(y_pos)
            axR.set_yticklabels(c_ax["contrast"], fontsize=8.0)
            axR.set_xlabel("Axial Δκ (90% HDI)")
            axR.set_title(ttl_r, fontweight="bold", loc="left")
            axR.margins(x=0.25)

        fig.suptitle(
            "Bipolar / 180° axial orientation models (doubled angles: 0° ≡ 180° for symmetrical Milky Way)",
            fontweight="bold", fontsize=11, y=0.99,
        )
        fig.tight_layout()
        save_fig(fig, PLOT_DIR, "13_bipolar_axial_models")


def _fit_one_cue_worker(
    nm: str,
    df: pd.DataFrame,
    d_hash: str,
    ta: float,
    soff: int,
    draws: int,
    tune: int,
    chains: int,
    cores_per_model: int,
    force_refit: bool,
    sampler: str = "nutpie",
    cache_prefix: str = "py_vr_unwrap",
) -> dict[str, Any]:
    """Top-level picklable worker to build, fit/load, and gate-check one cue model."""
    m, circ_v, ycol, slopes = build_cue_model(nm, df)
    idata = fit_or_load_bambi(
        nm, m, cache_dir=CACHE_DIR, prefix=cache_prefix, data_hash=d_hash,
        seed=SEED + soff, draws=draws, tune=tune, chains=chains, cores=cores_per_model,
        target_accept=ta, sampler=sampler, force_refit=force_refit,
    )
    dg = check_gates(idata, nm, circ_var_names=circ_v, family="vonmises")
    return {"name": nm, "y_col": ycol, "slopes": slopes, "diag": dg}


def run_order_and_seed_audit(
    df_qc: pd.DataFrame,
    res_D_turn: dict[str, Any] | None,
    res_D_turn_ax: dict[str, Any] | None,
    ac_tbl: pd.DataFrame | None,
) -> pd.DataFrame | None:
    """Paired block-level order-regime & seed-mode confound check + Fig 14."""
    if "order_regime" not in df_qc.columns or "y_turn" not in df_qc.columns or "loop" not in df_qc.columns:
        return None
    d = df_qc.copy()
    if "both_ok" in d.columns:
        d = d.loc[d["both_ok"].astype(bool)].copy()
    d = d.loc[np.isfinite(d["y_turn"])].copy()
    if len(d) < 20:
        return None

    d["held"] = np.cos(d["y_turn"].to_numpy(float))
    d["axial_held"] = np.cos(2.0 * d["y_turn"].to_numpy(float))
    d["within45"] = (np.abs(d["y_turn"].to_numpy(float)) <= np.pi / 4.0).astype(float)
    d["reverse45"] = (np.abs(d["y_turn"].to_numpy(float)) >= 0.75 * np.pi).astype(float)
    d["start_held"] = np.cos(d["y_ret"].to_numpy(float))
    if "late_R" not in d.columns:
        d["late_R"] = d["R_rot_b5"]

    metrics = ["held", "axial_held", "within45", "reverse45", "start_held", "late_R"]
    bg_pairs = [("None", "M", "Dark"), ("S", "SM", "Stars"), ("L", "LM", "Terrain"), ("LS", "LSM", "Both")]
    rng = np.random.default_rng(SEED + 900)
    rows = []
    keys = ["animal_id", "session_id", "loop", "seed_mode", "order_regime"]

    for ref, comp, bg_lbl in bg_pairs:
        sub = d[d["condition"].astype(str).isin([ref, comp])].copy()
        if len(sub) < 10:
            continue
        g = sub.groupby(keys + ["condition"], observed=True)
        cnt = g.size().unstack().reindex(columns=[ref, comp]).fillna(0)
        good = cnt[(cnt >= 2).all(axis=1)]
        if len(good) == 0:
            continue
        means = g[metrics].mean().unstack().loc[good.index]
        diff = (means.xs(comp, level=1, axis=1) - means.xs(ref, level=1, axis=1)).reset_index()

        subsets: dict[str, pd.DataFrame] = {"all": diff}
        if bg_lbl == "Dark":
            for reg, rg in diff.groupby("order_regime", observed=True):
                if len(rg) >= 3:
                    subsets[f"order:{reg}"] = rg
            for sm, sg in diff.groupby("seed_mode", observed=True):
                if len(sg) >= 3:
                    subsets[f"seed:{sm}"] = sg

        for sname, sdf in subsets.items():
            an = sdf.groupby("animal_id", observed=True)[metrics].mean()
            n_m = len(an)
            if n_m < 2:
                continue
            picks = rng.integers(0, n_m, (10000, n_m))
            for met in metrics:
                vals = an[met].to_numpy(float)
                boot = vals[picks].mean(axis=1)
                lo, hi = np.quantile(boot, [0.05, 0.95])
                rows.append(
                    {
                        "background": bg_lbl,
                        "contrast": f"{comp} - {ref}",
                        "subset": sname,
                        "metric": met,
                        "n_moths": int(n_m),
                        "n_blocks": int(len(sdf)),
                        "mean": float(vals.mean()),
                        "lo90": float(lo),
                        "hi90": float(hi),
                        "n_pos": int((vals > 0).sum()),
                        "loo_min": float((vals.sum() - vals.max()) / (n_m - 1)),
                        "loo_max": float((vals.sum() - vals.min()) / (n_m - 1)),
                    }
                )
    if not rows:
        return None
    audit_tbl = pd.DataFrame(rows)
    audit_tbl.to_csv(TABLE_DIR / "09_order_seed_sensitivity.csv", index=False)

    # Fig 14: 4-panel summary of D_turn (2x2x2), backgrounds, order-regime audit, and lag autocorrelation
    fig, axes = plt.subplots(2, 2, figsize=(11.2, 8.0))

    # Panel A: 2x2x2 D_turn posterior R (within-trial course holding)
    ax = axes[0, 0]
    if res_D_turn is not None:
        cD = res_D_turn["cond"].copy()
        x_s = np.array([0, 1])
        for L_val, l_lbl, ls in [(0, "L=0 (No terrain)", "-"), (1, "L=1 (Terrain)", "--")]:
            for M_val, col, m_lbl, dx in [(0, BLUE, "MW OFF", -0.06), (1, AMBER, "MW ON", +0.06)]:
                sub = cD[(cD["landscape"] == L_val) & (cD["milkyway"] == M_val)].sort_values("stars")
                ax.errorbar(
                    x_s + dx + (0.22 if L_val == 1 else -0.22),
                    sub["mrl_mean"],
                    yerr=[sub["mrl_mean"] - sub["mrl_lo90"], sub["mrl_hi90"] - sub["mrl_mean"]],
                    fmt=f"o{ls}", color=col, capsize=3, lw=1.4, ms=5,
                    label=f"{l_lbl}, {m_lbl}",
                )
        ax.set_xticks([-0.22, 0.22, 0.78, 1.22])
        ax.set_xticklabels(["S0 L0", "S0 L1", "S1 L0", "S1 L1"], fontsize=8)
        ax.set_ylim(0.0, None)
        ax.set_ylabel("Predicted consistency R (90% HDI)")
        ax.legend(fontsize=7.2, loc="upper left")
    ax.set_title("A. Within-trial holding (D_turn: 2x2x2 late − early)", fontweight="bold", loc="left")

    # Panel B: MW present minus absent across 4 backgrounds (held vs axial_held vs start_held)
    ax = axes[0, 1]
    ax.axvline(0.0, color=RULE, ls="--", lw=0.8)
    bgs = ["Dark", "Stars", "Terrain", "Both"]
    yb = np.arange(len(bgs))[::-1]
    for bi, bg in enumerate(bgs):
        for met, col, dy, lbl in [
            ("held", BLUE, +0.16, "Early→late (held)"),
            ("axial_held", AMBER, 0.0, "180° axial (2θ)"),
            ("start_held", GREY, -0.16, "Reset→settled (y_ret)"),
        ]:
            m_row = audit_tbl[(audit_tbl["background"] == bg) & (audit_tbl["subset"] == "all") & (audit_tbl["metric"] == met)]
            if len(m_row):
                r = m_row.iloc[0]
                ax.errorbar(
                    r["mean"], yb[bi] + dy,
                    xerr=[[r["mean"] - r["lo90"]], [r["hi90"] - r["mean"]]],
                    fmt="o", color=col, capsize=2.5, lw=1.3, ms=4.5, label=lbl if bi == 0 else None,
                )
    ax.set_yticks(yb)
    ax.set_yticklabels(bgs)
    ax.set_xlabel("Equal-moth paired Δcos (90% bootstrap CI)")
    ax.set_title("B. Milky Way effect across four cue backgrounds", fontweight="bold", loc="left")
    ax.legend(fontsize=7.5, loc="lower right")

    # Panel C: Cue-order & seed-mode confound check for MW-only vs Dark
    ax = axes[1, 0]
    ax.axvline(0.0, color=RULE, ls="--", lw=0.8)
    ord_keys = [
        ("all", "All blocks"),
        ("order:early_blocks", "Original order (unshuffled)"),
        ("order:reordered_blocks", "Reordered (unshuffled)"),
        ("order:shuffled_blocks", "Shuffled blocks (Dec 14–17)"),
        ("seed:Fixed", "Fixed start seed"),
        ("seed:Random", "Random start seed"),
    ]
    pres = [(k, lbl) for k, lbl in ord_keys if k in set(audit_tbl[audit_tbl["background"] == "Dark"]["subset"])]
    yo = np.arange(len(pres))[::-1]
    for oi, (sk, slbl) in enumerate(pres):
        r = audit_tbl[(audit_tbl["background"] == "Dark") & (audit_tbl["subset"] == sk) & (audit_tbl["metric"] == "held")].iloc[0]
        col = AMBER if "shuffled" in sk else BLUE
        ax.errorbar(
            r["mean"], yo[oi],
            xerr=[[r["mean"] - r["lo90"]], [r["hi90"] - r["mean"]]],
            fmt="o", color=col, capsize=3, lw=1.4, ms=5,
        )
        ax.text(r["hi90"] + 0.01, yo[oi], f"n={int(r['n_moths'])}m / {int(r['n_blocks'])}b", va="center", fontsize=7.5, color=MUTED)
    ax.set_yticks(yo)
    ax.set_yticklabels([lbl for _, lbl in pres], fontsize=8)
    ax.margins(x=0.28)
    ax.set_xlabel("MW only minus Dark: Δcos(late − early)")
    ax.set_title("C. Cue-order & seed-mode confound audit", fontweight="bold", loc="left")

    # Panel D: Residual circular autocorrelation (lags 1, 2, 3)
    ax = axes[1, 1]
    ax.axhline(0.0, color=RULE, ls="--", lw=0.8)
    if ac_tbl is not None and len(ac_tbl) > 0:
        m_list = list(ac_tbl["model"].unique())
        lags_u = sorted(ac_tbl["lag"].unique())
        offsets = np.linspace(-0.22, 0.22, max(len(m_list), 1))
        m_cols = [BLUE, AMBER, "#1b9e77", "#7570b3", "#e7298a", GREY]
        # Shaded typical null band from first model
        first_ac = ac_tbl[ac_tbl["model"] == m_list[0]].sort_values("lag")
        ax.fill_between(first_ac["lag"], first_ac["null_lo90"], first_ac["null_hi90"], color=GREY, alpha=0.22, label="90% shuffled null")
        for mi, mnm in enumerate(m_list):
            sub = ac_tbl[ac_tbl["model"] == mnm].sort_values("lag")
            ax.errorbar(
                sub["lag"] + offsets[mi], sub["mean"],
                yerr=[sub["mean"] - sub["lo90"], sub["hi90"] - sub["mean"]],
                fmt="o", color=m_cols[mi % len(m_cols)], capsize=2.5, lw=1.2, ms=4.5, label=mnm,
            )
        ax.set_xticks(lags_u)
        ax.set_xticklabels([f"Lag {int(l)}" for l in lags_u])
        ax.set_ylabel("Circular residual autocorrelation")
        ax.legend(fontsize=7.2, ncol=2, loc="upper right")
    ax.set_title("D. Within-session residual autocorrelation (lags 1–3)", fontweight="bold", loc="left")

    fig.suptitle(
        "Within-trial course-holding (2x2x2), cue-order confound audit & residual lag diagnostics",
        fontweight="bold", fontsize=11, y=0.99,
    )
    fig.tight_layout()
    save_fig(fig, PLOT_DIR, "14_within_trial_turn_and_order_audit")
    return audit_tbl


# ── 7. Main Execution Pipeline ────────────────────────────────────────────────

def run_pipeline(
    *,
    force_refit: bool = False,
    run_sensitivity: bool = True,
    run_complete_rslope: bool = True,
    run_bipolar_seq: bool = True,
    verify_raw_csv: bool = True,
    apply_auto_qc: bool = True,
    n_jobs: int = 15,
    sampler: str = "nutpie",
    loio_backend: str = "auto",
    loio_float32: bool = False,
    input_csv: str | Path | None = None,
    out_tag: str | None = None,
    selection_kwargs: dict[str, Any] | None = None,
) -> dict[str, Any]:
    global INPUT_CSV, PLOT_DIR, TABLE_DIR
    if input_csv is not None:
        INPUT_CSV = Path(input_csv)
    cache_prefix = f"py_vr_unwrap_{out_tag}" if out_tag else "py_vr_unwrap"
    if out_tag:
        PLOT_DIR = CACHE_DIR / "vr_plots" / f"unwrap_py_{out_tag}"
        TABLE_DIR = PLOT_DIR / "tables"

    apply_unwrap_style()
    PLOT_DIR.mkdir(parents=True, exist_ok=True)
    TABLE_DIR.mkdir(parents=True, exist_ok=True)

    env_tbl = record_environment(TABLE_DIR, SEED)
    if not INPUT_CSV.exists():
        raise FileNotFoundError(
            f"Missing {INPUT_CSV}. Run `Rscript R/vr_extract_trials.R` or `python python/vr_import_codex.py` first."
        )

    raw_trials = pd.read_csv(INPUT_CSV, low_memory=False)
    cue_all, _ = prepare_vr_cue_data(
        raw_trials, "mean_hdg_b5", apply_qc=False, selection_kwargs=selection_kwargs
    )
    df_qc, filter_tag = prepare_vr_cue_data(
        raw_trials, "mean_hdg_b5", apply_qc=apply_auto_qc, selection_kwargs=selection_kwargs
    )
    if len(df_qc) == 0:
        raise ValueError("Zero trials remain after filtering! Check your --dates/--animals/--trials/--include-csv.")

    if verify_raw_csv:
        src_pref = (selection_kwargs or {}).get("source_dir")
        verify_raw_angle_convention(df_qc, resolve_raw_vr_dir(preferred=src_pref, experiment="milkyway"))

    design = build_design_and_bipolar_tables(cue_all, df_qc)
    plot_raw_data_figures(df_qc, design)
    run_prior_predictive(df_qc)

    d_hash = dataframe_hash(
        df_qc,
        ["animal_id", "session_id", "condition", "y_ret", "y_world", "y_axial", "trial_order_z", "vr_c"],
    )

    # Core model suite: (name, target_accept, seed_offset, draws, tune)
    core_specs = [
        ("B_full",       0.96,          140, 3000,  2500),
        ("B_main",       TARGET_ACCEPT, 11,  3000,  2000),
        ("B_rslope",     0.96,          140, DRAWS, 2500),
        ("B_tod",        TARGET_ACCEPT, 12,  3000,  2000),
        ("B_base",       TARGET_ACCEPT, 151, DRAWS, TUNE),
        ("A_simp",       TARGET_ACCEPT, 20,  3000,  2000),
        ("A_base",       TARGET_ACCEPT, 152, 3000,  2000),
        ("A_axial",      TARGET_ACCEPT, 30,  DRAWS, TUNE),
        ("A_axial_base", TARGET_ACCEPT, 31,  DRAWS, TUNE),
    ]

    models: dict[str, bmb.Model] = {}
    idatas: dict[str, az.InferenceData] = {}
    y_cols: dict[str, str] = {}
    slope_map: dict[str, tuple[str, ...]] = {}
    diag_list: dict[str, dict[str, Any]] = {}

    # Run up to 3 models concurrently x 4 chains each (<= 12 cores, well within 15-core budget)
    from joblib import Parallel, delayed

    # On GPU samplers (numpyro/blackjax), run models sequentially so vectorized
    # chains saturate the single GPU without VRAM contention.
    n_concurrent = 1 if sampler in ("numpyro", "blackjax") else min(3, max(1, int(n_jobs) // CHAINS))
    cores_per_model = min(CHAINS, max(1, int(n_jobs) // n_concurrent))
    print(f"Fitting {len(core_specs)} core models (sampler={sampler}, {n_concurrent} concurrent x {cores_per_model} chains)...")

    if n_concurrent > 1:
        core_out = Parallel(n_jobs=n_concurrent, prefer="processes")(
            delayed(_fit_one_cue_worker)(
                nm, df_qc, d_hash, ta, soff, drw, tun, CHAINS, cores_per_model, force_refit, sampler, cache_prefix
            )
            for nm, ta, soff, drw, tun in core_specs
        )
    else:
        core_out = [
            _fit_one_cue_worker(nm, df_qc, d_hash, ta, soff, drw, tun, CHAINS, cores_per_model, force_refit, sampler, cache_prefix)
            for nm, ta, soff, drw, tun in core_specs
        ]

    for item in core_out:
        nm = item["name"]
        m, _, ycol, slopes = build_cue_model(nm, df_qc)
        models[nm] = m
        idatas[nm] = az.from_netcdf(CACHE_DIR / f"{cache_prefix}_{nm}.nc")
        y_cols[nm] = ycol
        slope_map[nm] = slopes
        diag_list[nm] = item["diag"]

    # Within-Trial Course-Holding Suite (D_turn, D_turn_axial, D_turn_base) on both_ok trials
    turn_models, turn_idatas, turn_loos, turn_loio = {}, {}, {}, {}
    df_turn = pd.DataFrame()
    if "y_turn" in df_qc.columns:
        t_mask = np.isfinite(df_qc["y_turn"])
        if "both_ok" in df_qc.columns:
            t_mask = t_mask & df_qc["both_ok"].astype(bool)
        df_turn = df_qc.loc[t_mask].copy().reset_index(drop=True)
        df_turn["animal_id"] = pd.Categorical(df_turn["animal_id"].astype(str))
        df_turn["session_id"] = pd.Categorical(df_turn["session_id"].astype(str))
    if len(df_turn) >= 30:
        turn_hash = dataframe_hash(
            df_turn, ["animal_id", "session_id", "condition", "y_turn", "y_turn_axial", "trial_order_z", "vr_c"]
        )
        turn_specs = [
            ("D_turn", 0.96, 170, DRAWS, 2000),
            ("D_turn_axial", TARGET_ACCEPT, 71, DRAWS, TUNE),
            ("D_turn_base", TARGET_ACCEPT, 72, DRAWS, TUNE),
        ]
        print(f"Fitting {len(turn_specs)} within-trial holding models on {len(df_turn)} both-half trials...")
        if n_concurrent > 1:
            turn_out = Parallel(n_jobs=min(n_concurrent, len(turn_specs)), prefer="processes")(
                delayed(_fit_one_cue_worker)(
                    nm, df_turn, turn_hash, ta, soff, drw, tun, CHAINS, cores_per_model, force_refit, sampler, cache_prefix
                )
                for nm, ta, soff, drw, tun in turn_specs
            )
        else:
            turn_out = [
                _fit_one_cue_worker(nm, df_turn, turn_hash, ta, soff, drw, tun, CHAINS, cores_per_model, force_refit, sampler, cache_prefix)
                for nm, ta, soff, drw, tun in turn_specs
            ]
        for item in turn_out:
            nm = item["name"]
            tm, _, ty, tslopes = build_cue_model(nm, df_turn)
            tid = az.from_netcdf(CACHE_DIR / f"{cache_prefix}_{nm}.nc")
            turn_models[nm] = tm
            turn_idatas[nm] = tid
            diag_list[nm] = item["diag"]
            if diag_list[nm]["summary"]["gate_pass"]:
                turn_loos[nm] = compute_trial_loo(
                    tid, tm, ty, nm,
                    cache_path=CACHE_DIR / f"{cache_prefix}_loo_{nm}_{turn_hash}.pkl",
                    force=force_refit,
                )
                turn_loio[nm] = compute_loio_vonmises(
                    tid, tm, df_turn, ty, nm,
                    group_col="animal_id", session_col="session_id",
                    strat_col="condition", strat_levels=COND_LEVELS,
                    slope_cols=tslopes, n_nodes=7, method="adaptive",
                    cache_path=CACHE_DIR / f"{cache_prefix}_loio_{nm}_{turn_hash}.pkl",
                    force=force_refit, n_jobs=n_jobs,
                    backend=loio_backend, float32=loio_float32,
                )

    # Sequential 0-deg / 180-deg Bipolar Bearing Maintenance Suite (on trials with a prior valid trial)
    seq_models, seq_idatas, seq_loos, seq_loio = {}, {}, {}, {}
    df_seq = df_qc[np.isfinite(df_qc["y_seq_axial"])].copy().reset_index(drop=True)
    df_seq["animal_id"] = pd.Categorical(df_seq["animal_id"].astype(str))
    df_seq["session_id"] = pd.Categorical(df_seq["session_id"].astype(str))
    if run_bipolar_seq and len(df_seq) >= 30:
        seq_hash = dataframe_hash(
            df_seq, ["animal_id", "session_id", "condition", "y_seq_axial", "trial_order_z", "vr_c"]
        )
        seq_specs = [
            ("C_seq_axial", TARGET_ACCEPT, 60),
            ("C_seq_order", TARGET_ACCEPT, 61),
            ("C_seq_axial_base", TARGET_ACCEPT, 62),
        ]
        if n_concurrent > 1:
            seq_out = Parallel(n_jobs=min(n_concurrent, len(seq_specs)), prefer="processes")(
                delayed(_fit_one_cue_worker)(
                    nm, df_seq, seq_hash, ta, soff, DRAWS, TUNE, CHAINS, cores_per_model, force_refit, sampler, cache_prefix
                )
                for nm, ta, soff in seq_specs
            )
        else:
            seq_out = [
                _fit_one_cue_worker(nm, df_seq, seq_hash, ta, soff, DRAWS, TUNE, CHAINS, cores_per_model, force_refit, sampler, cache_prefix)
                for nm, ta, soff in seq_specs
            ]
        for item in seq_out:
            nm = item["name"]
            sm, _, sy, sslopes = build_cue_model(nm, df_seq)
            sid = az.from_netcdf(CACHE_DIR / f"{cache_prefix}_{nm}.nc")
            seq_models[nm] = sm
            seq_idatas[nm] = sid
            diag_list[nm] = item["diag"]
            if diag_list[nm]["summary"]["gate_pass"]:
                seq_loos[nm] = compute_trial_loo(
                    sid, sm, sy, nm,
                    cache_path=CACHE_DIR / f"{cache_prefix}_loo_{nm}_{seq_hash}.pkl",
                    force=force_refit,
                )
                seq_loio[nm] = compute_loio_vonmises(
                    sid, sm, df_seq, sy, nm,
                    group_col="animal_id", session_col="session_id",
                    strat_col="condition", strat_levels=COND_LEVELS,
                    slope_cols=sslopes, n_nodes=7, method="adaptive",
                    cache_path=CACHE_DIR / f"{cache_prefix}_loio_{nm}_{seq_hash}.pkl",
                    force=force_refit, n_jobs=n_jobs,
                    backend=loio_backend, float32=loio_float32,
                )

    diag_tbl = pd.DataFrame([d["summary"] for d in diag_list.values()])
    diag_tbl.to_csv(TABLE_DIR / "02_mcmc_diagnostics.csv", index=False)

    # Hard gate enforcement on primary models
    for nm in ["B_full", "B_main", "B_base", "A_simp", "A_base"]:
        if not diag_list[nm]["summary"]["gate_pass"]:
            raise RuntimeError(f"Primary model {nm} failed convergence gates!")

    # Trial-level PSIS-LOO (put B_rslope last so all 1D adaptive LOIOs cache first)
    loo_names = [
        nm
        for nm in ["B_full", "B_main", "B_tod", "B_base", "A_simp", "A_base", "A_axial", "A_axial_base", "B_rslope"]
        if diag_list[nm]["summary"]["gate_pass"]
    ]
    loos = {
        nm: compute_trial_loo(
            idatas[nm], models[nm], y_cols[nm], nm,
            cache_path=CACHE_DIR / f"{cache_prefix}_loo_{nm}_{d_hash}.pkl",
            force=force_refit,
        )
        for nm in loo_names
    }
    loo_cmp = compare_trial_loo(loos, family="vonmises")
    if turn_loos:
        loo_cmp = pd.concat([loo_cmp, compare_trial_loo(turn_loos, family="vonmises_within_turn")], ignore_index=True)
    if seq_loos:
        loo_cmp = pd.concat([loo_cmp, compare_trial_loo(seq_loos, family="vonmises_seq_bipolar")], ignore_index=True)
    loo_cmp.to_csv(TABLE_DIR / "03_loo_comparison.csv", index=False)
    print("\nTrial-level PSIS-LOO comparison:\n", loo_cmp.to_string(index=False))

    # Adaptive Individual-level PSIS-LOIO (unwrap PR #227/#234/#239, up to 15 cores)
    print(
        f"\nComputing Adaptive Individual PSIS-LOIO (unwrap PR #227/#234/#239, "
        f"backend={loio_backend}, up to {n_jobs} cores)..."
    )
    loio_res = {}
    for nm in loo_names:
        slopes = slope_map[nm]
        n_nodes = 3 if len(slopes) >= 3 else (5 if len(slopes) >= 1 else 7)
        loio_res[nm] = compute_loio_vonmises(
            idatas[nm], models[nm], df_qc, y_cols[nm], nm,
            group_col="animal_id", session_col="session_id",
            strat_col="condition", strat_levels=COND_LEVELS,
            slope_cols=slopes, n_nodes=n_nodes, method="adaptive",
            cache_path=CACHE_DIR / f"{cache_prefix}_loio_{nm}_{d_hash}.pkl",
            force=force_refit, n_jobs=n_jobs,
            backend=loio_backend, float32=loio_float32,
        )
    loio_cmp = compare_loio_dict(loio_res, family="vonmises")
    if turn_loio:
        loio_cmp = pd.concat([loio_cmp, compare_loio_dict(turn_loio, family="vonmises_within_turn")], ignore_index=True)
    if seq_loio:
        loio_cmp = pd.concat([loio_cmp, compare_loio_dict(seq_loio, family="vonmises_seq_bipolar")], ignore_index=True)
    loio_cmp.to_csv(TABLE_DIR / "03b_loio_comparison.csv", index=False)
    print("\nAdaptive Individual PSIS-LOIO comparison:\n", loio_cmp.to_string(index=False))

    def pair_diff(ra: dict, rb: dict, lbl: str) -> dict:
        d = ra["elpd_i"] - rb["elpd_i"]
        se = float(np.sqrt(len(d) * np.var(d, ddof=1)))
        return {
            "comparison": lbl,
            "delta_elpd": float(d.sum()), "se_delta": se,
            "z_score": float(d.sum() / se) if se > 0 else np.nan,
            "n_anim_better": int(np.sum(d > 0)), "n_anim_total": int(len(d)),
        }

    pair_rows = [
        pair_diff(loio_res["B_full"], loio_res["B_base"], "LOIO: B_full - B_base (cues vs no-cue)"),
        pair_diff(loio_res["B_main"], loio_res["B_base"], "LOIO: B_main - B_base (main cues vs no-cue)"),
        pair_diff(loio_res["B_full"], loio_res["B_main"], "LOIO: B_full - B_main (interactions vs main)"),
        pair_diff(loio_res["A_simp"], loio_res["A_base"], "LOIO: A_simp - A_base (world cues vs no-cue)"),
        pair_diff(loio_res["B_full"], loio_res["A_simp"], "LOIO: B_full - A_simp (retention vs world-frame)"),
        pair_diff(loio_res["B_base"], loio_res["A_base"], "LOIO: B_base - A_base (baseline retention vs world)"),
    ]
    if "B_tod" in loio_res:
        pair_rows.append(pair_diff(loio_res["B_tod"], loio_res["B_full"], "LOIO: B_tod - B_full (time-of-day)"))
    if "B_rslope" in loio_res:
        pair_rows.insert(0, pair_diff(loio_res["B_rslope"], loio_res["B_base"], "LOIO: B_rslope - B_base (random slopes vs no-cue)"))
        pair_rows.insert(1, pair_diff(loio_res["B_rslope"], loio_res["B_full"], "LOIO: B_rslope - B_full (random slopes vs RI)"))
    if "A_axial" in loio_res and "A_axial_base" in loio_res:
        pair_rows.append(pair_diff(loio_res["A_axial"], loio_res["A_axial_base"], "LOIO: A_axial - A_axial_base (180-deg axial cues vs no-cue)"))
    if "D_turn" in turn_loio and "D_turn_base" in turn_loio:
        pair_rows.append(pair_diff(turn_loio["D_turn"], turn_loio["D_turn_base"], "LOIO: D_turn - D_turn_base (within-trial cues vs no-cue)"))
    if "C_seq_axial" in seq_loio and "C_seq_axial_base" in seq_loio:
        pair_rows.append(pair_diff(seq_loio["C_seq_axial"], seq_loio["C_seq_axial_base"], "LOIO: C_seq_axial - C_seq_axial_base (0/180-deg sequential cues vs no-cue)"))
    if "C_seq_order" in seq_loio and "C_seq_axial" in seq_loio:
        pair_rows.append(pair_diff(seq_loio["C_seq_order"], seq_loio["C_seq_axial"], "LOIO: C_seq_order - C_seq_axial (trial_order x MilkyWay)"))

    loio_pair = pd.DataFrame(pair_rows)
    loio_pair.to_csv(TABLE_DIR / "03c_loio_paired_contrasts.csv", index=False)

    # Condition-stratified paired ELPD
    def strat_trial(la: dict, lb: dict, lbl: str) -> pd.DataFrame:
        d = la["elpd_i"] - lb["elpd_i"]
        tmp = pd.DataFrame({"condition": df_qc["condition"].astype(str), "animal_id": df_qc["animal_id"].astype(str), "d": d})
        rows = []
        for c in COND_LEVELS:
            sub = tmp[tmp["condition"] == c]
            if len(sub) < 2:
                continue
            da = sub.groupby("animal_id")["d"].sum()
            se_t = float(np.sqrt(len(sub) * np.var(sub["d"], ddof=1)))
            se_a = float(np.sqrt(len(da) * np.var(da, ddof=1))) if len(da) > 1 else np.nan
            rows.append(
                {
                    "condition": c, "comparison": lbl, "level": "Trial PSIS-LOO",
                    "n_trials": int(len(sub)), "delta_elpd": float(sub["d"].sum()), "se_delta": se_t,
                    "mean_delta_per_trial": float(sub["d"].mean()), "n_anim": int(len(da)),
                    "se_anim_clust": se_a, "n_anim_better": int((da > 0).sum()),
                    "z_score": float(sub["d"].sum() / se_t) if se_t > 0 else np.nan,
                    "z_anim_clust": float(sub["d"].sum() / se_a) if (np.isfinite(se_a) and se_a > 0) else np.nan,
                }
            )
        return pd.DataFrame(rows)

    def strat_loio(ra: dict, rb: dict, lbl: str) -> pd.DataFrame:
        rows = []
        for c in COND_LEVELS:
            va = ra["elpd_ic"][c].to_numpy()
            vb = rb["elpd_ic"][c].to_numpy()
            ok = np.isfinite(va) & np.isfinite(vb)
            d = va[ok] - vb[ok]
            if len(d) < 2:
                continue
            n_tr = int((df_qc["condition"].astype(str) == c).sum())
            se = float(np.sqrt(len(d) * np.var(d, ddof=1)))
            rows.append(
                {
                    "condition": c, "comparison": lbl, "level": "Individual PSIS-LOIO",
                    "n_trials": n_tr, "delta_elpd": float(d.sum()), "se_delta": se,
                    "mean_delta_per_trial": float(d.sum() / max(n_tr, 1)), "n_anim": int(len(d)),
                    "se_anim_clust": se, "n_anim_better": int((d > 0).sum()),
                    "z_score": float(d.sum() / se) if se > 0 else np.nan,
                    "z_anim_clust": float(d.sum() / se) if se > 0 else np.nan,
                }
            )
        return pd.DataFrame(rows)

    strat_tbl = pd.concat(
        [
            strat_trial(loos["B_full"], loos["B_base"], "B_full - B_base"),
            strat_trial(loos["B_main"], loos["B_base"], "B_main - B_base"),
            strat_trial(loos["B_full"], loos["B_main"], "B_full - B_main"),
            strat_trial(loos["A_simp"], loos["A_base"], "A_simp - A_base"),
            strat_loio(loio_res["B_full"], loio_res["B_base"], "B_full - B_base"),
            strat_loio(loio_res["B_main"], loio_res["B_base"], "B_main - B_base"),
            strat_loio(loio_res["B_full"], loio_res["B_main"], "B_full - B_main"),
            strat_loio(loio_res["A_simp"], loio_res["A_base"], "A_simp - A_base"),
        ],
        ignore_index=True,
    )
    strat_tbl.to_csv(TABLE_DIR / "03d_elpd_stratified_by_condition.csv", index=False)

    # Residual circular autocorrelation diagnostics (lags 1, 2, 3)
    ac_parts = [
        compute_circular_residual_autocorrelation(idatas["B_full"], models["B_full"], df_qc, "y_ret", "B_full"),
        compute_circular_residual_autocorrelation(idatas["A_simp"], models["A_simp"], df_qc, "y_world", "A_simp"),
    ]
    if "A_axial" in idatas and diag_list["A_axial"]["summary"]["gate_pass"]:
        ac_parts.append(compute_circular_residual_autocorrelation(idatas["A_axial"], models["A_axial"], df_qc, "y_axial", "A_axial"))
    if "D_turn" in turn_idatas and diag_list["D_turn"]["summary"]["gate_pass"]:
        ac_parts.append(compute_circular_residual_autocorrelation(turn_idatas["D_turn"], turn_models["D_turn"], df_turn, "y_turn", "D_turn"))
    if "D_turn_axial" in turn_idatas and diag_list["D_turn_axial"]["summary"]["gate_pass"]:
        ac_parts.append(compute_circular_residual_autocorrelation(turn_idatas["D_turn_axial"], turn_models["D_turn_axial"], df_turn, "y_turn_axial", "D_turn_axial"))
    if "C_seq_axial" in seq_idatas and diag_list["C_seq_axial"]["summary"]["gate_pass"]:
        ac_parts.append(compute_circular_residual_autocorrelation(seq_idatas["C_seq_axial"], seq_models["C_seq_axial"], df_seq, "y_seq_axial", "C_seq_axial"))
    ac_tbl = pd.concat(ac_parts, ignore_index=True)
    ac_tbl.to_csv(TABLE_DIR / "02b_residual_autocorrelation.csv", index=False)
    print("\nResidual circular autocorrelation (lags 1-3):\n", ac_tbl[["model", "lag", "pairs", "mean", "lo90", "hi90", "null_hi90", "exceeds_null90"]].round(4).to_string(index=False))

    # PPCs & Posterior Summaries
    ppc_B = run_ppc(idatas["B_full"], models["B_full"], df_qc["y_ret"].to_numpy(), df_qc,
                    "Model B_full (Heading Retention, 2x2x2)", "06_ppc_model_B_retention")
    ppc_A = run_ppc(idatas["A_simp"], models["A_simp"], df_qc["y_world"].to_numpy(), df_qc,
                    "Model A_simp (World-Frame Heading, 2x2x2 kappa)", "07_ppc_model_A_world")
    if "D_turn" in turn_idatas and diag_list["D_turn"]["summary"]["gate_pass"]:
        run_ppc(turn_idatas["D_turn"], turn_models["D_turn"], df_turn["y_turn"].to_numpy(), df_turn,
                "Model D_turn (Within-Trial Late-Early, 2x2x2)", "07b_ppc_model_D_turn")

    res_B = summarise_posteriors(idatas["B_full"], models["B_full"], df_qc, "Model B_full (Heading Retention)")
    res_A = summarise_posteriors(idatas["A_simp"], models["A_simp"], df_qc, "Model A_simp (World-Frame)")
    res_A_ax = (
        summarise_posteriors(idatas["A_axial"], models["A_axial"], df_qc, "Model A_axial (World 180-deg Axial)", axial=True)
        if diag_list["A_axial"]["summary"]["gate_pass"]
        else None
    )
    res_C_seq = (
        summarise_posteriors(seq_idatas["C_seq_axial"], seq_models["C_seq_axial"], df_seq, "Model C_seq_axial (0/180-deg Sequential)", axial=True)
        if ("C_seq_axial" in seq_idatas and diag_list["C_seq_axial"]["summary"]["gate_pass"])
        else None
    )
    res_D_turn = (
        summarise_posteriors(turn_idatas["D_turn"], turn_models["D_turn"], df_turn, "Model D_turn (Within-Trial Late-Early)")
        if ("D_turn" in turn_idatas and diag_list["D_turn"]["summary"]["gate_pass"])
        else None
    )
    res_D_turn_ax = (
        summarise_posteriors(turn_idatas["D_turn_axial"], turn_models["D_turn_axial"], df_turn, "Model D_turn_axial (Within-Trial 180-deg Axial)", axial=True)
        if ("D_turn_axial" in turn_idatas and diag_list["D_turn_axial"]["summary"]["gate_pass"])
        else None
    )

    all_res = [r for r in [res_B, res_A, res_A_ax, res_C_seq, res_D_turn, res_D_turn_ax] if r is not None]
    pd.concat([r["cond"] for r in all_res], ignore_index=True).to_csv(TABLE_DIR / "04_predicted_conditions.csv", index=False)
    pd.concat([r["contrasts"] for r in all_res], ignore_index=True).to_csv(TABLE_DIR / "05_contrasts_kappa_mu.csv", index=False)
    pd.concat([r["interactions"] for r in all_res], ignore_index=True).to_csv(TABLE_DIR / "06_factorial_interactions.csv", index=False)
    pd.concat([r["animals"] for r in all_res], ignore_index=True).to_csv(TABLE_DIR / "07_animal_directions.csv", index=False)

    if res_A_ax is not None or res_C_seq is not None or res_D_turn_ax is not None:
        b_conts = [r["contrasts"] for r in [res_A_ax, res_C_seq, res_D_turn_ax] if r is not None]
        pd.concat(b_conts, ignore_index=True).to_csv(TABLE_DIR / "05b_bipolar_axial_contrasts.csv", index=False)

    plot_result_figures(res_B, res_A, res_A_ax, res_C_seq, loos, loio_res, loio_pair, strat_tbl, df_qc)
    run_order_and_seed_audit(df_qc, res_D_turn, res_D_turn_ax, ac_tbl)

    # Optional Sensitivity Suite (including trial_order >= 3 post-decision subset!)
    sens_tbl = None
    if run_sensitivity:
        print("\nRunning Sensitivity Suite...")
        sens_specs = [
            ("B_qc90", "QC90 (fly >= 0.90)", prepare_vr_cue_data(raw_trials, "mean_hdg_b5", 0.90, 2, 20.0, True, selection_kwargs=selection_kwargs)[0], 13),
            ("B_qc75", "QC75 (fly >= 0.75)", prepare_vr_cue_data(raw_trials, "mean_hdg_b5", 0.75, 2, 20.0, True, selection_kwargs=selection_kwargs)[0], 14),
            ("B_tr3",  "Trial order >= 3",   prepare_vr_cue_data(raw_trials, "mean_hdg_b5", 0.90, 2, 20.0, apply_auto_qc, selection_kwargs={**(selection_kwargs or {}), "min_session_trial": 3})[0], 18),
        ]
        if "late_bearing" in raw_trials.columns:
            sens_specs.append(("B_late", "Second half (late)", prepare_vr_cue_data(raw_trials, "late_bearing", 0.90, 2, 20.0, apply_auto_qc, selection_kwargs=selection_kwargs)[0], 19))
        if "mean_hdg_b0" in raw_trials.columns:
            sens_specs.extend([
                ("B_b0",   "0 s burn-in",        prepare_vr_cue_data(raw_trials, "mean_hdg_b0", 0.90, 2, 20.0, True, selection_kwargs=selection_kwargs)[0], 15),
                ("B_b10",  "10 s burn-in",       prepare_vr_cue_data(raw_trials, "mean_hdg_b10", 0.90, 2, 20.0, True, selection_kwargs=selection_kwargs)[0], 16),
                ("B_b15",  "15 s burn-in",       prepare_vr_cue_data(raw_trials, "mean_hdg_b15", 0.90, 2, 20.0, True, selection_kwargs=selection_kwargs)[0], 17),
            ])
        s_diags = []
        s_conts = [res_B["contrasts"].assign(spec="Primary")]
        for snm, slbl, sdf, soff in sens_specs:
            if len(sdf) < 20:
                continue
            shash = dataframe_hash(sdf, ["animal_id", "session_id", "condition", "y_ret", "trial_order_z", "vr_c"])
            sm, scirc, _, _ = build_cue_model("B_full", sdf)
            sid = fit_or_load_bambi(
                snm, sm, cache_dir=CACHE_DIR, prefix=cache_prefix, data_hash=shash,
                seed=SEED + soff, draws=DRAWS, tune=TUNE, chains=CHAINS, cores=CORES_MCMC,
                target_accept=TARGET_ACCEPT, sampler=sampler, force_refit=force_refit,
            )
            sdg = check_gates(sid, snm, circ_var_names=scirc, family="vonmises")
            s_diags.append(sdg["summary"])
            if sdg["summary"]["gate_pass"]:
                ps = summarise_posteriors(sid, sm, sdf, slbl)
                s_conts.append(ps["contrasts"].assign(spec=slbl))
        pd.DataFrame(s_diags).to_csv(TABLE_DIR / "08_sensitivity_diagnostics.csv", index=False)
        sens_tbl = pd.concat(s_conts, ignore_index=True)
        sens_tbl.to_csv(TABLE_DIR / "08_sensitivity_contrasts.csv", index=False)

        spec_ord = [
            "Primary", "QC90 (fly >= 0.90)", "QC75 (fly >= 0.75)", "Second half (late)",
            "0 s burn-in", "10 s burn-in", "15 s burn-in", "Trial order >= 3",
        ]
        present = [s for s in spec_ord if s in sens_tbl["spec"].unique()]
        show_c = ["S - None", "LSM - None", "L - None", "M - None", "SM - S", "LS - S", "LSM - SM"]
        fig, axes = plt.subplots(2, 4, figsize=(11.2, 5.8), sharey=True)
        y_s = np.arange(len(present))[::-1]
        for idx, cnm in enumerate(show_c):
            ax = axes[idx // 4, idx % 4]
            ax.axvline(0.0, color=RULE, ls="--", lw=0.7)
            sub = sens_tbl[sens_tbl["contrast"] == cnm].set_index("spec").reindex(present).reset_index()
            for j, r in sub.iterrows():
                col = BLUE if r["spec"] == "Primary" else GREY
                ax.errorbar(
                    r["dkappa"], y_s[j],
                    xerr=[[r["dkappa"] - r["dkappa_lo90"]], [r["dkappa_hi90"] - r["dkappa"]]],
                    fmt="o", color=col, capsize=2.5, lw=1.3, ms=4.5,
                )
            ax.set_yticks(y_s)
            ax.set_yticklabels(present, fontsize=7.6)
            ax.set_title(cnm, fontweight="bold")
        axes[1, 3].axis("off")
        fig.supxlabel("Δκ (90% HDI)")
        fig.suptitle(
            "Sensitivity analysis: heading-retention concentration contrasts across QC, burn-in & trial order",
            fontweight="bold", fontsize=10.5, y=0.99,
        )
        fig.tight_layout()
        save_fig(fig, PLOT_DIR, "11_sensitivity_qc_burnin")

    # Complete-Design Random-Slope Suite
    c22_out = None
    if run_complete_rslope:
        n_cond_anim = df_qc.groupby("animal_id", observed=True)["condition"].nunique()
        comp_ids = n_cond_anim[n_cond_anim == len(COND_LEVELS)].index
        df_c22 = df_qc[df_qc["animal_id"].isin(comp_ids)].copy().reset_index(drop=True)
        if len(df_c22) >= 24 and df_c22["animal_id"].nunique() >= 3:
            df_c22["animal_id"] = pd.Categorical(df_c22["animal_id"].astype(str))
            df_c22["session_id"] = pd.Categorical(df_c22["session_id"].astype(str))
            sto = df_c22["session_trial_order"].to_numpy(float)
            df_c22["trial_order_z"] = (sto - np.nanmean(sto)) / np.nanstd(sto, ddof=1)
            print(
                f"\nRunning v2 Complete-Design Random-Slope Suite: {len(df_c22)} trials | "
                f"{df_c22['animal_id'].nunique()} complete moths | {df_c22['session_id'].nunique()} sessions"
            )
            c22_hash = dataframe_hash(
                df_c22, ["animal_id", "session_id", "condition", "y_ret", "y_world", "trial_order_z", "vr_c"]
            )
            c22_specs = [
                ("B_full_rs_c22", 0.94, 201),
                ("B_main_rs_c22", 0.94, 202),
                ("B_full_ri_c22", 0.92, 203),
                ("B_main_ri_c22", 0.92, 204),
                ("B_base_c22",    0.92, 205),
                ("A_simp_rs_c22", 0.94, 206),
                ("A_base_c22",    0.92, 207),
            ]
            c22_diags = []
            c22_loio = {}
            for nm, ta, soff in c22_specs:
                cm, ccirc, cy, cslopes = build_cue_model(nm, df_c22)
                cid = fit_or_load_bambi(
                    nm, cm, cache_dir=CACHE_DIR, prefix=cache_prefix, data_hash=c22_hash,
                    seed=SEED + soff, draws=DRAWS, tune=TUNE, chains=CHAINS, cores=CORES_MCMC,
                    target_accept=ta, sampler=sampler, force_refit=force_refit,
                )
                cdg = check_gates(cid, nm, circ_var_names=ccirc, family="vonmises")
                c22_diags.append(cdg["summary"])
                if cdg["summary"]["gate_pass"]:
                    c22_loio[nm] = compute_loio_vonmises(
                        cid, cm, df_c22, cy, nm,
                        group_col="animal_id", session_col="session_id",
                        slope_cols=cslopes,
                        n_nodes=3 if len(cslopes) >= 3 else (5 if len(cslopes) >= 1 else 7),
                        method="adaptive",
                        cache_path=CACHE_DIR / f"{cache_prefix}_loio_{nm}_{c22_hash}.pkl",
                        force=force_refit, n_jobs=n_jobs,
                        backend=loio_backend, float32=loio_float32,
                    )
            c22_diag_tbl = pd.DataFrame(c22_diags)
            c22_diag_tbl.to_csv(TABLE_DIR / "02_mcmc_diagnostics_c22.csv", index=False)
            if c22_loio:
                c22_loio_cmp = compare_loio_dict(c22_loio, family="vonmises")
                c22_loio_cmp.to_csv(TABLE_DIR / "03e_loio_comparison_c22.csv", index=False)
                print("\nComplete-Design Adaptive PSIS-LOIO comparison:\n", c22_loio_cmp.to_string(index=False))
            c22_out = {"diagnostics": c22_diag_tbl, "loio": c22_loio}

    print(f"\nPython vr_unwrap_heading pipeline complete [{filter_tag}]. Figures in {PLOT_DIR} | Tables in {TABLE_DIR}")
    return {
        "env": env_tbl,
        "design": design,
        "diagnostics": diag_tbl,
        "loo": loo_cmp,
        "loio": loio_cmp,
        "ppc_B": ppc_B,
        "ppc_A": ppc_A,
        "res_B": res_B,
        "res_A": res_A,
        "res_A_axial": res_A_ax,
        "res_C_seq": res_C_seq,
        "sensitivity": sens_tbl,
        "complete_rslope": c22_out,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Python unwrap VR 2x2x2 visual cue orientation pipeline.")
    parser.add_argument("--force-refit", action="store_true", help="Ignore cached NetCDF fits and LOIO caches.")
    parser.add_argument("--skip-sensitivity", action="store_true", help="Skip QC75/No-QC/burn-in/trial-order sensitivity refits.")
    parser.add_argument("--skip-complete-rslope", action="store_true", help="Skip v2 complete-design random-slope suite.")
    parser.add_argument("--skip-bipolar-seq", action="store_true", help="Skip sequential 0/180-deg bipolar models.")
    parser.add_argument("--skip-raw-verify", action="store_true", help="Skip raw CSV angle convention spot-check.")
    parser.add_argument(
        "--milkyway-dir-only",
        action="store_true",
        help="Restrict sessions to folders inside Jaman/Milkyway.",
    )
    add_selection_cli_args(parser)
    args = parser.parse_args()

    source_dir = args.source_dir
    if args.milkyway_dir_only and source_dir is None:
        mw = resolve_raw_vr_dir(experiment="milkyway")
        if mw is None or mw.name.lower() != "milkyway":
            raise FileNotFoundError("Could not locate 2026Season/Jaman/Milkyway directory.")
        source_dir = str(mw)

    sel_kw = dict(
        dates=args.dates,
        animals=args.animals,
        sessions=args.sessions,
        trials=args.trials,
        min_session_trial=args.min_session_trial,
        max_session_trial=args.max_session_trial,
        include_csv=args.include_csv,
        source_dir=source_dir,
    )

    run_pipeline(
        force_refit=args.force_refit,
        run_sensitivity=not args.skip_sensitivity,
        run_complete_rslope=not args.skip_complete_rslope,
        run_bipolar_seq=not args.skip_bipolar_seq,
        verify_raw_csv=not args.skip_raw_verify,
        apply_auto_qc=not args.no_auto_qc,
        n_jobs=args.cores,
        sampler=args.sampler,
        loio_backend=args.loio_backend,
        loio_float32=args.loio_float32,
        input_csv=args.input_csv,
        out_tag=args.out_tag,
        selection_kwargs=sel_kw,
    )


if __name__ == "__main__":
    main()
