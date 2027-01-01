"""Bayesian straightness & circular orientation analysis of Death's-head hawkmoth
(Acherontia atropos) altitude (AGL) VR experiments over Col de Jaman.

Python implementation using Bambi >= 0.22 + PyMC >= 6.3 + nutpie + the latest
`jgraving/unwrap` framework (PR #227/#234 adaptive-quadrature PSIS-LOIO with
concentration random slopes + PR #239 optional JAX LOIO backend + PR #245
chunked `graph_log_likelihood`).

Two complementary hierarchical model families on complete-design moths
(individuals experiencing all 3 AGL levels under QC90):
  * Family 1 (Within-trial path straightness):
      Hierarchical Beta regression on scalar R_rot_b5 in (0, 1) with animal
      random intercepts & slopes (1 + agl100 + agl1000 | animal_id) +
      (1 | session_id) on logit-mean and AGL-varying precision log(phi).
  * Family 2 (Across-trial circular orientation via `unwrap`):
      von Mises regression (identity mu, softplus kappa, circular VonMises
      animal random intercept on mu, non-centered Normal random intercepts &
      slopes on kappa) for:
        - Model B (Heading Retention / Menotaxis): y_ret = wrap(mean_hdg_b5 - start)
        - Model A (World-Frame Compass Heading):   y_world = wrap(mean_hdg_b5)

Usage (from repository root DeathsheadMigration/):
  .venv/Scripts/python.exe python/vr_agl_straightness.py
  .venv/Scripts/python.exe python/vr_agl_straightness.py --force-refit
"""

from __future__ import annotations

import argparse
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
from scipy.stats import chi2_contingency

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from vr_unwrap_common import (  # noqa: E402
    AGL_COLS,
    AGL_LEVELS,
    AMBER,
    BAMBI_LINKS,
    BLUE,
    DATA,
    GREY,
    INK,
    MUTED,
    RIM_RING,
    RULE,
    A_of_kappa,
    CircularUniformPrior,
    apply_selection_filter,
    apply_unwrap_style,
    add_selection_cli_args,
    check_gates,
    circ_mean_rad,
    compare_loio_dict,
    compare_trial_loo,
    compute_circular_residual_autocorrelation,
    compute_loio_beta,
    compute_loio_vonmises,
    compute_trial_loo,
    dataframe_hash,
    deg2rad_wrap,
    fit_or_load_bambi,
    interval_row,
    inverse_softplus,
    rad2deg_180,
    rayleigh_p,
    record_environment,
    resultant,
    ring_axes,
    ring_curve,
    save_fig,
    von_mises_kde,
    wrap_pi,
)

# ── 0. Configuration ──────────────────────────────────────────────────────────

INPUT_CSV = Path("cache/vr_trials_summary.csv")
CACHE_DIR = Path("cache")
PLOT_DIR = CACHE_DIR / "vr_plots" / "agl_py"
TABLE_DIR = PLOT_DIR / "tables"

SEED = 20261207
CHAINS = 4
CORES = 4
DRAWS = 1500
TUNE = 2000

MIN_PROP_FLYING = 0.90
MAX_FLIGHT_STOPS = 2
MIN_DURATION_SEC = 20.0

AGL_REGEX = re.compile(r"^01-night-sky-(10|100|1000)m\.json$")
DEFAULT_TERRAIN_SITE = "Jaman_Alpine"
TERRAIN_SITE_MAP: dict[str, str] = {}


# ── 1. Data Loading & Phase 1 Audit Figures ───────────────────────────────────

def prepare_agl_data(
    raw_df: pd.DataFrame,
    filter_complete_animals: bool = True,
    apply_auto_qc: bool = True,
    matched_triplets: bool = False,
    use_late_r: bool = False,
    selection_kwargs: dict[str, Any] | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, str]:
    d = raw_df.copy()
    d["cfg_base"] = d["config_file"].astype(str).map(lambda s: Path(s).name)
    m = d["cfg_base"].str.extract(AGL_REGEX)
    d = d.loc[m[0].notna()].copy()
    if "family" in d.columns:
        d = d.loc[d["family"].astype(str) == "AGL"].copy()
    d, filter_tag = apply_selection_filter(d, **(selection_kwargs or {}))
    m = d["cfg_base"].str.extract(AGL_REGEX)
    d["agl_m"] = m[0].astype(int)
    d["agl_f"] = pd.Categorical(
        d["agl_m"].astype(str) + "m", categories=AGL_LEVELS, ordered=True
    )
    d["agl100"] = (d["agl_m"] == 100).astype(int)
    d["agl1000"] = (d["agl_m"] == 1000).astype(int)
    d["log10_agl_c"] = np.log10(d["agl_m"].to_numpy(float)) - 2.0
    d["terrain_site"] = (
        d["source_folder"].astype(str).map(lambda s: TERRAIN_SITE_MAP.get(s, DEFAULT_TERRAIN_SITE))
    )
    d["vr_c"] = np.where(d["vr"].astype(str) == "VR2", 0.5, -0.5)
    d["y_world"] = deg2rad_wrap(d["mean_hdg_b5"].to_numpy(float))
    d["start_rad"] = deg2rad_wrap(d["start_heading_deg"].to_numpy(float))
    d["y_ret"] = wrap_pi(d["y_world"].to_numpy(float) - d["start_rad"].to_numpy(float))
    if "early_bearing" in d.columns and "late_bearing" in d.columns:
        er = deg2rad_wrap(pd.to_numeric(d["early_bearing"], errors="coerce").to_numpy(float))
        lr = deg2rad_wrap(pd.to_numeric(d["late_bearing"], errors="coerce").to_numpy(float))
        d["y_turn"] = wrap_pi(lr - er)
    d["pass_qc90"] = (
        d["prop_flying"].notna()
        & (d["prop_flying"] >= MIN_PROP_FLYING)
        & d["n_flight_stops"].notna()
        & (d["n_flight_stops"] <= MAX_FLIGHT_STOPS)
        & d["duration_sec"].notna()
        & (d["duration_sec"] >= MIN_DURATION_SEC)
    )
    d["is_placeholder"] = d["animal_id"].astype(str).str.contains(":VR", regex=False)

    # Guard Beta response strictly inside (0, 1)
    r_src = d["late_R"].to_numpy(float) if (use_late_r and "late_R" in d.columns) else d["R_rot_b5"].to_numpy(float)
    d["R_rot_b5"] = r_src
    d["R_rot_b5_beta"] = np.clip(r_src, 1e-6, 1.0 - 1e-6)

    if matched_triplets and "in_agl_triplet" in d.columns:
        qc_mask = d["in_agl_triplet"].astype(bool)
    elif apply_auto_qc:
        qc_mask = d["pass_qc90"]
    elif "late_ok" in d.columns:
        qc_mask = d["late_ok"].astype(bool)
    else:
        qc_mask = np.ones(len(d), dtype=bool)
    agl_qc_all = d.loc[
        qc_mask
        & np.isfinite(d["R_rot_b5"])
        & np.isfinite(d["y_world"])
        & np.isfinite(d["start_rad"])
    ].copy()

    n_agl = agl_qc_all.groupby("animal_id")["agl_f"].nunique()
    complete_ids = n_agl[n_agl == len(AGL_LEVELS)].index
    df_agl = (
        agl_qc_all[agl_qc_all["animal_id"].isin(complete_ids)].copy()
        if filter_complete_animals
        else agl_qc_all.copy()
    ).reset_index(drop=True)

    df_agl["animal_id"] = pd.Categorical(df_agl["animal_id"].astype(str))
    df_agl["session_id"] = pd.Categorical(df_agl["session_id"].astype(str))
    df_agl["terrain_site"] = pd.Categorical(df_agl["terrain_site"].astype(str))
    sto = df_agl["session_trial_order"].to_numpy(float)
    df_agl["trial_order_z"] = (sto - np.nanmean(sto)) / np.nanstd(sto, ddof=1)

    print(
        f"AGL dataset: pre-QC {len(d)} trials ({d['animal_id'].nunique()} animals, "
        f"{d['session_id'].nunique()} sessions) | QC90 all {len(agl_qc_all)} "
        f"({agl_qc_all['animal_id'].nunique()} animals) | Complete-design QC90: "
        f"{len(df_agl)} trials ({df_agl['animal_id'].nunique()} animals, "
        f"{df_agl['session_id'].nunique()} sessions)"
    )
    return d, agl_qc_all, df_agl, filter_tag


def write_audit_tables_and_raw_plots(
    agl_all: pd.DataFrame, agl_qc_all: pd.DataFrame, df_agl: pd.DataFrame
) -> pd.DataFrame:
    rng = np.random.default_rng(SEED)
    rows = []
    for lvl in AGL_LEVELS:
        sub = df_agl[df_agl["agl_f"] == lvl]
        r_st = resultant(sub["start_rad"].to_numpy())
        rows.append(
            {
                "agl_f": lvl,
                "agl_m": int(sub["agl_m"].iloc[0]),
                "n_qc90": int(len(sub)),
                "n_anim": int(sub["animal_id"].nunique()),
                "n_sess": int(sub["session_id"].nunique()),
                "mean_R_rot5": round(float(sub["R_rot_b5"].mean()), 3),
                "sd_R_rot5": round(float(sub["R_rot_b5"].std(ddof=1)), 3),
                "se_R_rot5": float(sub["R_rot_b5"].std(ddof=1) / np.sqrt(len(sub))),
                "mean_R_mov5": round(float(np.nanmean(sub["R_mov_b5"])), 3),
                "med_tort": round(float(np.nanmedian(sub["median_tortuosity"])), 5),
                "R_start": round(r_st, 3),
                "p_start": round(rayleigh_p(r_st, len(sub)), 4),
                "R_world": round(resultant(sub["y_world"].to_numpy()), 3),
                "R2_world": round(resultant(2.0 * sub["y_world"].to_numpy()), 3),
                "mu_world_deg": round(float(rad2deg_180(circ_mean_rad(sub["y_world"].to_numpy()))), 1),
                "R_ret": round(resultant(sub["y_ret"].to_numpy()), 3),
                "mu_ret_deg": round(float(rad2deg_180(circ_mean_rad(sub["y_ret"].to_numpy()))), 1),
                "mean_cos_ret": round(float(np.mean(np.cos(sub["y_ret"].to_numpy()))), 3),
            }
        )
    agl_sum = pd.DataFrame(rows)
    agl_sum.to_csv(TABLE_DIR / "01_agl_design_summary.csv", index=False)

    anim_wide = pd.crosstab(agl_qc_all["animal_id"], agl_qc_all["agl_f"]).reindex(
        columns=AGL_LEVELS, fill_value=0
    )
    anim_wide["total"] = anim_wide.sum(axis=1)
    anim_wide["has_all3"] = (anim_wide["10m"] > 0) & (anim_wide["100m"] > 0) & (anim_wide["1000m"] > 0)
    anim_wide.sort_values("total", ascending=False).reset_index().to_csv(
        TABLE_DIR / "01_animal_x_agl_qc90.csv", index=False
    )

    # Fig 1: Raw within-trial straightness
    fig, axes = plt.subplots(2, 2, figsize=(10.5, 7.6))
    x_pos = np.arange(len(AGL_LEVELS))

    ax = axes[0, 0]
    for i, lvl in enumerate(AGL_LEVELS):
        vals = df_agl.loc[df_agl["agl_f"] == lvl, "R_rot_b5"].to_numpy()
        ax.scatter(i + rng.uniform(-0.14, 0.14, len(vals)), vals, s=11, color=AGL_COLS[lvl], alpha=0.28, lw=0)
    ax.errorbar(
        x_pos, agl_sum["mean_R_rot5"], yerr=1.96 * agl_sum["se_R_rot5"],
        fmt="o", color=INK, capsize=4, lw=1.4, ms=5.5, zorder=5,
    )
    ax.set_xticks(x_pos)
    ax.set_xticklabels(AGL_LEVELS)
    ax.set_ylim(0, 1)
    ax.set_ylabel("R_rot_b5 (5 s burn-in)")
    ax.set_title("A. Within-trial heading straightness (R_rot_b5)", fontweight="bold", loc="left")

    ax = axes[0, 1]
    am = df_agl.groupby(["animal_id", "agl_f"], observed=True)["R_rot_b5"].agg(["count", "mean"]).reset_index()
    for aid, grp in am.groupby("animal_id", observed=True):
        grp = grp.set_index("agl_f").reindex(AGL_LEVELS)
        ax.plot(x_pos, grp["mean"], color=GREY, alpha=0.75, lw=1.0)
        for i, lvl in enumerate(AGL_LEVELS):
            ax.scatter(i, grp.loc[lvl, "mean"], s=14 + 2.5 * grp.loc[lvl, "count"], color=AGL_COLS[lvl], alpha=0.85, zorder=4)
    grand = am.groupby("agl_f", observed=True)["mean"].mean().reindex(AGL_LEVELS)
    ax.plot(x_pos, grand, "-o", color=INK, lw=1.8, ms=5.5, zorder=6)
    ax.set_xticks(x_pos)
    ax.set_xticklabels(AGL_LEVELS)
    ax.set_ylim(0, 1)
    ax.set_ylabel("Animal mean R_rot_b5")
    ax.set_title(f"B. Within-animal paired profiles (n={df_agl['animal_id'].nunique()} moths)", fontweight="bold", loc="left")

    ax = axes[1, 0]
    for i, lvl in enumerate(AGL_LEVELS):
        vals = df_agl.loc[df_agl["agl_f"] == lvl, "R_mov_b5"].dropna().to_numpy()
        ax.scatter(i + rng.uniform(-0.14, 0.14, len(vals)), vals, s=11, color=AGL_COLS[lvl], alpha=0.28, lw=0)
        ax.scatter(i, np.mean(vals), s=36, color=INK, zorder=5)
    ax.set_xticks(x_pos)
    ax.set_xticklabels(AGL_LEVELS)
    ax.set_ylim(0, 1)
    ax.set_ylabel("R_mov_b5")
    ax.set_title("C. Movement-vector straightness (R_mov_b5)", fontweight="bold", loc="left")

    ax = axes[1, 1]
    has_tort = "median_tortuosity" in df_agl.columns and df_agl["median_tortuosity"].notna().any()
    if has_tort:
        for i, lvl in enumerate(AGL_LEVELS):
            vals = df_agl.loc[df_agl["agl_f"] == lvl, "median_tortuosity"].dropna().to_numpy()
            ax.scatter(i + rng.uniform(-0.14, 0.14, len(vals)), vals, s=11, color=AGL_COLS[lvl], alpha=0.28, lw=0)
            ax.scatter(i, np.median(vals), s=36, color=INK, zorder=5)
        ax.set_yscale("log")
        ax.set_ylabel("Median tortuosity")
        ax.set_title("D. Local 15-frame tortuosity (log scale)", fontweight="bold", loc="left")
    elif "late_turn_dps" in df_agl.columns and df_agl["late_turn_dps"].notna().any():
        for i, lvl in enumerate(AGL_LEVELS):
            vals = df_agl.loc[df_agl["agl_f"] == lvl, "late_turn_dps"].dropna().to_numpy()
            ax.scatter(i + rng.uniform(-0.14, 0.14, len(vals)), vals, s=11, color=AGL_COLS[lvl], alpha=0.28, lw=0)
            ax.scatter(i, np.median(vals), s=36, color=INK, zorder=5)
        ax.set_ylabel("Absolute turning speed (°/s)")
        ax.set_title("D. Local turning rate in second half (late_turn_dps)", fontweight="bold", loc="left")
    else:
        ax.axis("off")
    ax.set_xticks(x_pos)
    ax.set_xticklabels(AGL_LEVELS)

    fig.suptitle(
        "Col de Jaman AGL experiment: raw within-trial path straightness (complete-design QC90)",
        fontweight="bold",
        fontsize=11,
        y=0.99,
    )
    fig.tight_layout()
    save_fig(fig, PLOT_DIR, "01_agl_straightness_raw")

    # Fig 2: Circular raw headings
    theta_grid = np.linspace(-np.pi, np.pi, 361)
    fig = plt.figure(figsize=(10.5, 9.2))
    gs = gridspec.GridSpec(3, 3, figure=fig, wspace=0.28, hspace=0.38)
    for i, lvl in enumerate(AGL_LEVELS):
        sub = df_agl[df_agl["agl_f"] == lvl]
        row = agl_sum[agl_sum["agl_f"] == lvl].iloc[0]

        ax_w = ring_axes(fig, gs[0, i])
        ring_curve(ax_w, theta_grid, von_mises_kde(sub["y_world"].to_numpy(), theta_grid, 6.0), AGL_COLS[lvl])
        ax_w.scatter(sub["y_world"], RIM_RING + rng.uniform(-0.07, 0.07, len(sub)), s=10, color=DATA, alpha=0.3, lw=0)
        ax_w.text(0, 0, f"n={int(row['n_qc90'])} ({int(row['n_anim'])})\nR1={row['R_world']:.2f} | R2={row['R2_world']:.2f}\nR_st={row['R_start']:.2f}",
                  ha="center", va="center", fontsize=6.8)
        ax_w.set_title(f"{lvl} — World-frame", fontweight="bold", pad=10, fontsize=9)

        ax_r = ring_axes(fig, gs[1, i], labels=("0° Held", "+90°", "±180°", "−90°"))
        ring_curve(ax_r, theta_grid, von_mises_kde(sub["y_ret"].to_numpy(), theta_grid, 6.0), AGL_COLS[lvl])
        ax_r.scatter(sub["y_ret"], RIM_RING + rng.uniform(-0.07, 0.07, len(sub)), s=10, color=DATA, alpha=0.3, lw=0)
        ax_r.text(0, 0, f"R_ret={row['R_ret']:.2f}\nμ={row['mu_ret_deg']:+.0f}°\nE[cos]={row['mean_cos_ret']:.2f}",
                  ha="center", va="center", fontsize=6.8)
        ax_r.set_title(f"{lvl} — Retention", fontweight="bold", pad=10, fontsize=9)

        ax_s = fig.add_subplot(gs[2, i])
        ax_s.plot([-180, 180], [-180, 180], ls="--", color=AMBER, lw=0.9)
        ax_s.scatter(rad2deg_180(sub["start_rad"]), rad2deg_180(sub["y_world"]), s=11, color=AGL_COLS[lvl], alpha=0.42, lw=0)
        ax_s.set_xlim(-180, 180)
        ax_s.set_ylim(-180, 180)
        ax_s.set_xticks([-180, -90, 0, 90, 180])
        ax_s.set_yticks([-180, -90, 0, 90, 180])
        ax_s.set_aspect("equal")
        ax_s.set_xlabel("Starting heading (deg)")
        if i == 0:
            ax_s.set_ylabel("Settled heading (deg)")
    fig.suptitle(
        "Col de Jaman AGL experiment: raw circular headings & start-heading audit (QC90)",
        fontweight="bold",
        fontsize=11,
        y=0.99,
    )
    save_fig(fig, PLOT_DIR, "02_agl_headings_by_altitude")

    # Fig 3: Per-animal headings
    anim_ord = df_agl["animal_id"].value_counts().index.astype(str).tolist()
    ncols = 4
    nrows = int(np.ceil(len(anim_ord) / ncols))
    fig = plt.figure(figsize=(10.2, 2.3 * nrows))
    gs = gridspec.GridSpec(nrows, ncols, figure=fig, wspace=0.28, hspace=0.38)
    r_map = {"10m": 1.2, "100m": 1.5, "1000m": 1.8}
    for idx, aid in enumerate(anim_ord):
        sub = df_agl[df_agl["animal_id"].astype(str) == aid]
        ax = ring_axes(fig, gs[idx // ncols, idx % ncols], labels=("0°", "90°", "180°", "−90°"),
                       label_size=6.5, outer_ylim=2.15)
        rp = np.array([r_map[str(a)] for a in sub["agl_f"]]) + rng.uniform(-0.04, 0.04, len(sub))
        cols = [AGL_COLS[str(a)] for a in sub["agl_f"]]
        ax.scatter(sub["y_world"], rp, s=13, c=cols, alpha=0.7, lw=0)
        ax.text(0, 0, f"n={len(sub)}\nR_rot={sub['R_rot_b5'].mean():.2f}\nR_ret={resultant(sub['y_ret'].to_numpy()):.2f}",
                ha="center", va="center", fontsize=6.4)
        ax.set_title(aid, fontweight="bold", pad=7, fontsize=8)
    fig.suptitle(
        f"Per-animal world-frame headings across AGL (inner=10m, mid=100m, outer=1000m; n={len(anim_ord)} moths)",
        fontweight="bold",
        fontsize=10.5,
        y=0.995,
    )
    save_fig(fig, PLOT_DIR, "03_agl_headings_by_animal")

    # Fig 4: Altitude, QC, duration, and trial-order audit
    ct = pd.crosstab(agl_all["agl_f"], agl_all["pass_qc90"])
    chi2, pval, _, _ = chi2_contingency(ct)
    fig, axes = plt.subplots(2, 2, figsize=(10.5, 7.4))
    ax = axes[0, 0]
    ax.axhline(0, color=RULE, ls="--", lw=0.8)
    alt_col = "mean_altitude_m" if ("mean_altitude_m" in agl_all.columns and agl_all["mean_altitude_m"].notna().any()) else "agl_m"
    for i, lvl in enumerate(AGL_LEVELS):
        vals = agl_all.loc[agl_all["agl_f"] == lvl, alt_col].dropna().to_numpy()
        ax.scatter(i + rng.uniform(-0.15, 0.15, len(vals)), vals, s=9, color=AGL_COLS[lvl], alpha=0.25, lw=0)
    ax.set_xticks(x_pos)
    ax.set_xticklabels(AGL_LEVELS)
    ax.set_ylabel(f"{alt_col} (m)")
    ax.set_title(f"A. Realized {alt_col} across all {len(agl_all)} trials", fontweight="bold", loc="left")

    ax = axes[0, 1]
    pcts = [100.0 * agl_all.loc[agl_all["agl_f"] == lvl, "pass_qc90"].mean() for lvl in AGL_LEVELS]
    bars = ax.bar(x_pos, pcts, width=0.55, color=[AGL_COLS[lvl] for lvl in AGL_LEVELS], alpha=0.85)
    for b, lvl in zip(bars, AGL_LEVELS):
        sub = agl_all[agl_all["agl_f"] == lvl]
        ax.text(b.get_x() + b.get_width() / 2, b.get_height() + 1.5,
                f"{b.get_height():.1f}%\n({int(sub['pass_qc90'].sum())}/{len(sub)})",
                ha="center", va="bottom", fontsize=7.8)
    ax.set_xticks(x_pos)
    ax.set_xticklabels(AGL_LEVELS)
    ax.set_ylim(0, 105)
    ax.set_ylabel("Pass QC90 (%)")
    ax.set_title(f"B. QC90 pass rate by AGL (χ²={chi2:.2f}, p={pval:.3f})", fontweight="bold", loc="left")

    ax = axes[1, 0]
    for lvl in AGL_LEVELS:
        vals = agl_all.loc[agl_all["agl_f"] == lvl, "duration_sec"].dropna().to_numpy()
        ax.hist(vals, bins=25, alpha=0.45, color=AGL_COLS[lvl], label=lvl)
    ax.set_xlabel("Duration (s)")
    ax.set_ylabel("Trials")
    ax.set_title("C. Trial duration distribution (pre-QC)", fontweight="bold", loc="left")
    ax.legend()

    ax = axes[1, 1]
    for lvl in AGL_LEVELS:
        sub = df_agl[df_agl["agl_f"] == lvl]
        ax.scatter(sub["session_trial_order"], sub["R_rot_b5"], s=11, color=AGL_COLS[lvl], alpha=0.35, label=lvl)
        if len(sub) >= 3:
            c1, c0 = np.polyfit(sub["session_trial_order"], sub["R_rot_b5"], 1)
            xs = np.linspace(sub["session_trial_order"].min(), sub["session_trial_order"].max(), 30)
            ax.plot(xs, c1 * xs + c0, color=AGL_COLS[lvl], lw=1.3)
    ax.set_xlabel("Session trial order")
    ax.set_ylabel("R_rot_b5")
    ax.set_title("D. Within-session trial-order trend", fontweight="bold", loc="left")
    ax.legend()

    fig.suptitle("Phase 1 audit: realized altitude, QC pass rates, durations, and trial-order trends",
                 fontweight="bold", fontsize=11, y=0.99)
    fig.tight_layout()
    save_fig(fig, PLOT_DIR, "04_agl_audit_altitude_qc_order")
    return agl_sum


# ── 2. Phase 3 Model Builders (Family 1: Beta | Family 2: unwrap VonMises) ───

def build_agl_model(spec: str, df_agl: pd.DataFrame) -> dict[str, Any]:
    """Build one of the 10 hierarchical AGL models in Bambi/PyMC."""
    # Family 1 (Beta): Bambi's Beta uses mu (logit link) and kappa (log link, equivalent to brms phi)
    beta_mu_int = bmb.Prior("Normal", mu=0.0, sigma=1.0)
    beta_mu_b = bmb.Prior("Normal", mu=0.0, sigma=0.5)
    beta_mu_re = bmb.Prior("Normal", mu=0.0, sigma=bmb.Prior("HalfNormal", sigma=0.5), noncentered=True)
    beta_mu_slp = bmb.Prior("Normal", mu=0.0, sigma=bmb.Prior("HalfNormal", sigma=0.35), noncentered=True)
    beta_phi_int = bmb.Prior("Normal", mu=1.0, sigma=0.7)
    beta_phi_b = bmb.Prior("Normal", mu=0.0, sigma=0.4)
    beta_phi_re = bmb.Prior("Normal", mu=0.0, sigma=bmb.Prior("HalfNormal", sigma=0.4), noncentered=True)

    # Family 2 (unwrap VonMises)
    vm_mu_shift = bmb.Prior("VonMises", mu=0.0, kappa=2.0)
    vm_mu_rate = bmb.Prior("Normal", mu=0.0, sigma=0.75)
    vm_mu_re_B = bmb.Prior("VonMises", mu=0.0, kappa=bmb.Prior("LogNormal", mu=float(np.log(3.0)), sigma=0.5))
    vm_mu_re_A = bmb.Prior("VonMises", mu=0.0, kappa=bmb.Prior("LogNormal", mu=float(np.log(1.5)), sigma=0.5))
    vm_k_int = bmb.Prior("Normal", mu=float(inverse_softplus(0.5)), sigma=1.0)
    vm_k_b = bmb.Prior("Normal", mu=0.0, sigma=0.8)
    vm_k_re = bmb.Prior("Normal", mu=0.0, sigma=bmb.Prior("HalfNormal", sigma=0.5), noncentered=True)
    vm_k_slp = bmb.Prior("Normal", mu=0.0, sigma=bmb.Prior("HalfNormal", sigma=0.35), noncentered=True)

    if spec == "S_cat_rs":
        form = bmb.Formula(
            "R_rot_b5_beta ~ 1 + agl100 + agl1000 + trial_order_z + vr_c + (1 + agl100 + agl1000 | animal_id) + (1 | session_id)",
            "kappa ~ 1 + agl100 + agl1000 + trial_order_z + vr_c + (1 | animal_id) + (1 | session_id)",
        )
        priors = {
            "Intercept": beta_mu_int, "agl100": beta_mu_b, "agl1000": beta_mu_b,
            "trial_order_z": beta_mu_b, "vr_c": beta_mu_b,
            "1|animal_id": beta_mu_re, "agl100|animal_id": beta_mu_slp, "agl1000|animal_id": beta_mu_slp,
            "1|session_id": beta_mu_re,
            "kappa": {
                "Intercept": beta_phi_int, "agl100": beta_phi_b, "agl1000": beta_phi_b,
                "trial_order_z": beta_phi_b, "vr_c": beta_phi_b,
                "1|animal_id": beta_phi_re, "1|session_id": beta_phi_re,
            },
        }
        m = bmb.Model(form, df_agl, family="beta", priors=priors, noncentered=False,
                      center_predictors=False, categorical=["animal_id", "session_id"])
        m.build()
        return {"model": m, "family": "beta", "y": "R_rot_b5_beta", "circ": (), "slopes": ("agl100", "agl1000"), "ta": 0.97, "draws": 2500, "off": 11}

    if spec == "S_lin_rs":
        form = bmb.Formula(
            "R_rot_b5_beta ~ 1 + log10_agl_c + trial_order_z + vr_c + (1 + log10_agl_c | animal_id) + (1 | session_id)",
            "kappa ~ 1 + log10_agl_c + trial_order_z + vr_c + (1 | animal_id) + (1 | session_id)",
        )
        priors = {
            "Intercept": beta_mu_int, "log10_agl_c": beta_mu_b, "trial_order_z": beta_mu_b, "vr_c": beta_mu_b,
            "1|animal_id": beta_mu_re, "log10_agl_c|animal_id": beta_mu_slp, "1|session_id": beta_mu_re,
            "kappa": {
                "Intercept": beta_phi_int, "log10_agl_c": beta_phi_b, "trial_order_z": beta_phi_b, "vr_c": beta_phi_b,
                "1|animal_id": beta_phi_re, "1|session_id": beta_phi_re,
            },
        }
        m = bmb.Model(form, df_agl, family="beta", priors=priors, noncentered=False,
                      center_predictors=False, categorical=["animal_id", "session_id"])
        m.build()
        return {"model": m, "family": "beta", "y": "R_rot_b5_beta", "circ": (), "slopes": ("log10_agl_c",), "ta": 0.95, "draws": 2500, "off": 112}

    if spec == "S_cat_ri":
        form = bmb.Formula(
            "R_rot_b5_beta ~ 1 + agl100 + agl1000 + trial_order_z + vr_c + (1 | animal_id) + (1 | session_id)",
            "kappa ~ 1 + agl100 + agl1000 + trial_order_z + vr_c + (1 | animal_id) + (1 | session_id)",
        )
        priors = {
            "Intercept": beta_mu_int, "agl100": beta_mu_b, "agl1000": beta_mu_b,
            "trial_order_z": beta_mu_b, "vr_c": beta_mu_b,
            "1|animal_id": beta_mu_re, "1|session_id": beta_mu_re,
            "kappa": {
                "Intercept": beta_phi_int, "agl100": beta_phi_b, "agl1000": beta_phi_b,
                "trial_order_z": beta_phi_b, "vr_c": beta_phi_b,
                "1|animal_id": beta_phi_re, "1|session_id": beta_phi_re,
            },
        }
        m = bmb.Model(form, df_agl, family="beta", priors=priors, noncentered=False,
                      center_predictors=False, categorical=["animal_id", "session_id"])
        m.build()
        return {"model": m, "family": "beta", "y": "R_rot_b5_beta", "circ": (), "slopes": (), "ta": 0.95, "off": 213}

    if spec == "S_base":
        form = bmb.Formula(
            "R_rot_b5_beta ~ 1 + trial_order_z + vr_c + (1 | animal_id) + (1 | session_id)",
            "kappa ~ 1 + trial_order_z + vr_c + (1 | animal_id) + (1 | session_id)",
        )
        priors = {
            "Intercept": beta_mu_int, "trial_order_z": beta_mu_b, "vr_c": beta_mu_b,
            "1|animal_id": beta_mu_re, "1|session_id": beta_mu_re,
            "kappa": {
                "Intercept": beta_phi_int, "trial_order_z": beta_phi_b, "vr_c": beta_phi_b,
                "1|animal_id": beta_phi_re, "1|session_id": beta_phi_re,
            },
        }
        m = bmb.Model(form, df_agl, family="beta", priors=priors, noncentered=False,
                      center_predictors=False, categorical=["animal_id", "session_id"])
        m.build()
        return {"model": m, "family": "beta", "y": "R_rot_b5_beta", "circ": (), "slopes": (), "ta": 0.95, "draws": 2500, "off": 14}

    # Family 2: unwrap von Mises
    if spec == "B_cat_rs":
        form = bmb.Formula(
            "y_ret ~ 1 + agl100 + agl1000 + vr_c + (1 | animal_id)",
            "kappa ~ 1 + agl100 + agl1000 + trial_order_z + vr_c + (1 + agl100 + agl1000 | animal_id) + (1 | session_id)",
        )
        priors = {
            "Intercept": CircularUniformPrior(), "agl100": vm_mu_shift, "agl1000": vm_mu_shift,
            "vr_c": vm_mu_shift, "1|animal_id": vm_mu_re_B,
            "kappa": {
                "Intercept": vm_k_int, "agl100": vm_k_b, "agl1000": vm_k_b,
                "trial_order_z": vm_k_b, "vr_c": vm_k_b,
                "1|animal_id": vm_k_re, "agl100|animal_id": vm_k_slp, "agl1000|animal_id": vm_k_slp,
                "1|session_id": vm_k_re,
            },
        }
        m = bmb.Model(form, df_agl, family="vonmises", priors=priors,
                      link={"mu": "identity", "kappa": BAMBI_LINKS["softplus"]},
                      noncentered=False, center_predictors=False, categorical=["animal_id", "session_id"])
        m.build()
        return {"model": m, "family": "vonmises", "y": "y_ret", "circ": ("Intercept", "agl100", "agl1000", "vr_c", "1|animal_id"),
                "slopes": ("agl100", "agl1000"), "ta": 0.92, "off": 221}

    if spec == "B_lin_rs":
        form = bmb.Formula(
            "y_ret ~ 1 + log10_agl_c + vr_c + (1 | animal_id)",
            "kappa ~ 1 + log10_agl_c + trial_order_z + vr_c + (1 + log10_agl_c | animal_id) + (1 | session_id)",
        )
        priors = {
            "Intercept": CircularUniformPrior(), "log10_agl_c": vm_mu_rate,
            "vr_c": vm_mu_shift, "1|animal_id": vm_mu_re_B,
            "kappa": {
                "Intercept": vm_k_int, "log10_agl_c": vm_k_b, "trial_order_z": vm_k_b, "vr_c": vm_k_b,
                "1|animal_id": vm_k_re, "log10_agl_c|animal_id": vm_k_slp, "1|session_id": vm_k_re,
            },
        }
        m = bmb.Model(form, df_agl, family="vonmises", priors=priors,
                      link={"mu": "identity", "kappa": BAMBI_LINKS["softplus"]},
                      noncentered=False, center_predictors=False, categorical=["animal_id", "session_id"])
        m.build()
        return {"model": m, "family": "vonmises", "y": "y_ret", "circ": ("Intercept", "vr_c", "1|animal_id"),
                "slopes": ("log10_agl_c",), "ta": 0.92, "off": 222}

    if spec == "B_cat_ri":
        form = bmb.Formula(
            "y_ret ~ 1 + agl100 + agl1000 + vr_c + (1 | animal_id)",
            "kappa ~ 1 + agl100 + agl1000 + trial_order_z + vr_c + (1 | animal_id) + (1 | session_id)",
        )
        priors = {
            "Intercept": CircularUniformPrior(), "agl100": vm_mu_shift, "agl1000": vm_mu_shift,
            "vr_c": vm_mu_shift, "1|animal_id": vm_mu_re_B,
            "kappa": {
                "Intercept": vm_k_int, "agl100": vm_k_b, "agl1000": vm_k_b,
                "trial_order_z": vm_k_b, "vr_c": vm_k_b,
                "1|animal_id": vm_k_re, "1|session_id": vm_k_re,
            },
        }
        m = bmb.Model(form, df_agl, family="vonmises", priors=priors,
                      link={"mu": "identity", "kappa": BAMBI_LINKS["softplus"]},
                      noncentered=False, center_predictors=False, categorical=["animal_id", "session_id"])
        m.build()
        return {"model": m, "family": "vonmises", "y": "y_ret", "circ": ("Intercept", "agl100", "agl1000", "vr_c", "1|animal_id"),
                "slopes": (), "ta": 0.92, "off": 223}

    if spec == "B_base":
        form = bmb.Formula(
            "y_ret ~ 1 + vr_c + (1 | animal_id)",
            "kappa ~ 1 + trial_order_z + vr_c + (1 | animal_id) + (1 | session_id)",
        )
        priors = {
            "Intercept": CircularUniformPrior(), "vr_c": vm_mu_shift, "1|animal_id": vm_mu_re_B,
            "kappa": {
                "Intercept": vm_k_int, "trial_order_z": vm_k_b, "vr_c": vm_k_b,
                "1|animal_id": vm_k_re, "1|session_id": vm_k_re,
            },
        }
        m = bmb.Model(form, df_agl, family="vonmises", priors=priors,
                      link={"mu": "identity", "kappa": BAMBI_LINKS["softplus"]},
                      noncentered=False, center_predictors=False, categorical=["animal_id", "session_id"])
        m.build()
        return {"model": m, "family": "vonmises", "y": "y_ret", "circ": ("Intercept", "vr_c", "1|animal_id"),
                "slopes": (), "ta": 0.95, "off": 224}

    if spec == "A_simp_rs":
        form = bmb.Formula(
            "y_world ~ 1 + (1 | animal_id)",
            "kappa ~ 1 + agl100 + agl1000 + trial_order_z + vr_c + (1 + agl100 + agl1000 | animal_id) + (1 | session_id)",
        )
        priors = {
            "Intercept": CircularUniformPrior(), "1|animal_id": vm_mu_re_A,
            "kappa": {
                "Intercept": vm_k_int, "agl100": vm_k_b, "agl1000": vm_k_b,
                "trial_order_z": vm_k_b, "vr_c": vm_k_b,
                "1|animal_id": vm_k_re, "agl100|animal_id": vm_k_slp, "agl1000|animal_id": vm_k_slp,
                "1|session_id": vm_k_re,
            },
        }
        m = bmb.Model(form, df_agl, family="vonmises", priors=priors,
                      link={"mu": "identity", "kappa": BAMBI_LINKS["softplus"]},
                      noncentered=False, center_predictors=False, categorical=["animal_id", "session_id"])
        m.build()
        return {"model": m, "family": "vonmises", "y": "y_world", "circ": ("Intercept", "1|animal_id"),
                "slopes": ("agl100", "agl1000"), "ta": 0.92, "off": 125}

    if spec == "A_base":
        form = bmb.Formula(
            "y_world ~ 1 + (1 | animal_id)",
            "kappa ~ 1 + trial_order_z + vr_c + (1 | animal_id) + (1 | session_id)",
        )
        priors = {
            "Intercept": CircularUniformPrior(), "1|animal_id": vm_mu_re_A,
            "kappa": {
                "Intercept": vm_k_int, "trial_order_z": vm_k_b, "vr_c": vm_k_b,
                "1|animal_id": vm_k_re, "1|session_id": vm_k_re,
            },
        }
        m = bmb.Model(form, df_agl, family="vonmises", priors=priors,
                      link={"mu": "identity", "kappa": BAMBI_LINKS["softplus"]},
                      noncentered=False, center_predictors=False, categorical=["animal_id", "session_id"])
        m.build()
        return {"model": m, "family": "vonmises", "y": "y_world", "circ": ("Intercept", "1|animal_id"),
                "slopes": (), "ta": 0.96, "draws": 2500, "off": 126}

    if spec == "D_turn_rs":
        form = bmb.Formula(
            "y_turn ~ 1 + agl100 + agl1000 + vr_c + (1 | animal_id)",
            "kappa ~ 1 + agl100 + agl1000 + trial_order_z + vr_c + (1 + agl100 + agl1000 | animal_id) + (1 | session_id)",
        )
        priors = {
            "Intercept": CircularUniformPrior(), "agl100": vm_mu_shift, "agl1000": vm_mu_shift,
            "vr_c": vm_mu_shift, "1|animal_id": vm_mu_re_B,
            "kappa": {
                "Intercept": vm_k_int, "agl100": vm_k_b, "agl1000": vm_k_b,
                "trial_order_z": vm_k_b, "vr_c": vm_k_b,
                "1|animal_id": vm_k_re, "agl100|animal_id": vm_k_slp, "agl1000|animal_id": vm_k_slp,
                "1|session_id": vm_k_re,
            },
        }
        m = bmb.Model(form, df_agl, family="vonmises", priors=priors,
                      link={"mu": "identity", "kappa": BAMBI_LINKS["softplus"]},
                      noncentered=False, center_predictors=False, categorical=["animal_id", "session_id"])
        m.build()
        return {"model": m, "family": "vonmises", "y": "y_turn", "circ": ("Intercept", "agl100", "agl1000", "vr_c", "1|animal_id"),
                "slopes": ("agl100", "agl1000"), "ta": 0.92, "off": 231}

    if spec == "D_turn_base":
        form = bmb.Formula(
            "y_turn ~ 1 + vr_c + (1 | animal_id)",
            "kappa ~ 1 + trial_order_z + vr_c + (1 | animal_id) + (1 | session_id)",
        )
        priors = {
            "Intercept": CircularUniformPrior(), "vr_c": vm_mu_shift, "1|animal_id": vm_mu_re_B,
            "kappa": {
                "Intercept": vm_k_int, "trial_order_z": vm_k_b, "vr_c": vm_k_b,
                "1|animal_id": vm_k_re, "1|session_id": vm_k_re,
            },
        }
        m = bmb.Model(form, df_agl, family="vonmises", priors=priors,
                      link={"mu": "identity", "kappa": BAMBI_LINKS["softplus"]},
                      noncentered=False, center_predictors=False, categorical=["animal_id", "session_id"])
        m.build()
        return {"model": m, "family": "vonmises", "y": "y_turn", "circ": ("Intercept", "vr_c", "1|animal_id"),
                "slopes": (), "ta": 0.95, "off": 232}

    raise ValueError(f"Unknown AGL model spec: {spec}")


# ── 3. Posterior Summaries & Result Figures ───────────────────────────────────

def summarise_beta(idata: az.InferenceData, model: bmb.Model, lbl: str) -> dict[str, pd.DataFrame]:
    agl_grid = pd.DataFrame(
        {
            "agl_f": AGL_LEVELS,
            "agl100": [0, 1, 0],
            "agl1000": [0, 0, 1],
            "log10_agl_c": [-1.0, 0.0, 1.0],
            "trial_order_z": 0.0,
            "vr_c": 0.0,
        }
    )
    pred = model.predict(
        idata, data=agl_grid, kind="response_params", include_group_specific=False, inplace=False
    )
    mu_d = pred.posterior["mu"].values.reshape(-1, len(AGL_LEVELS))
    phi_d = pred.posterior["kappa"].values.reshape(-1, len(AGL_LEVELS))
    sd_d = np.sqrt(mu_d * (1.0 - mu_d) / (phi_d + 1.0))

    pred_rows = []
    for j, lvl in enumerate(AGL_LEVELS):
        im = interval_row(mu_d[:, j], prob=0.90)
        ip = interval_row(phi_d[:, j], prob=0.90)
        isd = interval_row(sd_d[:, j], prob=0.90)
        pred_rows.append(
            {
                "model": lbl,
                "agl_f": lvl,
                "R_mean": im["mean"], "R_lo90": im["low"], "R_hi90": im["high"],
                "phi_mean": ip["mean"], "phi_lo90": ip["low"], "phi_hi90": ip["high"],
                "sd_mean": isd["mean"],
            }
        )
    idx = {l: i for i, l in enumerate(AGL_LEVELS)}
    pairs = {"100m - 10m": ("100m", "10m"), "1000m - 10m": ("1000m", "10m"), "1000m - 100m": ("1000m", "100m")}
    cont_rows = []
    for nm, (a, b) in pairs.items():
        dr = mu_d[:, idx[a]] - mu_d[:, idx[b]]
        dp = phi_d[:, idx[a]] - phi_d[:, idx[b]]
        ir = interval_row(dr, prob=0.90)
        ip = interval_row(dp, prob=0.90)
        cont_rows.append(
            {
                "model": lbl, "contrast": nm,
                "dR": ir["mean"], "dR_lo90": ir["low"], "dR_hi90": ir["high"],
                "hdi_width": ir["high"] - ir["low"], "p_gt0": float(np.mean(dr > 0)),
                "dphi": ip["mean"], "dphi_lo90": ip["low"], "dphi_hi90": ip["high"],
                "p_dphi_lt0": float(np.mean(dp < 0)),
            }
        )
    return {"pred": pd.DataFrame(pred_rows), "cont": pd.DataFrame(cont_rows)}


def summarise_vm(
    idata: az.InferenceData, model: bmb.Model, df_agl: pd.DataFrame, lbl: str
) -> dict[str, Any]:
    agl_grid = pd.DataFrame(
        {
            "agl_f": AGL_LEVELS,
            "agl100": [0, 1, 0],
            "agl1000": [0, 0, 1],
            "log10_agl_c": [-1.0, 0.0, 1.0],
            "trial_order_z": 0.0,
            "vr_c": 0.0,
        }
    )
    pred = model.predict(
        idata, data=agl_grid, kind="response_params", include_group_specific=False, inplace=False
    )
    kap = pred.posterior["kappa"].values.reshape(-1, len(AGL_LEVELS))
    R_d = A_of_kappa(kap)
    mu = wrap_pi(pred.posterior["mu"].values.reshape(-1, len(AGL_LEVELS)))

    pred_rows = []
    for j, lvl in enumerate(AGL_LEVELS):
        ik = interval_row(kap[:, j], prob=0.90)
        ir = interval_row(R_d[:, j], prob=0.90)
        im = interval_row(mu[:, j], angular=True, prob=0.90)
        pred_rows.append(
            {
                "model": lbl, "agl_f": lvl,
                "kappa_mean": ik["mean"], "kappa_lo90": ik["low"], "kappa_hi90": ik["high"],
                "R_mean": ir["mean"], "R_lo90": ir["low"], "R_hi90": ir["high"],
                "mu_deg": np.rad2deg(im["mean"]), "mu_lo90": np.rad2deg(im["low"]), "mu_hi90": np.rad2deg(im["high"]),
            }
        )
    idx = {l: i for i, l in enumerate(AGL_LEVELS)}
    pairs = {"100m - 10m": ("100m", "10m"), "1000m - 10m": ("1000m", "10m"), "1000m - 100m": ("1000m", "100m")}
    cont_rows = []
    for nm, (a, b) in pairs.items():
        dk = kap[:, idx[a]] - kap[:, idx[b]]
        dr = R_d[:, idx[a]] - R_d[:, idx[b]]
        dm = wrap_pi(mu[:, idx[a]] - mu[:, idx[b]])
        ik = interval_row(dk, prob=0.90)
        ir = interval_row(dr, prob=0.90)
        im = interval_row(dm, angular=True, prob=0.90)
        cont_rows.append(
            {
                "model": lbl, "contrast": nm,
                "dkappa": ik["mean"], "dkappa_lo90": ik["low"], "dkappa_hi90": ik["high"],
                "hdi_width": ik["high"] - ik["low"], "p_dk_gt0": float(np.mean(dk > 0)),
                "dR": ir["mean"], "dR_lo90": ir["low"], "dR_hi90": ir["high"],
                "dmu_deg": np.rad2deg(im["mean"]), "dmu_lo90": np.rad2deg(im["low"]), "dmu_hi90": np.rad2deg(im["high"]),
            }
        )

    post = idata.posterior
    mu0 = np.asarray(post["Intercept"].transpose("chain", "draw").values, float).reshape(-1, 1)
    re_da = post["1|animal_id"]
    anim_coords = [str(c) for c in re_da.coords["animal_id__factor_dim"].values]
    re_a = np.asarray(re_da.transpose("chain", "draw", ...).values, float).reshape(-1, len(anim_coords))
    mu_a = wrap_pi(mu0 + re_a)
    counts = df_agl["animal_id"].astype(str).value_counts().to_dict()
    an_rows = []
    for i, aid in enumerate(anim_coords):
        im = interval_row(mu_a[:, i], angular=True, prob=0.90)
        an_rows.append(
            {
                "model": lbl, "animal_id": aid,
                "mu_deg": np.rad2deg(im["mean"]), "mu_lo90": np.rad2deg(im["low"]), "mu_hi90": np.rad2deg(im["high"]),
                "n_qc": int(counts.get(aid, 0)),
            }
        )
    r_bet = np.hypot(np.mean(np.cos(mu_a), axis=1), np.mean(np.sin(mu_a), axis=1))
    return {
        "pred": pd.DataFrame(pred_rows),
        "cont": pd.DataFrame(cont_rows),
        "anim": pd.DataFrame(an_rows),
        "R_between": interval_row(r_bet, prob=0.90),
    }


def run_pipeline(
    *,
    force_refit: bool = False,
    filter_complete: bool = True,
    apply_auto_qc: bool = True,
    matched_triplets: bool = False,
    use_late_r: bool = False,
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
    cache_prefix = f"py_vr_agl_{out_tag}" if out_tag else "py_vr_agl"
    if out_tag:
        PLOT_DIR = CACHE_DIR / "vr_plots" / f"agl_py_{out_tag}"
        TABLE_DIR = PLOT_DIR / "tables"

    apply_unwrap_style()
    PLOT_DIR.mkdir(parents=True, exist_ok=True)
    TABLE_DIR.mkdir(parents=True, exist_ok=True)

    env_tbl = record_environment(TABLE_DIR, SEED)
    if not INPUT_CSV.exists():
        raise FileNotFoundError(
            f"Missing {INPUT_CSV}. Run `Rscript R/vr_extract_trials.R` or `python python/vr_import_codex.py` first."
        )

    raw_df = pd.read_csv(INPUT_CSV, low_memory=False)
    agl_all, agl_qc_all, df_agl, filter_tag = prepare_agl_data(
        raw_df,
        filter_complete_animals=filter_complete,
        apply_auto_qc=apply_auto_qc,
        matched_triplets=matched_triplets,
        use_late_r=use_late_r,
        selection_kwargs=selection_kwargs,
    )
    write_audit_tables_and_raw_plots(agl_all, agl_qc_all, df_agl)

    d_hash = dataframe_hash(
        df_agl,
        ["animal_id", "session_id", "agl_f", "R_rot_b5_beta", "y_ret", "y_world", "trial_order_z", "vr_c"],
    )

    beta_names = ["S_cat_rs", "S_lin_rs", "S_cat_ri", "S_base"]
    vm_names = ["B_cat_rs", "B_lin_rs", "B_cat_ri", "B_base", "A_simp_rs", "A_base"]
    all_names = beta_names + vm_names

    built = {}
    idatas = {}
    loos = {}
    diag_rows = []

    for nm in all_names:
        spec = build_agl_model(nm, df_agl)
        built[nm] = spec
        idata = fit_or_load_bambi(
            nm,
            spec["model"],
            cache_dir=CACHE_DIR,
            prefix=cache_prefix,
            data_hash=d_hash,
            seed=SEED + spec["off"],
            draws=spec.get("draws", DRAWS),
            tune=TUNE,
            chains=CHAINS,
            cores=CORES,
            target_accept=spec["ta"],
            sampler=sampler,
            force_refit=force_refit,
        )
        idatas[nm] = idata
        dg = check_gates(idata, nm, circ_var_names=spec["circ"], family=spec["family"])
        diag_rows.append(dg["summary"])
        loos[nm] = compute_trial_loo(idata, spec["model"], spec["y"], nm)

    # Optional within-trial holding models (D_turn_rs, D_turn_base) when both halves exist
    turn_built, turn_idatas, turn_loos, turn_loio = {}, {}, {}, {}
    df_turn = pd.DataFrame()
    if "y_turn" in df_agl.columns:
        t_mask = np.isfinite(df_agl["y_turn"])
        if "both_ok" in df_agl.columns:
            t_mask = t_mask & df_agl["both_ok"].astype(bool)
        df_turn = df_agl.loc[t_mask].copy().reset_index(drop=True)
        df_turn["animal_id"] = pd.Categorical(df_turn["animal_id"].astype(str))
        df_turn["session_id"] = pd.Categorical(df_turn["session_id"].astype(str))
    if len(df_turn) >= 30:
        t_hash = dataframe_hash(df_turn, ["animal_id", "session_id", "agl_f", "y_turn", "trial_order_z", "vr_c"])
        for nm in ["D_turn_rs", "D_turn_base"]:
            tspec = build_agl_model(nm, df_turn)
            turn_built[nm] = tspec
            tidata = fit_or_load_bambi(
                nm, tspec["model"], cache_dir=CACHE_DIR, prefix=cache_prefix, data_hash=t_hash,
                seed=SEED + tspec["off"], draws=tspec.get("draws", DRAWS), tune=TUNE,
                chains=CHAINS, cores=CORES, target_accept=tspec["ta"], sampler=sampler, force_refit=force_refit,
            )
            turn_idatas[nm] = tidata
            dg = check_gates(tidata, nm, circ_var_names=tspec["circ"], family="vonmises")
            diag_rows.append(dg["summary"])
            if dg["summary"]["gate_pass"]:
                turn_loos[nm] = compute_trial_loo(tidata, tspec["model"], tspec["y"], nm)
                turn_loio[nm] = compute_loio_vonmises(
                    tidata, tspec["model"], df_turn, tspec["y"], nm,
                    group_col="animal_id", session_col="session_id",
                    strat_col="agl_f", strat_levels=AGL_LEVELS,
                    slope_cols=tspec["slopes"], n_nodes=5 if len(tspec["slopes"]) >= 2 else 7,
                    method="adaptive",
                    cache_path=CACHE_DIR / f"{cache_prefix}_loio_{nm}_{t_hash}.pkl",
                    force=force_refit, n_jobs=n_jobs, backend=loio_backend, float32=loio_float32,
                )

    diag_agl = pd.DataFrame(diag_rows)
    diag_agl.to_csv(TABLE_DIR / "02_agl_mcmc_diagnostics.csv", index=False)
    if not diag_agl["gate_pass"].all():
        failed = diag_agl.loc[~diag_agl["gate_pass"], "model"].tolist()
        raise RuntimeError(f"One or more AGL models failed convergence gates: {failed}")

    # Residual circular autocorrelation diagnostics (lags 1, 2, 3)
    ac_parts = [
        compute_circular_residual_autocorrelation(idatas["B_cat_rs"], built["B_cat_rs"]["model"], df_agl, "y_ret", "B_cat_rs"),
        compute_circular_residual_autocorrelation(idatas["A_simp_rs"], built["A_simp_rs"]["model"], df_agl, "y_world", "A_simp_rs"),
    ]
    if "D_turn_rs" in turn_idatas:
        ac_parts.append(compute_circular_residual_autocorrelation(turn_idatas["D_turn_rs"], turn_built["D_turn_rs"]["model"], df_turn, "y_turn", "D_turn_rs"))
    ac_agl = pd.concat(ac_parts, ignore_index=True)
    ac_agl.to_csv(TABLE_DIR / "02b_agl_residual_autocorrelation.csv", index=False)
    print("\nAGL residual circular autocorrelation (lags 1-3):\n", ac_agl[["model", "lag", "pairs", "mean", "lo90", "hi90", "null_hi90", "exceeds_null90"]].round(4).to_string(index=False))

    # Individual-level PSIS-LOIO (Adaptive unwrap PR #227/#234 for von Mises; Nested QMC+GH for Beta)
    print("\nComputing Individual PSIS-LOIO for AGL Beta & unwrap von Mises suites...")
    loio_beta = {}
    for nm in beta_names:
        loio_beta[nm] = compute_loio_beta(
            idatas[nm],
            built[nm]["model"],
            df_agl,
            built[nm]["y"],
            nm,
            group_col="animal_id",
            session_col="session_id",
            strat_col="agl_f",
            strat_levels=AGL_LEVELS,
            mu_slope_cols=built[nm]["slopes"],
            cache_path=CACHE_DIR / f"{cache_prefix}_loio_{nm}_{d_hash}.pkl",
            force=force_refit,
            n_jobs=n_jobs,
        )

    loio_vm = {}
    for nm in vm_names:
        slopes = built[nm]["slopes"]
        loio_vm[nm] = compute_loio_vonmises(
            idatas[nm],
            built[nm]["model"],
            df_agl,
            built[nm]["y"],
            nm,
            group_col="animal_id",
            session_col="session_id",
            strat_col="agl_f",
            strat_levels=AGL_LEVELS,
            slope_cols=slopes,
            n_nodes=5 if len(slopes) >= 2 else 7,
            method="adaptive",
            cache_path=CACHE_DIR / f"{cache_prefix}_loio_{nm}_{d_hash}.pkl",
            force=force_refit,
            n_jobs=n_jobs,
            backend=loio_backend,
            float32=loio_float32,
        )

    loo_parts = [
        compare_trial_loo({k: loos[k] for k in beta_names}, family="Beta"),
        compare_trial_loo({k: loos[k] for k in vm_names}, family="unwrap_von_mises"),
    ]
    loio_parts = [
        compare_loio_dict(loio_beta, family="Beta"),
        compare_loio_dict(loio_vm, family="unwrap_von_mises"),
    ]
    if turn_loos:
        loo_parts.append(compare_trial_loo(turn_loos, family="unwrap_within_turn"))
    if turn_loio:
        loio_parts.append(compare_loio_dict(turn_loio, family="unwrap_within_turn"))
    loo_all = pd.concat(loo_parts, ignore_index=True)
    loio_all = pd.concat(loio_parts, ignore_index=True)
    loo_all.to_csv(TABLE_DIR / "03_agl_loo_comparison.csv", index=False)
    loio_all.to_csv(TABLE_DIR / "03b_agl_loio_comparison.csv", index=False)
    print("\nAGL Trial PSIS-LOO:\n", loo_all.to_string(index=False))
    print("\nAGL Adaptive Individual PSIS-LOIO:\n", loio_all.to_string(index=False))

    # Paired contrasts & AGL-stratified ELPD
    def pair_loio(ra: dict, rb: dict, lbl: str, fam: str) -> dict:
        d = ra["elpd_i"] - rb["elpd_i"]
        se = float(np.sqrt(len(d) * np.var(d, ddof=1)))
        return {
            "family": fam, "comparison": lbl, "level": "Individual PSIS-LOIO",
            "delta_elpd": float(d.sum()), "se_delta": se,
            "z_score": float(d.sum() / se) if se > 0 else np.nan,
            "n_anim_better": int(np.sum(d > 0)), "n_anim_total": int(len(d)),
        }

    def pair_trial(la: dict, lb: dict, lbl: str, fam: str) -> dict:
        d = la["elpd_i"] - lb["elpd_i"]
        da = pd.DataFrame({"animal_id": df_agl["animal_id"].astype(str), "d": d}).groupby("animal_id")["d"].sum()
        se = float(np.sqrt(len(d) * np.var(d, ddof=1)))
        return {
            "family": fam, "comparison": lbl, "level": "Trial PSIS-LOO",
            "delta_elpd": float(d.sum()), "se_delta": se,
            "z_score": float(d.sum() / se) if se > 0 else np.nan,
            "n_anim_better": int((da > 0).sum()), "n_anim_total": int(len(da)),
        }

    pair_tbl = pd.DataFrame(
        [
            pair_loio(loio_beta["S_cat_rs"], loio_beta["S_base"], "S_cat_rs - S_base", "Beta"),
            pair_loio(loio_beta["S_lin_rs"], loio_beta["S_base"], "S_lin_rs - S_base", "Beta"),
            pair_loio(loio_beta["S_cat_rs"], loio_beta["S_cat_ri"], "S_cat_rs - S_cat_ri", "Beta"),
            pair_loio(loio_beta["S_cat_rs"], loio_beta["S_lin_rs"], "S_cat_rs - S_lin_rs", "Beta"),
            pair_trial(loos["S_cat_rs"], loos["S_base"], "S_cat_rs - S_base", "Beta"),
            pair_trial(loos["S_lin_rs"], loos["S_base"], "S_lin_rs - S_base", "Beta"),
            pair_trial(loos["S_cat_rs"], loos["S_cat_ri"], "S_cat_rs - S_cat_ri", "Beta"),
            pair_trial(loos["S_cat_rs"], loos["S_lin_rs"], "S_cat_rs - S_lin_rs", "Beta"),
            pair_loio(loio_vm["B_cat_rs"], loio_vm["B_base"], "B_cat_rs - B_base", "unwrap"),
            pair_loio(loio_vm["B_lin_rs"], loio_vm["B_base"], "B_lin_rs - B_base", "unwrap"),
            pair_loio(loio_vm["B_cat_rs"], loio_vm["B_cat_ri"], "B_cat_rs - B_cat_ri", "unwrap"),
            pair_loio(loio_vm["A_simp_rs"], loio_vm["A_base"], "A_simp_rs - A_base", "unwrap"),
            pair_loio(loio_vm["B_cat_rs"], loio_vm["A_simp_rs"], "B_cat_rs - A_simp_rs", "unwrap"),
            pair_trial(loos["B_cat_rs"], loos["B_base"], "B_cat_rs - B_base", "unwrap"),
            pair_trial(loos["B_lin_rs"], loos["B_base"], "B_lin_rs - B_base", "unwrap"),
            pair_trial(loos["B_cat_rs"], loos["B_cat_ri"], "B_cat_rs - B_cat_ri", "unwrap"),
            pair_trial(loos["A_simp_rs"], loos["A_base"], "A_simp_rs - A_base", "unwrap"),
            pair_trial(loos["B_cat_rs"], loos["A_simp_rs"], "B_cat_rs - A_simp_rs", "unwrap"),
        ]
    )
    pair_tbl.to_csv(TABLE_DIR / "03c_agl_paired_elpd.csv", index=False)

    def strat_trial(la: dict, lb: dict, lbl: str, fam: str) -> pd.DataFrame:
        d = la["elpd_i"] - lb["elpd_i"]
        tmp = pd.DataFrame({"agl_f": df_agl["agl_f"].astype(str), "animal_id": df_agl["animal_id"].astype(str), "d": d})
        rows = []
        for lvl in AGL_LEVELS:
            sub = tmp[tmp["agl_f"] == lvl]
            da = sub.groupby("animal_id")["d"].sum()
            se = float(np.sqrt(len(sub) * np.var(sub["d"], ddof=1)))
            rows.append(
                {
                    "agl_f": lvl, "family": fam, "comparison": lbl, "level": "Trial PSIS-LOO",
                    "n_trials": int(len(sub)), "delta_elpd": float(sub["d"].sum()), "se_delta": se,
                    "z_score": float(sub["d"].sum() / se) if se > 0 else np.nan,
                    "n_anim": int(len(da)), "n_anim_better": int((da > 0).sum()),
                }
            )
        return pd.DataFrame(rows)

    def strat_loio(ra: dict, rb: dict, lbl: str, fam: str) -> pd.DataFrame:
        rows = []
        for lvl in AGL_LEVELS:
            d = ra["elpd_ic"][lvl].to_numpy() - rb["elpd_ic"][lvl].to_numpy()
            d = d[np.isfinite(d)]
            se = float(np.sqrt(len(d) * np.var(d, ddof=1)))
            rows.append(
                {
                    "agl_f": lvl, "family": fam, "comparison": lbl, "level": "Individual PSIS-LOIO",
                    "n_trials": int((df_agl["agl_f"].astype(str) == lvl).sum()),
                    "delta_elpd": float(d.sum()), "se_delta": se,
                    "z_score": float(d.sum() / se) if se > 0 else np.nan,
                    "n_anim": int(len(d)), "n_anim_better": int(np.sum(d > 0)),
                }
            )
        return pd.DataFrame(rows)

    strat_tbl = pd.concat(
        [
            strat_trial(loos["S_cat_rs"], loos["S_base"], "S_cat_rs - S_base", "Beta"),
            strat_trial(loos["S_cat_rs"], loos["S_cat_ri"], "S_cat_rs - S_cat_ri", "Beta"),
            strat_trial(loos["B_cat_rs"], loos["B_base"], "B_cat_rs - B_base", "unwrap"),
            strat_trial(loos["A_simp_rs"], loos["A_base"], "A_simp_rs - A_base", "unwrap"),
            strat_loio(loio_beta["S_cat_rs"], loio_beta["S_base"], "S_cat_rs - S_base", "Beta"),
            strat_loio(loio_beta["S_cat_rs"], loio_beta["S_cat_ri"], "S_cat_rs - S_cat_ri", "Beta"),
            strat_loio(loio_vm["B_cat_rs"], loio_vm["B_base"], "B_cat_rs - B_base", "unwrap"),
            strat_loio(loio_vm["A_simp_rs"], loio_vm["A_base"], "A_simp_rs - A_base", "unwrap"),
        ],
        ignore_index=True,
    )
    strat_tbl.to_csv(TABLE_DIR / "03d_agl_elpd_stratified.csv", index=False)

    # Fig 8: ELPD comparison
    show_c = [
        "S_cat_rs - S_base", "S_lin_rs - S_base", "S_cat_rs - S_cat_ri",
        "B_cat_rs - B_base", "B_lin_rs - B_base", "B_cat_rs - B_cat_ri", "A_simp_rs - A_base",
    ]
    fig = plt.figure(figsize=(10.5, 8.2))
    gs = gridspec.GridSpec(2, 1, figure=fig, height_ratios=[1.1, 1.4], hspace=0.35)
    axA = fig.add_subplot(gs[0])
    axA.axvline(0.0, color=RULE, ls="--", lw=0.8)
    y_c = np.arange(len(show_c))[::-1]
    for ci, cname in enumerate(show_c):
        for lvl, col, dy in [("Individual PSIS-LOIO", BLUE, +0.16), ("Trial PSIS-LOO", AMBER, -0.16)]:
            r = pair_tbl[(pair_tbl["comparison"] == cname) & (pair_tbl["level"] == lvl)].iloc[0]
            axA.errorbar(
                r["delta_elpd"], y_c[ci] + dy, xerr=1.645 * r["se_delta"], fmt="o",
                color=col, capsize=3, lw=1.4, ms=5, label=lvl if ci == 0 else None,
            )
    axA.set_yticks(y_c)
    axA.set_yticklabels(show_c)
    axA.set_xlabel("Paired ΔELPD (± 1.645 SE, 90% interval)")
    axA.set_title("A. Overall paired pointwise ΔELPD", fontweight="bold", loc="left")
    axA.legend(loc="lower right")

    gs_bot = gridspec.GridSpecFromSubplotSpec(2, 2, subplot_spec=gs[1], wspace=0.22, hspace=0.36)
    s_comps = ["S_cat_rs - S_base", "S_cat_rs - S_cat_ri", "B_cat_rs - B_base", "A_simp_rs - A_base"]
    x_a = np.arange(len(AGL_LEVELS))
    for si, cname in enumerate(s_comps):
        axS = fig.add_subplot(gs_bot[si // 2, si % 2])
        axS.axhline(0.0, color=RULE, ls="--", lw=0.7)
        for lvl, col, dx in [("Individual PSIS-LOIO", BLUE, -0.12), ("Trial PSIS-LOO", AMBER, +0.12)]:
            sub = strat_tbl[(strat_tbl["comparison"] == cname) & (strat_tbl["level"] == lvl)]
            sub = sub.set_index("agl_f").reindex(AGL_LEVELS).reset_index()
            axS.errorbar(x_a + dx, sub["delta_elpd"], yerr=1.645 * sub["se_delta"],
                         fmt="o", color=col, capsize=2.5, lw=1.2, ms=4.5)
        axS.set_xticks(x_a)
        axS.set_xticklabels(AGL_LEVELS)
        axS.set_title(cname, fontweight="bold")
        if si % 2 == 0:
            axS.set_ylabel("Paired ΔELPD")
    fig.suptitle(
        f"Col de Jaman AGL model selection: Trial PSIS-LOO & Adaptive Individual PSIS-LOIO (n={df_agl['animal_id'].nunique()} moths)",
        fontweight="bold",
        fontsize=10.8,
        y=0.99,
    )
    save_fig(fig, PLOT_DIR, "08_agl_elpd_loo_loio_comparison")

    # Phase 5: Posterior predictions, contrasts & Figs 9-10
    res_S_rs = summarise_beta(idatas["S_cat_rs"], built["S_cat_rs"]["model"], "S_cat_rs (Random Slopes)")
    res_S_ri = summarise_beta(idatas["S_cat_ri"], built["S_cat_ri"]["model"], "S_cat_ri (Random Intercepts)")
    res_S_ln = summarise_beta(idatas["S_lin_rs"], built["S_lin_rs"]["model"], "S_lin_rs (Log-Linear RS)")
    pd.concat([res_S_rs["pred"], res_S_ri["pred"], res_S_ln["pred"]], ignore_index=True).to_csv(
        TABLE_DIR / "04_agl_beta_predictions.csv", index=False
    )
    pd.concat([res_S_rs["cont"], res_S_ri["cont"], res_S_ln["cont"]], ignore_index=True).to_csv(
        TABLE_DIR / "05_agl_beta_contrasts.csv", index=False
    )

    row_1000 = res_S_rs["cont"][res_S_rs["cont"]["contrast"] == "1000m - 10m"].iloc[0]
    print(
        f"Beta precision phi at 1000 m vs 10 m: dphi={row_1000['dphi']:.2f} "
        f"[{row_1000['dphi_lo90']:.2f}, {row_1000['dphi_hi90']:.2f}], "
        f"P(phi_1000 < phi_10)={row_1000['p_dphi_lt0']:.3f}"
    )

    # Per-animal AGL straightness curves (S_cat_rs)
    anim_ids = sorted(df_agl["animal_id"].astype(str).unique().tolist())
    an_grid = pd.DataFrame(
        [
            {
                "animal_id": aid,
                "session_id": df_agl.loc[df_agl["animal_id"].astype(str) == aid, "session_id"].astype(str).iloc[0],
                "agl_f": lvl,
                "agl100": int(lvl == "100m"),
                "agl1000": int(lvl == "1000m"),
                "trial_order_z": 0.0,
                "vr_c": 0.0,
            }
            for aid in anim_ids
            for lvl in AGL_LEVELS
        ]
    )
    # Use population + animal random effects (excluding session noise) directly from posterior
    post_S = idatas["S_cat_rs"].posterior
    b0 = np.asarray(post_S["Intercept"].transpose("chain", "draw").values, float).reshape(-1, 1)
    b100 = np.asarray(post_S["agl100"].transpose("chain", "draw").values, float).reshape(-1, 1)
    b1000 = np.asarray(post_S["agl1000"].transpose("chain", "draw").values, float).reshape(-1, 1)
    a_coords = [str(c) for c in post_S["1|animal_id"].coords["animal_id__factor_dim"].values]
    u0 = np.asarray(post_S["1|animal_id"].transpose("chain", "draw", ...).values, float).reshape(-1, len(a_coords))
    u100 = np.asarray(post_S["agl100|animal_id"].transpose("chain", "draw", ...).values, float).reshape(-1, len(a_coords))
    u1000 = np.asarray(post_S["agl1000|animal_id"].transpose("chain", "draw", ...).values, float).reshape(-1, len(a_coords))
    from scipy.special import expit

    anim_S_rows = []
    for i, aid in enumerate(a_coords):
        for lvl, x1, x2 in [("10m", 0.0, 0.0), ("100m", 1.0, 0.0), ("1000m", 0.0, 1.0)]:
            eta = b0[:, 0] + u0[:, i] + x1 * (b100[:, 0] + u100[:, i]) + x2 * (b1000[:, 0] + u1000[:, i])
            iv = interval_row(expit(eta), prob=0.90)
            anim_S_rows.append({"animal_id": aid, "agl_f": lvl, "R_mean": iv["mean"], "R_lo90": iv["low"], "R_hi90": iv["high"]})
    anim_S_tbl = pd.DataFrame(anim_S_rows)

    # Fig 9: Beta straightness & precision
    fig, axes = plt.subplots(2, 2, figsize=(10.8, 7.6))
    ax = axes[0, 0]
    p_rs = res_S_rs["pred"].set_index("agl_f").reindex(AGL_LEVELS).reset_index()
    for i, r in p_rs.iterrows():
        ax.errorbar(i, r["R_mean"], yerr=[[r["R_mean"] - r["R_lo90"]], [r["R_hi90"] - r["R_mean"]]],
                    fmt="o", color=AGL_COLS[r["agl_f"]], capsize=4, lw=1.6, ms=6.5)
    ax.set_xticks(x_a)
    ax.set_xticklabels(AGL_LEVELS)
    ax.set_ylim(0.25, 0.65)
    ax.set_ylabel("Predicted E[R_rot_b5]")
    ax.set_title("A. Predicted mean straightness (S_cat_rs, 90% HDI)", fontweight="bold", loc="left")

    ax = axes[0, 1]
    ax.axvline(0.0, color=RULE, ls="--", lw=0.8)
    c_ord = ["100m - 10m", "1000m - 10m", "1000m - 100m"]
    y_c = np.arange(len(c_ord))[::-1]
    for ci, cnm in enumerate(c_ord):
        for res_m, col, dy, lbl in [
            (res_S_rs["cont"], BLUE, +0.14, "Random Slopes"),
            (res_S_ri["cont"], GREY, -0.14, "Random Intercepts"),
        ]:
            r = res_m[res_m["contrast"] == cnm].iloc[0]
            ax.errorbar(r["dR"], y_c[ci] + dy, xerr=[[r["dR"] - r["dR_lo90"]], [r["dR_hi90"] - r["dR"]]],
                        fmt="o", color=col, capsize=3, lw=1.4, ms=5, label=lbl if ci == 0 else None)
            if lbl == "Random Slopes":
                ax.text(r["dR_hi90"] + 0.008, y_c[ci] + dy, f"P(>0)={r['p_gt0']:.2f}", va="center", fontsize=7.5, color=BLUE)
    ax.set_yticks(y_c)
    ax.set_yticklabels(c_ord)
    ax.set_xlabel("ΔE[R_rot_b5] (90% HDI)")
    ax.set_title("B. Pairwise ΔR contrasts: RS vs. RI", fontweight="bold", loc="left")
    ax.margins(x=0.28)
    ax.legend(loc="lower right")

    ax = axes[1, 0]
    for aid, grp in anim_S_tbl.groupby("animal_id"):
        grp = grp.set_index("agl_f").reindex(AGL_LEVELS)
        ax.plot(x_a, grp["R_mean"], color=BLUE, alpha=0.65, lw=1.1)
        for i, lvl in enumerate(AGL_LEVELS):
            ax.scatter(i, grp.loc[lvl, "R_mean"], s=20, color=AGL_COLS[lvl], zorder=4)
    ax.set_xticks(x_a)
    ax.set_xticklabels(AGL_LEVELS)
    ax.set_ylabel("Animal E[R_rot_b5]")
    ax.set_title(f"C. Posterior per-animal AGL straightness curves (n={len(a_coords)} moths)", fontweight="bold", loc="left")

    ax = axes[1, 1]
    for i, r in p_rs.iterrows():
        ax.errorbar(i, r["phi_mean"], yerr=[[r["phi_mean"] - r["phi_lo90"]], [r["phi_hi90"] - r["phi_mean"]]],
                    fmt="o", color=AGL_COLS[r["agl_f"]], capsize=4, lw=1.6, ms=6.5)
    ax.set_xticks(x_a)
    ax.set_xticklabels(AGL_LEVELS)
    ax.set_ylim(0.0, None)
    ax.set_ylabel("Beta precision φ (90% HDI)")
    ax.set_title(f"D. Beta precision φ across AGL (P[φ1000 < φ10]={row_1000['p_dphi_lt0']:.3f})", fontweight="bold", loc="left")

    fig.suptitle("Within-trial path straightness & precision across AGL — Hierarchical Beta (S_cat_rs)",
                 fontweight="bold", fontsize=11, y=0.99)
    fig.tight_layout()
    save_fig(fig, PLOT_DIR, "09_agl_posterior_straightness_and_contrasts")

    # Model B, A & D_turn circular summaries & Fig 10
    res_B_rs = summarise_vm(idatas["B_cat_rs"], built["B_cat_rs"]["model"], df_agl, "B_cat_rs (Retention RS)")
    res_B_ri = summarise_vm(idatas["B_cat_ri"], built["B_cat_ri"]["model"], df_agl, "B_cat_ri (Retention RI)")
    res_A_rs = summarise_vm(idatas["A_simp_rs"], built["A_simp_rs"]["model"], df_agl, "A_simp_rs (World-Frame RS)")
    vm_preds = [res_B_rs["pred"], res_B_ri["pred"], res_A_rs["pred"]]
    vm_conts = [res_B_rs["cont"], res_B_ri["cont"], res_A_rs["cont"]]
    vm_anims = [res_B_rs["anim"], res_A_rs["anim"]]
    if "D_turn_rs" in turn_idatas:
        res_D_rs = summarise_vm(turn_idatas["D_turn_rs"], turn_built["D_turn_rs"]["model"], df_turn, "D_turn_rs (Within-Trial RS)")
        vm_preds.append(res_D_rs["pred"])
        vm_conts.append(res_D_rs["cont"])
        vm_anims.append(res_D_rs["anim"])
    pd.concat(vm_preds, ignore_index=True).to_csv(TABLE_DIR / "06_agl_vm_predictions.csv", index=False)
    pd.concat(vm_conts, ignore_index=True).to_csv(TABLE_DIR / "07_agl_vm_contrasts.csv", index=False)
    pd.concat(vm_anims, ignore_index=True).to_csv(TABLE_DIR / "08_agl_animal_directions.csv", index=False)

    anim_ord = df_agl["animal_id"].value_counts().index.astype(str).tolist()
    aB = res_B_rs["anim"].set_index("animal_id").loc[anim_ord].reset_index()
    aA = res_A_rs["anim"].set_index("animal_id").loc[anim_ord].reset_index()
    y_an = np.arange(len(anim_ord))[::-1]

    fig = plt.figure(figsize=(11.0, 7.8))
    gs = gridspec.GridSpec(2, 2, figure=fig, height_ratios=[1.0, 1.35], wspace=0.28, hspace=0.36)

    axA = fig.add_subplot(gs[0, 0])
    for res_m, col, dx, lbl in [
        (res_B_rs["pred"], BLUE, -0.08, "B_cat_rs (Retention RS)"),
        (res_A_rs["pred"], AMBER, +0.08, "A_simp_rs (World-Frame RS)"),
    ]:
        sub = res_m.set_index("agl_f").reindex(AGL_LEVELS).reset_index()
        axA.errorbar(
            x_a + dx, sub["kappa_mean"],
            yerr=[sub["kappa_mean"] - sub["kappa_lo90"], sub["kappa_hi90"] - sub["kappa_mean"]],
            fmt="-o", color=col, capsize=3.5, lw=1.5, ms=5.5, label=lbl,
        )
    axA.set_xticks(x_a)
    axA.set_xticklabels(AGL_LEVELS)
    axA.set_ylim(0.0, None)
    axA.set_ylabel("Predicted κ (90% HDI)")
    axA.set_title("A. Predicted across-trial concentration κ", fontweight="bold", loc="left")
    axA.legend(loc="upper left", fontsize=7.8)

    axB = fig.add_subplot(gs[0, 1])
    axB.axvline(0.0, color=RULE, ls="--", lw=0.8)
    for ci, cnm in enumerate(c_ord):
        for res_m, col, dy, lbl in [
            (res_B_rs["cont"], BLUE, +0.14, "B_cat_rs (Retention RS)"),
            (res_A_rs["cont"], AMBER, -0.14, "A_simp_rs (World-Frame RS)"),
        ]:
            r = res_m[res_m["contrast"] == cnm].iloc[0]
            axB.errorbar(r["dkappa"], y_c[ci] + dy, xerr=[[r["dkappa"] - r["dkappa_lo90"]], [r["dkappa_hi90"] - r["dkappa"]]],
                         fmt="o", color=col, capsize=3, lw=1.4, ms=5, label=lbl if ci == 0 else None)
    axB.set_yticks(y_c)
    axB.set_yticklabels(c_ord)
    axB.set_xlabel("Δκ (90% HDI)")
    axB.set_title("B. Pairwise Δκ contrasts across AGL", fontweight="bold", loc="left")
    axB.legend(loc="lower right", fontsize=7.8)

    axC = fig.add_subplot(gs[1, 0])
    axC.axvline(0.0, color=RULE, ls="--", lw=0.8)
    axC.errorbar(aB["mu_deg"], y_an, xerr=[aB["mu_deg"] - aB["mu_lo90"], aB["mu_hi90"] - aB["mu_deg"]],
                 fmt="none", ecolor=BLUE, capsize=2.5, lw=1.1)
    axC.scatter(aB["mu_deg"], y_an, s=14 + 0.6 * aB["n_qc"], color=BLUE, zorder=4)
    axC.set_yticks(y_an)
    axC.set_yticklabels(aB["animal_id"], fontsize=7.8)
    axC.set_xlabel("Mean turn from start (deg, 90% HDI)")
    axC.set_ylabel("Animal ID")
    axC.set_title(f"C. Per-animal turning bias μ_ret (R_between={res_B_rs['R_between']['mean']:.2f})",
                  fontweight="bold", loc="left")

    axD = fig.add_subplot(gs[1, 1])
    mu360 = np.mod(aA["mu_deg"].to_numpy(), 360.0)
    lo360 = mu360 + (aA["mu_lo90"].to_numpy() - aA["mu_deg"].to_numpy())
    hi360 = mu360 + (aA["mu_hi90"].to_numpy() - aA["mu_deg"].to_numpy())
    axD.errorbar(mu360, y_an, xerr=[mu360 - lo360, hi360 - mu360], fmt="none", ecolor=AMBER, capsize=2.5, lw=1.1)
    axD.scatter(mu360, y_an, s=14 + 0.6 * aA["n_qc"], color=AMBER, zorder=4)
    axD.set_yticks(y_an)
    axD.set_yticklabels([])
    axD.set_xticks([0, 90, 180, 270, 360])
    axD.set_xticklabels(["0° N", "90° E", "180° S", "270° W", "360° N"])
    axD.set_xlabel("World-frame bearing (deg, 90% HDI)")
    axD.set_title(f"D. Per-animal world-frame μ_world (R_between={res_A_rs['R_between']['mean']:.2f})",
                  fontweight="bold", loc="left")

    fig.suptitle(
        f"Across-trial heading stability & orientation across AGL — unwrap von Mises (n={len(anim_ord)} moths)",
        fontweight="bold",
        fontsize=10.8,
        y=0.99,
    )
    save_fig(fig, PLOT_DIR, "10_agl_posterior_circular_kappa_and_mu")
    print(f"\nPython vr_agl_straightness pipeline complete. Figures in {PLOT_DIR} | Tables in {TABLE_DIR}")
    return {"env": env_tbl, "diagnostics": diag_agl, "loo": loo_all, "loio": loio_all}


def main() -> None:
    parser = argparse.ArgumentParser(description="Python unwrap VR AGL straightness & circular orientation pipeline.")
    parser.add_argument("--force-refit", action="store_true", help="Ignore cached NetCDF fits.")
    parser.add_argument("--all-animals", action="store_true", help="Do not restrict to complete-design (all 3 AGL) moths.")
    parser.add_argument("--matched-triplets", action="store_true", help="Restrict to exact matched 10/100/1000m triplets (in_agl_triplet == True).")
    parser.add_argument("--use-late-r", action="store_true", help="Use second-half late_R as the Beta straightness outcome.")
    add_selection_cli_args(parser)
    args = parser.parse_args()
    sel_kw = dict(
        dates=args.dates,
        animals=args.animals,
        sessions=args.sessions,
        trials=args.trials,
        min_session_trial=args.min_session_trial,
        max_session_trial=args.max_session_trial,
        include_csv=args.include_csv,
        source_dir=args.source_dir,
    )
    run_pipeline(
        force_refit=args.force_refit,
        filter_complete=not args.all_animals,
        apply_auto_qc=not args.no_auto_qc,
        matched_triplets=args.matched_triplets,
        use_late_r=args.use_late_r,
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
