"""Long-distance (40-min moving-sky) VR flight analysis for Acherontia atropos.

Combines Codex's reconciled 6,304-minute / 210-trial / 15-moth dataset
(`cache/codex_reconciled/long_minutes.csv` & `long_trials.csv`) with:
  1. Descriptive & paired whole-moth bootstrap / exact sign-flip analyses:
       * Timescale decay: 1-min R vs whole-trial R, and 0-5 min vs 35-40 min
       * Sky-rotation coverage audit (within-trial sky span & overnight span)
       * World-fixed vs moving-sky reference frame (direction R, unit-R, 180° axial R2)
  2. Hierarchical Bayesian modelling via Bambi + PyMC + `unwrap` + GPU PSIS-LOIO:
       * Model L_beta_time (Hierarchical Beta on 1-min R across elapsed flight time
         0-40 min with animal random intercepts & slopes and time-varying precision phi)
       * Model L_world vs L_sky (Hierarchical `unwrap` von Mises on trial-level
         mean bearings in World-fixed vs Sky-relative frames — both unipolar &
         180° axial — ranked directly by out-of-sample Individual PSIS-LOIO +
         lag 1-3 residual circular autocorrelation & axial_R PPC!).

Usage (from repository root DeathsheadMigration/):
  python python/vr_long_distance.py --cores 15 --loio-backend jax --loio-float32
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import Any

import arviz as az
import bambi as bmb
import matplotlib.gridspec as gridspec
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from vr_unwrap_common import (  # noqa: E402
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
    add_selection_cli_args,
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
    resultant,
    ring_axes,
    ring_curve,
    save_fig,
    von_mises_kde,
    wrap_pi,
)

# ── 0. Configuration ──────────────────────────────────────────────────────────

MIN_CSV = Path("cache/codex_reconciled/long_minutes.csv")
TRIAL_CSV = Path("cache/codex_reconciled/long_trials.csv")
CACHE_DIR = Path("cache")
PLOT_DIR = CACHE_DIR / "vr_plots" / "long_py"
TABLE_DIR = PLOT_DIR / "tables"

SEED = 20261229
CHAINS = 4
CORES = 4
DRAWS = 2000
TUNE = 1500
N_BOOT = 20000


# ── 1. Descriptive & Reference-Frame Summary (World vs Moving Sky) ───────────

def _measure_frame_group(g: pd.DataFrame) -> dict[str, float]:
    out: dict[str, float] = {
        "minutes": float(len(g)),
        "mean_minute_R": float(g["R"].mean()),
        "sky_span_deg": float(np.rad2deg(np.ptp(np.unwrap(np.deg2rad(g["sky_node"].to_numpy(float)))))),
    }
    for pref, rcol, acol, axcol in [
        ("world", "R", "bearing", "axis"),
        ("sky", "sky_R", "sky_bearing", "sky_axis"),
    ]:
        a = wrap_pi(np.deg2rad(g[acol].to_numpy(float)))
        b = wrap_pi(2.0 * np.deg2rad(g[axcol].to_numpy(float)))
        z = np.mean(g[rcol].to_numpy(float) * np.exp(1j * a))
        z2 = np.mean(g[rcol + "2"].to_numpy(float) * np.exp(1j * b))
        out.update(
            {
                f"{pref}_R": float(abs(z)),
                f"{pref}_deg": float(np.rad2deg(np.angle(z)) % 360.0),
                f"{pref}_R2": float(abs(z2)),
                f"{pref}_axis": float((np.rad2deg(np.angle(z2)) % 360.0) / 2.0),
                f"{pref}_unit_R": float(resultant(a)),
                f"{pref}_unit_deg": float(np.rad2deg(circ_mean_rad(a)) % 360.0),
            }
        )
    for m in ("R", "R2", "unit_R"):
        out[f"delta_{m}"] = out[f"world_{m}"] - out[f"sky_{m}"]
    return out


def summarise_long_descriptive(m: pd.DataFrame, t: pd.DataFrame) -> dict[str, pd.DataFrame]:
    trial_rows, sess_rows = [], []
    for key, g in m.sort_values("run_s").groupby("key", sort=False):
        meta = {
            "session_id": str(key),
            "date": str(g["date"].iloc[0]),
            "animal_id": str(int(g["animal_id"].iloc[0])),
            "seed_mode": str(g["seed_mode"].iloc[0]),
        }
        for tid, h in g.groupby("trial_id", sort=False):
            row = {
                **meta,
                "trial_id": str(tid),
                "session_trial_order": int(h["order"].iloc[0]),
                **_measure_frame_group(h),
            }
            trial_rows.append(row)
        s = {
            **meta,
            "trials": int(g["trial_id"].nunique()),
            "trials10": int((g.groupby("trial_id").size() >= 10).sum()),
            **_measure_frame_group(g),
        }
        s["informative"] = bool(s["trials10"] >= 5 and s["sky_span_deg"] >= 60.0)
        sess_rows.append(s)

    by_trial = pd.DataFrame(trial_rows)
    by_session = pd.DataFrame(sess_rows)
    active = by_session[by_session["informative"]].copy()
    within = by_trial[by_trial["minutes"] >= 10].copy()

    # Paired first 5 min (0-4) vs last 5 min (35-39) within each 40-min trial
    blocks = (
        m.assign(block=m["min_bin"] // 5)
        .groupby(["animal_id", "trial_id", "block"])["R"]
        .agg(["mean", "size"])
    )
    paired = blocks.loc[blocks["size"] >= 3, "mean"].unstack()
    if 0 in paired.columns and 7 in paired.columns:
        paired = paired[[0, 7]].dropna().rename(columns={0: "start_R", 7: "end_R"})
        paired["change"] = paired["end_R"] - paired["start_R"]
    else:
        paired = pd.DataFrame(columns=["start_R", "end_R", "change"])

    per = m.groupby("animal_id").agg(
        minutes=("R", "size"),
        mean_minute_R=("R", "mean"),
        trials=("trial_id", "nunique"),
        sessions=("key", "nunique"),
    )
    per["mean_trial_R"] = t.groupby("animal_id")["R"].mean()
    per.index = per.index.astype(int).astype(str)
    if len(paired) > 0:
        p_idx = paired.copy()
        p_idx.index = p_idx.index.set_levels(p_idx.index.levels[0].astype(int).astype(str), level=0)
        per["paired_trials"] = p_idx.groupby(level=0).size().reindex(per.index, fill_value=0)
        per = per.join(p_idx.groupby(level=0).mean())
    else:
        per["paired_trials"] = 0

    dcols = ["delta_R", "delta_R2", "delta_unit_R"]
    for pref, d in [("session", active), ("trial", within)]:
        if len(d) > 0:
            per = per.join(d.groupby("animal_id")[dcols].mean().add_prefix(f"{pref}_"))

    nightly = active.groupby(["date", "animal_id"])[dcols].mean().reset_index()
    by_night = nightly.groupby("date")[dcols].mean()
    by_night.insert(0, "animals", nightly.groupby("date").size())

    rng = np.random.default_rng(SEED)
    stat_rows = []
    for col in per.drop(columns=["minutes", "trials", "sessions", "paired_trials"]).columns:
        v = per[col].dropna().to_numpy(float)
        if len(v) < 2:
            continue
        picks = rng.integers(0, len(v), (N_BOOT, len(v)))
        boot = v[picks].mean(axis=1)
        lo95, lo90, hi90, hi95 = np.quantile(boot, [0.025, 0.05, 0.95, 0.975])
        p_flip = np.nan
        if (col == "change" or "delta" in col) and len(v) <= 18:
            signs = 2 * ((np.arange(2 ** len(v))[:, None] >> np.arange(len(v))) % 2) - 1
            p_flip = float((np.abs(signs @ v) >= abs(v.sum()) - 1e-10).mean())
        stat_rows.append(
            {
                "metric": col,
                "animals": int(len(v)),
                "mean": float(v.mean()),
                "median": float(np.median(v)),
                "lo90": float(lo90),
                "hi90": float(hi90),
                "lo95": float(lo95),
                "hi95": float(hi95),
                "positive": int((v > 0).sum()),
                "sign_flip_p": p_flip,
                "loo_min": float((v.sum() - v.max()) / (len(v) - 1)),
                "loo_max": float((v.sum() - v.min()) / (len(v) - 1)),
            }
        )
    summary = pd.DataFrame(stat_rows)
    time_by_moth = (
        m.groupby(["animal_id", "min_bin"])["R"]
        .agg(["size", "mean"])
        .rename(columns={"size": "n_trials", "mean": "mean_R"})
        .reset_index()
    )
    return {
        "by_trial": by_trial,
        "by_session": by_session,
        "by_moth": per.reset_index(),
        "by_night": by_night.reset_index(),
        "time_by_moth": time_by_moth,
        "ends_paired": paired.reset_index(),
        "summary": summary,
    }


# ── 2. Hierarchical Bayesian Models (Beta Time-Course + unwrap World vs Sky) ─

def build_long_beta_time_model(m: pd.DataFrame, with_time: bool = True) -> dict[str, Any]:
    """Hierarchical Beta model of 1-min straightness R across elapsed flight time (0-40 min)."""
    df = m.copy()
    df["animal_id"] = pd.Categorical(df["animal_id"].astype(int).astype(str))
    df["session_id"] = pd.Categorical(df["key"].astype(str))
    df["R_beta"] = np.clip(df["R"].to_numpy(float), 1e-5, 1.0 - 1e-5)
    df["min_z"] = (df["min_bin"].to_numpy(float) - 19.5) / 11.5

    mu_int = bmb.Prior("Normal", mu=0.0, sigma=1.0)
    mu_b = bmb.Prior("Normal", mu=0.0, sigma=0.5)
    mu_re = bmb.Prior("Normal", mu=0.0, sigma=bmb.Prior("HalfNormal", sigma=0.6), noncentered=True)
    mu_slp = bmb.Prior("Normal", mu=0.0, sigma=bmb.Prior("HalfNormal", sigma=0.35), noncentered=True)
    phi_int = bmb.Prior("Normal", mu=1.0, sigma=0.7)
    phi_b = bmb.Prior("Normal", mu=0.0, sigma=0.4)
    phi_re = bmb.Prior("Normal", mu=0.0, sigma=bmb.Prior("HalfNormal", sigma=0.4), noncentered=True)

    if with_time:
        form = bmb.Formula(
            "R_beta ~ 1 + min_z + (1 + min_z | animal_id) + (1 | session_id)",
            "kappa ~ 1 + min_z + (1 | animal_id) + (1 | session_id)",
        )
        priors = {
            "Intercept": mu_int, "min_z": mu_b,
            "1|animal_id": mu_re, "min_z|animal_id": mu_slp, "1|session_id": mu_re,
            "kappa": {"Intercept": phi_int, "min_z": phi_b, "1|animal_id": phi_re, "1|session_id": phi_re},
        }
        name = "L_beta_time"
    else:
        form = bmb.Formula(
            "R_beta ~ 1 + (1 | animal_id) + (1 | session_id)",
            "kappa ~ 1 + (1 | animal_id) + (1 | session_id)",
        )
        priors = {
            "Intercept": mu_int, "1|animal_id": mu_re, "1|session_id": mu_re,
            "kappa": {"Intercept": phi_int, "1|animal_id": phi_re, "1|session_id": phi_re},
        }
        name = "L_beta_base"

    model = bmb.Model(
        form, df, family="beta", priors=priors,
        noncentered=False, center_predictors=False, categorical=["animal_id", "session_id"],
    )
    model.build()
    return {"name": name, "model": model, "df": df, "y": "R_beta", "family": "beta", "circ": ()}


def build_long_vm_frame_model(df_tr: pd.DataFrame, y_col: str, name: str) -> dict[str, Any]:
    """Hierarchical unwrap von Mises model of trial-level headings in World or Sky frame."""
    mu_re = bmb.Prior("VonMises", mu=0.0, kappa=bmb.Prior("LogNormal", mu=float(np.log(1.5)), sigma=0.5))
    k_int = bmb.Prior("Normal", mu=float(inverse_softplus(0.4)), sigma=1.0)
    k_re = bmb.Prior("Normal", mu=0.0, sigma=bmb.Prior("HalfNormal", sigma=0.5), noncentered=True)

    form = bmb.Formula(
        f"{y_col} ~ 1 + (1 | animal_id)",
        "kappa ~ 1 + (1 | animal_id) + (1 | session_id)",
    )
    priors = {
        "Intercept": CircularUniformPrior(),
        "1|animal_id": mu_re,
        "kappa": {"Intercept": k_int, "1|animal_id": k_re, "1|session_id": k_re},
    }
    model = bmb.Model(
        form, df_tr, family="vonmises", priors=priors,
        link={"mu": "identity", "kappa": BAMBI_LINKS["softplus"]},
        noncentered=False, center_predictors=False, categorical=["animal_id", "session_id"],
    )
    model.build()
    return {"name": name, "model": model, "df": df_tr, "y": y_col, "family": "vonmises", "circ": ("Intercept", "1|animal_id")}


# ── 3. Plotting ───────────────────────────────────────────────────────────────

def plot_long_figures(
    m: pd.DataFrame,
    tables: dict[str, pd.DataFrame],
    beta_pred: pd.DataFrame,
    vm_sum: pd.DataFrame,
    loio_cmp: pd.DataFrame,
    ac_tbl: pd.DataFrame,
) -> None:
    p = tables["by_moth"]
    tm = tables["time_by_moth"]
    tr = tables["by_trial"].query("minutes >= 10")
    q = p.dropna(subset=["session_delta_R"]).sort_values("session_delta_R").copy()

    # Fig 1: Overview (timescale decay, 0-5 vs 35-40 min, sky span, world vs sky)
    fig, axes = plt.subplots(2, 2, figsize=(11.2, 8.0))
    by_min = tm.pivot(index="min_bin", columns="animal_id", values="mean_R")

    ax = axes[0, 0]
    ax.plot(by_min.index + 0.5, by_min, lw=0.65, color=GREY, alpha=0.4)
    ax.plot(by_min.index + 0.5, by_min.mean(axis=1), color=INK, lw=1.6, ls="--", label="Observed equal-moth mean")
    ax.fill_between(beta_pred["minute"], beta_pred["R_lo90"], beta_pred["R_hi90"], color=BLUE, alpha=0.22, label="Beta model 90% HDI")
    ax.plot(beta_pred["minute"], beta_pred["R_mean"], color=BLUE, lw=2.0, label="Hierarchical Beta mean")
    ax.set(xlim=(0, 40), ylim=(0, 1), xlabel="Minutes since reset", ylabel="One-minute straightness R")
    ax.set_title("A. One-minute straightness across 40-min flights", fontweight="bold", loc="left")
    ax.legend(fontsize=7.6, loc="lower left")

    ax = axes[0, 1]
    matched = p.dropna(subset=["change"])
    for row in matched.itertuples():
        ax.plot([0, 1], [row.start_R, row.end_R], color=GREY, lw=0.9, marker="o", ms=3.5, alpha=0.75)
    ax.plot([0, 1], [matched["start_R"].mean(), matched["end_R"].mean()], color=BLUE, lw=2.2, marker="o", ms=6)
    ax.set(xlim=(-0.3, 1.3), ylim=(0, 1), xticks=[0, 1], xticklabels=["0–5 min", "35–40 min"], ylabel="Mean one-minute R")
    ax.set_title(f"B. Paired start vs end ({int(matched['paired_trials'].sum())} trials, {len(matched)} moths)", fontweight="bold", loc="left")

    ax = axes[1, 0]
    ax.hist(tr["sky_span_deg"], bins=np.arange(0, 10, 0.5), color=GREY, edgecolor="white")
    med_sky = float(tr["sky_span_deg"].median())
    ax.axvline(med_sky, ls="--", color=BLUE, lw=1.6)
    ax.text(med_sky + 0.25, ax.get_ylim()[1] * 0.85, f"Median = {med_sky:.1f}°", color=BLUE, fontweight="bold")
    ax.set(xlim=(0, 9.5), xlabel="Simulated sky rotation per trial (deg)", ylabel="Trials (≥ 10 valid min)")
    ax.set_title("C. Within-trial sky movement (time-compensation limit)", fontweight="bold", loc="left")

    ax = axes[1, 1]
    ax.axhline(0.0, color=RULE, ls="--", lw=0.8)
    x = np.arange(len(q))
    ax.scatter(x - 0.12, q["session_delta_R"], s=34, color=BLUE, label="Direction (R)")
    ax.scatter(x + 0.12, q["session_delta_R2"], s=34, marker="D", color=AMBER, label="180° Axis (R2)")
    ax.set(xticks=x, xticklabels=q["animal_id"].astype(str), ylabel="World R − Sky R", xlabel="Moth ID (informative sessions ≥ 60° sky span)")
    ax.set_title("D. World-fixed vs moving-sky overnight consistency", fontweight="bold", loc="left")
    ax.legend(fontsize=8, loc="upper left")

    fig.suptitle(
        f"Long-distance VR flights (n = {len(p)} moths, {int(m['trial_id'].nunique())} trials, {len(m):,} minutes)",
        fontweight="bold", fontsize=11, y=0.99,
    )
    fig.tight_layout()
    save_fig(fig, PLOT_DIR, "01_long_overview_timescales_and_frames")

    # Fig 2: Paired World vs Sky circular rings per moth
    groups = list(m.groupby("animal_id"))
    theta = np.linspace(-np.pi, np.pi, 241)
    nrows = int(np.ceil(len(groups) / 3))
    fig = plt.figure(figsize=(11.4, 2.2 * nrows + 1.0))
    gs = gridspec.GridSpec(nrows, 3, figure=fig, wspace=0.14, hspace=0.34)
    for i, (aid, g) in enumerate(groups):
        sub_gs = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[i // 3, i % 3], wspace=0.05)
        for j, (col, col_hex, lbl) in enumerate([("bearing", BLUE, "World"), ("sky_bearing", AMBER, "Sky")]):
            ang = wrap_pi(np.deg2rad(g[col].to_numpy(float)))
            ax = ring_axes(fig, sub_gs[0, j], labels=("", "", "", ""), outer_ylim=2.2)
            ring_curve(ax, theta, von_mises_kde(ang, theta, 8.0), col_hex, scale=0.82)
            ax.scatter(ang, np.full_like(ang, RIM_RING), s=4, color=DATA, alpha=0.25, lw=0)
            ax.text(0, 0, f"{lbl}\nR={resultant(ang):.2f}", ha="center", va="center", fontsize=6.8)
            if j == 0:
                ax.set_title(f"Moth {int(aid)} ({len(g)} min)", loc="left", fontsize=8.5, fontweight="bold", pad=4)
    fig.suptitle("Per-moth 1-minute bearings in World-fixed (blue) vs Moving-sky (amber) frames", fontweight="bold", fontsize=11, y=0.995)
    save_fig(fig, PLOT_DIR, "02_long_world_vs_sky_rings")

    # Fig 3: Bayesian unwrap World vs Sky concentration, LOIO comparison, and lag autocorrelation
    fig, axes = plt.subplots(1, 3, figsize=(11.4, 3.8))

    ax = axes[0]
    y_m = np.arange(len(vm_sum))[::-1]
    for i, r in vm_sum.iterrows():
        col = BLUE if "world" in r["model"] else AMBER
        ax.errorbar(
            r["mrl_mean"], y_m[i],
            xerr=[[r["mrl_mean"] - r["mrl_lo90"]], [r["mrl_hi90"] - r["mrl_mean"]]],
            fmt="o", color=col, capsize=3, lw=1.5, ms=5.5,
        )
    ax.set_yticks(y_m)
    ax.set_yticklabels(vm_sum["label"], fontsize=8)
    ax.set_xlim(0, None)
    ax.set_xlabel("Predicted across-trial R (90% HDI)")
    ax.set_title("A. Hierarchical unwrap consistency", fontweight="bold", loc="left")

    ax = axes[1]
    ax.axvline(0.0, color=RULE, ls="--", lw=0.8)
    # Pair World vs Sky on unipolar and axial LOIO
    p_rows = []
    for fam, w_nm, s_nm, lbl in [
        ("unipolar", "L_world", "L_sky", "Unipolar: World − Sky"),
        ("axial", "L_world_axial", "L_sky_axial", "180° Axial: World − Sky"),
    ]:
        sub = loio_cmp[loio_cmp["model"].isin([w_nm, s_nm])].set_index("model")
        if w_nm in sub.index and s_nm in sub.index:
            d = float(sub.loc[w_nm, "elpd_loio"] - sub.loc[s_nm, "elpd_loio"])
            se = float(np.hypot(sub.loc[w_nm, "se_loio"], sub.loc[s_nm, "se_loio"]))
            p_rows.append((lbl, d, se))
    if p_rows:
        yp = np.arange(len(p_rows))[::-1]
        for i, (lbl, d, se) in enumerate(p_rows):
            ax.errorbar(d, yp[i], xerr=1.645 * se, fmt="o", color=BLUE, capsize=3, lw=1.5, ms=5.5)
        ax.set_yticks(yp)
        ax.set_yticklabels([r[0] for r in p_rows], fontsize=8)
    ax.set_xlabel("ΔELPD LOIO (World − Sky)")
    ax.set_title("B. Out-of-sample LOIO comparison", fontweight="bold", loc="left")

    ax = axes[2]
    ax.axhline(0.0, color=RULE, ls="--", lw=0.8)
    if len(ac_tbl) > 0:
        m_list = list(ac_tbl["model"].unique())
        first_ac = ac_tbl[ac_tbl["model"] == m_list[0]].sort_values("lag")
        ax.fill_between(first_ac["lag"], first_ac["null_lo90"], first_ac["null_hi90"], color=GREY, alpha=0.22, label="90% null")
        offs = np.linspace(-0.18, 0.18, len(m_list))
        cols = [BLUE, AMBER, "#1b9e77", "#7570b3"]
        for mi, mnm in enumerate(m_list):
            sub = ac_tbl[ac_tbl["model"] == mnm].sort_values("lag")
            ax.errorbar(
                sub["lag"] + offs[mi], sub["mean"],
                yerr=[sub["mean"] - sub["lo90"], sub["hi90"] - sub["mean"]],
                fmt="o", color=cols[mi % len(cols)], capsize=2.5, lw=1.2, ms=4.5, label=mnm,
            )
        ax.set_xticks(sorted(ac_tbl["lag"].unique()))
        ax.set_xticklabels([f"Lag {int(l)}" for l in sorted(ac_tbl["lag"].unique())])
        ax.legend(fontsize=7.2, loc="upper right")
    ax.set_ylabel("Residual circular autocorr.")
    ax.set_title("C. Trial-to-trial residual lag check", fontweight="bold", loc="left")

    fig.suptitle("Bayesian unwrap & Beta inference for long-distance VR flights", fontweight="bold", fontsize=11, y=1.01)
    fig.tight_layout()
    save_fig(fig, PLOT_DIR, "03_long_bayesian_frames_and_diagnostics")


# ── 4. Main Execution Pipeline ────────────────────────────────────────────────

def run_pipeline(
    *,
    force_refit: bool = False,
    n_jobs: int = 15,
    sampler: str = "nutpie",
    loio_backend: str = "auto",
    loio_float32: bool = False,
) -> dict[str, Any]:
    apply_unwrap_style()
    PLOT_DIR.mkdir(parents=True, exist_ok=True)
    TABLE_DIR.mkdir(parents=True, exist_ok=True)
    env_tbl = record_environment(TABLE_DIR, SEED)

    if not MIN_CSV.exists() or not TRIAL_CSV.exists():
        raise FileNotFoundError(
            f"Missing {MIN_CSV} or {TRIAL_CSV}. Run `python python/vr_import_codex.py` first."
        )
    m = pd.read_csv(MIN_CSV)
    t = pd.read_csv(TRIAL_CSV)
    print(f"Loaded Long-Distance data: {len(m):,} minutes, {len(t)} trials, {m['animal_id'].nunique()} moths, {m['key'].nunique()} sessions")

    tables = summarise_long_descriptive(m, t)
    for nm, df_out in tables.items():
        df_out.to_csv(TABLE_DIR / f"01_long_{nm}.csv", index=False)
    print("\nDescriptive Long-Distance summary (equal-moth bootstrap):\n", tables["summary"].round(4).to_string(index=False))

    # 1. Hierarchical Beta model of 1-min R across flight time (0-40 min)
    diag_rows = []
    beta_time = build_long_beta_time_model(m, with_time=True)
    beta_base = build_long_beta_time_model(m, with_time=False)
    b_hash = dataframe_hash(beta_time["df"], ["animal_id", "session_id", "min_z", "R_beta"])
    beta_idatas, beta_loos = {}, {}
    for idx_b, bspec in enumerate([beta_time, beta_base]):
        nm = bspec["name"]
        idata = fit_or_load_bambi(
            nm, bspec["model"], cache_dir=CACHE_DIR, prefix="py_vr_long", data_hash=b_hash,
            seed=SEED + 10 + idx_b, draws=DRAWS, tune=TUNE, chains=CHAINS, cores=CORES,
            target_accept=0.92, sampler=sampler, force_refit=force_refit,
        )
        beta_idatas[nm] = idata
        dg = check_gates(idata, nm, family="beta")
        diag_rows.append(dg["summary"])
        beta_loos[nm] = compute_trial_loo(idata, bspec["model"], bspec["y"], nm)

    # Population trajectory across 0-40 min from L_beta_time
    post_bt = beta_idatas["L_beta_time"].posterior
    b0 = np.asarray(post_bt["Intercept"].transpose("chain", "draw").values, float).reshape(-1)
    b1 = np.asarray(post_bt["min_z"].transpose("chain", "draw").values, float).reshape(-1)
    k0 = np.asarray(post_bt["kappa_Intercept"].transpose("chain", "draw").values, float).reshape(-1)
    k1 = np.asarray(post_bt["kappa_min_z"].transpose("chain", "draw").values, float).reshape(-1)
    from scipy.special import expit

    pred_rows = []
    for minute in np.linspace(0.5, 39.5, 40):
        mz = (minute - 19.5) / 11.5
        r_d = expit(b0 + b1 * mz)
        phi_d = np.exp(k0 + k1 * mz)
        ir = interval_row(r_d, prob=0.90)
        ip = interval_row(phi_d, prob=0.90)
        pred_rows.append({
            "minute": minute, "R_mean": ir["mean"], "R_lo90": ir["low"], "R_hi90": ir["high"],
            "phi_mean": ip["mean"], "phi_lo90": ip["low"], "phi_hi90": ip["high"],
        })
    beta_pred = pd.DataFrame(pred_rows)
    beta_pred.to_csv(TABLE_DIR / "04_long_beta_time_predictions.csv", index=False)

    # Start (min 2.5) vs end (min 37.5) Beta contrast
    r_start = expit(b0 + b1 * ((2.5 - 19.5) / 11.5))
    r_end = expit(b0 + b1 * ((37.5 - 19.5) / 11.5))
    phi_start = np.exp(k0 + k1 * ((2.5 - 19.5) / 11.5))
    phi_end = np.exp(k0 + k1 * ((37.5 - 19.5) / 11.5))
    dr_iv = interval_row(r_end - r_start, prob=0.90)
    dp_iv = interval_row(phi_end - phi_start, prob=0.90)
    beta_contrast = pd.DataFrame([{
        "contrast": "End (37.5m) - Start (2.5m)",
        "dR_mean": dr_iv["mean"], "dR_lo90": dr_iv["low"], "dR_hi90": dr_iv["high"],
        "p_dR_lt0": float((r_end < r_start).mean()),
        "dphi_mean": dp_iv["mean"], "dphi_lo90": dp_iv["low"], "dphi_hi90": dp_iv["high"],
        "p_dphi_lt0": float((phi_end < phi_start).mean()),
    }])
    beta_contrast.to_csv(TABLE_DIR / "05_long_beta_time_contrasts.csv", index=False)
    print("\nHierarchical Beta 40-min time contrast:\n", beta_contrast.round(4).to_string(index=False))

    # 2. Hierarchical unwrap von Mises models on informative-session trials (>=10 min)
    active_keys = set(tables["by_session"].loc[tables["by_session"]["informative"], "session_id"])
    df_tr = tables["by_trial"].copy()
    df_tr = df_tr[(df_tr["minutes"] >= 10) & (df_tr["session_id"].isin(active_keys))].copy().reset_index(drop=True)
    df_tr["y_world"] = deg2rad_wrap(df_tr["world_deg"].to_numpy(float))
    df_tr["y_sky"] = deg2rad_wrap(df_tr["sky_deg"].to_numpy(float))
    df_tr["y_world_axial"] = wrap_pi(2.0 * df_tr["y_world"].to_numpy(float))
    df_tr["y_sky_axial"] = wrap_pi(2.0 * df_tr["y_sky"].to_numpy(float))
    df_tr["animal_id"] = pd.Categorical(df_tr["animal_id"].astype(str))
    df_tr["session_id"] = pd.Categorical(df_tr["session_id"].astype(str))
    print(f"\nInformative-session trial dataset for World vs Sky unwrap models: {len(df_tr)} trials, {df_tr['animal_id'].nunique()} moths, {df_tr['session_id'].nunique()} sessions")

    vm_specs = [
        ("L_world", "y_world", "World-fixed (unipolar)"),
        ("L_sky", "y_sky", "Moving-sky (unipolar)"),
        ("L_world_axial", "y_world_axial", "World-fixed (180° axial)"),
        ("L_sky_axial", "y_sky_axial", "Moving-sky (180° axial)"),
    ]
    v_hash = dataframe_hash(df_tr, ["animal_id", "session_id", "y_world", "y_sky", "y_world_axial", "y_sky_axial"])
    vm_models, vm_idatas, vm_loos, vm_loio, ac_parts, vm_sum_rows = {}, {}, {}, {}, [], []

    for idx_v, (nm, ycol, lbl) in enumerate(vm_specs):
        spec = build_long_vm_frame_model(df_tr, ycol, nm)
        idata = fit_or_load_bambi(
            nm, spec["model"], cache_dir=CACHE_DIR, prefix="py_vr_long", data_hash=v_hash,
            seed=SEED + 30 + idx_v, draws=DRAWS, tune=TUNE, chains=CHAINS, cores=CORES,
            target_accept=0.92, sampler=sampler, force_refit=force_refit,
        )
        vm_models[nm] = spec
        vm_idatas[nm] = idata
        dg = check_gates(idata, nm, circ_var_names=spec["circ"], family="vonmises")
        diag_rows.append(dg["summary"])
        vm_loos[nm] = compute_trial_loo(idata, spec["model"], ycol, nm)
        vm_loio[nm] = compute_loio_vonmises(
            idata, spec["model"], df_tr, ycol, nm,
            group_col="animal_id", session_col="session_id",
            n_nodes=7, method="adaptive",
            cache_path=CACHE_DIR / f"py_vr_long_loio_{nm}_{v_hash}.pkl",
            force=force_refit, n_jobs=n_jobs, backend=loio_backend, float32=loio_float32,
        )
        ac_parts.append(compute_circular_residual_autocorrelation(idata, spec["model"], df_tr, ycol, nm))

        # Summarize population concentration kappa and MRL R
        from vr_unwrap_common import softplus
        k_int_draws = np.asarray(idata.posterior["kappa_Intercept"].transpose("chain", "draw").values, float).reshape(-1)
        kap = softplus(k_int_draws)
        mrl = A_of_kappa(kap)
        ik = interval_row(kap, prob=0.90)
        ir = interval_row(mrl, prob=0.90)
        vm_sum_rows.append({
            "model": nm, "label": lbl, "n_trials": len(df_tr), "n_moths": df_tr["animal_id"].nunique(),
            "kappa_mean": ik["mean"], "kappa_lo90": ik["low"], "kappa_hi90": ik["high"],
            "mrl_mean": ir["mean"], "mrl_lo90": ir["low"], "mrl_hi90": ir["high"],
        })

    diag_tbl = pd.DataFrame(diag_rows)
    diag_tbl.to_csv(TABLE_DIR / "02_long_mcmc_diagnostics.csv", index=False)
    print("\nLong-Distance MCMC diagnostics:\n", diag_tbl[["model", "family", "divergences", "worst_rhat", "min_ess_bulk", "min_ess_tail", "gate_pass"]].to_string(index=False))

    ac_tbl = pd.concat(ac_parts, ignore_index=True)
    ac_tbl.to_csv(TABLE_DIR / "02b_long_residual_autocorrelation.csv", index=False)

    loo_cmp = pd.concat(
        [
            compare_trial_loo(beta_loos, family="Beta_time"),
            compare_trial_loo({k: vm_loos[k] for k in ["L_world", "L_sky"]}, family="unwrap_unipolar"),
            compare_trial_loo({k: vm_loos[k] for k in ["L_world_axial", "L_sky_axial"]}, family="unwrap_axial"),
        ],
        ignore_index=True,
    )
    loio_cmp = pd.concat(
        [
            compare_loio_dict({k: vm_loio[k] for k in ["L_world", "L_sky"]}, family="unwrap_unipolar"),
            compare_loio_dict({k: vm_loio[k] for k in ["L_world_axial", "L_sky_axial"]}, family="unwrap_axial"),
        ],
        ignore_index=True,
    )
    loo_cmp.to_csv(TABLE_DIR / "03_long_loo_comparison.csv", index=False)
    loio_cmp.to_csv(TABLE_DIR / "03b_long_loio_comparison.csv", index=False)
    print("\nLong-Distance Adaptive Individual PSIS-LOIO (World vs Sky):\n", loio_cmp.to_string(index=False))

    vm_sum = pd.DataFrame(vm_sum_rows)
    vm_sum.to_csv(TABLE_DIR / "06_long_vm_frame_summary.csv", index=False)
    print("\nWorld vs Sky hierarchical concentration summary:\n", vm_sum.round(4).to_string(index=False))

    plot_long_figures(m, tables, beta_pred, vm_sum, loio_cmp, ac_tbl)
    print(f"\nPython vr_long_distance pipeline complete. Figures in {PLOT_DIR} | Tables in {TABLE_DIR}")
    return {"env": env_tbl, "tables": tables, "diagnostics": diag_tbl, "loo": loo_cmp, "loio": loio_cmp}


def main() -> None:
    parser = argparse.ArgumentParser(description="Long-distance (40-min) VR flight analysis with unwrap.")
    parser.add_argument("--force-refit", action="store_true", help="Ignore cached NetCDF fits and LOIO caches.")
    add_selection_cli_args(parser)
    args = parser.parse_args()
    run_pipeline(
        force_refit=args.force_refit,
        n_jobs=args.cores,
        sampler=args.sampler,
        loio_backend=args.loio_backend,
        loio_float32=args.loio_float32,
    )


if __name__ == "__main__":
    main()
