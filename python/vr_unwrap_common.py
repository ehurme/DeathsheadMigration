"""Shared utilities for Death's-head hawkmoth VR circular & straightness models.

Built on the latest `jgraving/unwrap` Python package (Bambi >= 0.22, PyMC >= 6.3,
ArviZ >= 1.3, nutpie, PR #227/#234 adaptive-quadrature PSIS-LOIO with
concentration random slopes, PR #239 optional JAX LOIO backend, and PR #245
chunked `graph_log_likelihood`).
"""

from __future__ import annotations

import gc
import hashlib
import json
import math
import os
import pickle
import platform
import re
import subprocess
import sys
import time
import warnings
from pathlib import Path
from typing import Any

import arviz as az
import bambi as bmb
import matplotlib as mpl
if sys.platform != "win32" and not os.environ.get("DISPLAY"):
    mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import nutpie
import pandas as pd
import pymc as pm
import pytensor
import scipy
import xarray as xr
from joblib import Parallel, delayed
from matplotlib import font_manager
from matplotlib.font_manager import FontProperties
from numba import njit, prange, set_num_threads, get_num_threads
from scipy.special import betaln, expit, gammaln, i0e, logsumexp

import unwrap
from unwrap.bessel import bessel_ratio, inverse_bessel_ratio
from unwrap.circular import (
    A_of_kappa,
    circ_hdi,
    circ_mod,
    circular_ess,
    circular_mean,
    circular_rhat,
    circular_summary,
    linear_hdi,
    resultant_length_angles,
    von_mises_kde,
    wrap_pi,
)
from unwrap.inference import (
    GroupLOO,
    compare_group_loo,
    elpd_diff_from_pointwise,
    graph_log_likelihood,
    graph_response_params,
    group_marginal_log_likelihood,
    loo_group_marginal,
    loo_pointwise,
    pareto_k_report,
    se_of_sum,
)
from unwrap.link.bambi import LINKS as BAMBI_LINKS
from unwrap.link.numpy import circular_modulo, inverse_softplus, softplus
from unwrap.prior import CircularUniformPrior

# Silence harmless upstream FutureWarnings from Bambi/ArviZ DataTree transition
warnings.filterwarnings(
    "ignore",
    message=r".*DataTree\.ds is deprecated.*",
    category=FutureWarning,
)

# ── Palette & house style (unwrap plotting.md) ────────────────────────────────

GREY = "#9e9e9e"
AMBER = "#f4a300"
BLUE = "#2f64ad"
DATA = "#3a3a3a"
INK = "#222222"
MUTED = "#6b6b6b"
RULE = "#c8c8c8"

BASE_RING = 1.0
RIM_RING = 2.0

COND_LEVELS = ["None", "L", "S", "M", "LS", "LM", "SM", "LSM"]
COND_COLS = {
    "None": GREY,
    "L": "#d95f02",
    "S": "#1b9e77",
    "M": "#7570b3",
    "LS": "#e7298a",
    "LM": "#66a61e",
    "SM": "#e6ab02",
    "LSM": BLUE,
}

AGL_LEVELS = ["10m", "100m", "1000m"]
AGL_COLS = {
    "10m": "#d95f02",
    "100m": "#1b9e77",
    "1000m": BLUE,
}


def apply_unwrap_style(base_size: float = 9.0) -> None:
    """Apply unwrap's house matplotlib style (Arial, 0.6 pt axes, outward ticks)."""
    font_family = "Arial"
    try:
        font_manager.findfont(FontProperties(family="Arial"), fallback_to_default=False)
    except Exception:
        font_family = "DejaVu Sans"

    mpl.rcParams.update(
        {
            "font.family": font_family,
            "font.sans-serif": [font_family],
            "font.size": base_size,
            "axes.titlesize": base_size + 0.5,
            "axes.labelsize": base_size,
            "xtick.labelsize": base_size - 0.8,
            "ytick.labelsize": base_size - 0.8,
            "legend.fontsize": base_size - 0.8,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
            "figure.facecolor": "white",
            "axes.facecolor": "white",
            "axes.linewidth": 0.6,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "xtick.direction": "out",
            "ytick.direction": "out",
            "xtick.major.width": 0.6,
            "ytick.major.width": 0.6,
            "xtick.major.size": 3.0,
            "ytick.major.size": 3.0,
            "axes.grid": False,
            "legend.frameon": False,
            "text.color": INK,
            "axes.labelcolor": INK,
            "xtick.color": INK,
            "ytick.color": INK,
        }
    )


def ring_axes(
    fig: plt.Figure,
    spec: Any,
    *,
    labels: tuple[str, str, str, str] = ("0° N", "90° E", "180° S", "−90° W"),
    label_size: float = 7.5,
    outer_ylim: float = 2.42,
) -> plt.Axes:
    """Polar ring axes (0° top/North, clockwise, density outward from r=1)."""
    ax = fig.add_subplot(spec, projection="polar")
    ax.set_theta_zero_location("N")
    ax.set_theta_direction(-1)
    ax.grid(False)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.spines["polar"].set_visible(False)
    t = np.linspace(0.0, 2.0 * np.pi, 361)
    for r in (BASE_RING, RIM_RING):
        ax.plot(t, np.full_like(t, r), color=RULE, lw=0.7, zorder=1)
    for ang_deg, lbl in zip((0, 90, 180, 270), labels):
        ax.text(
            np.deg2rad(ang_deg),
            RIM_RING * 1.15,
            lbl,
            ha="center",
            va="center",
            color=MUTED,
            fontsize=label_size,
        )
    ax.set_ylim(0.0, outer_ylim)
    return ax


def ring_curve(
    ax: plt.Axes,
    theta: np.ndarray,
    density: np.ndarray,
    color: str,
    scale: float = 0.78,
    alpha: float = 0.25,
    lw: float = 1.6,
) -> None:
    """Draw a normalized ring density outward from BASE_RING."""
    dmax = float(np.max(density))
    r = BASE_RING + (scale * density / dmax if dmax > 0 else np.zeros_like(density))
    ax.fill_between(theta, BASE_RING, r, color=color, alpha=alpha, lw=0, zorder=2)
    ax.plot(theta, r, color=color, lw=lw, zorder=3)


def hdi_arc(
    ax: plt.Axes, lo: float, hi: float, r: float, color: str, cap: float = 0.06
) -> None:
    """Capped circular HDI arc from lo to hi (radians, clockwise) at radius r."""
    span = (hi - lo) % (2.0 * np.pi)
    t = lo + np.linspace(0.0, span, 160)
    ax.plot(t, np.full_like(t, r), color=color, lw=1.4, solid_capstyle="butt", zorder=5)
    for end in (t[0], t[-1]):
        ax.plot([end, end], [r - cap, r + cap], color=color, lw=1.4, zorder=5)


def save_fig(fig: plt.Figure, plot_dir: Path, name: str, dpi: int = 200) -> None:
    """Save figure as both vector PDF (fonttype 42) and raster PNG."""
    plot_dir.mkdir(parents=True, exist_ok=True)
    pdf_path = plot_dir / f"{name}.pdf"
    png_path = plot_dir / f"{name}.png"
    fig.savefig(pdf_path, bbox_inches="tight", pad_inches=0.06)
    fig.savefig(png_path, dpi=dpi, bbox_inches="tight", pad_inches=0.06)
    plt.close(fig)
    print(f"Saved figure: {name} (.png & .pdf)")


# ── Paths, hashing & environment log ──────────────────────────────────────────

def resolve_raw_vr_dir(preferred: str | Path | None = None, experiment: str = "milkyway") -> Path | None:
    """Locate raw VR RunData folder across user profiles.

    For the Milkyway / visual-cue experiment, checks `2026Season/Jaman/Milkyway`
    first (updated location), then falls back to `Selwyn RunData`.
    """
    candidates: list[Path] = []
    if preferred is not None:
        candidates.append(Path(preferred))
    home_profiles = [
        Path(os.environ.get("USERPROFILE", "")),
        Path("C:/Users/Edward"),
        Path("C:/Users/ehurme"),
        Path("/mnt/c/Users/Edward"),
        Path("/mnt/c/Users/ehurme"),
    ]
    subpaths = (
        [
            Path("Nextcloud/DeathsHeadHawkMoth/2026Season/Jaman/Milkyway"),
            Path("Nextcloud/DeathsHeadHawkMoth/2026Season/Jaman/Selwyn RunData"),
        ]
        if experiment.lower() == "milkyway"
        else [
            Path("Nextcloud/DeathsHeadHawkMoth/2026Season/Jaman/Selwyn RunData"),
            Path("Nextcloud/DeathsHeadHawkMoth/2026Season/Jaman/Milkyway"),
        ]
    )
    for prof in home_profiles:
        for sub in subpaths:
            candidates.append(prof / sub)
    for p in candidates:
        if p.exists():
            return p
    return None


def add_selection_cli_args(parser: Any) -> None:
    """Register standard QC-subsetting and core-count CLI flags."""
    parser.add_argument(
        "--cores",
        type=int,
        default=min(15, os.cpu_count() or 4),
        help="Maximum CPU cores to use for parallel LOIO / Numba (default: up to 15).",
    )
    parser.add_argument(
        "--dates",
        type=str,
        default=None,
        help="Comma-separated list of dates to include (YYYY-MM-DD or YYYYMMDD).",
    )
    parser.add_argument(
        "--animals",
        type=str,
        default=None,
        help="Comma-separated list of animal_id values to include.",
    )
    parser.add_argument(
        "--sessions",
        type=str,
        default=None,
        help="Comma-separated list of session_id or source_folder names to include.",
    )
    parser.add_argument(
        "--trials",
        type=str,
        default=None,
        help="Comma-separated list of trial numbers (current_trial) to include.",
    )
    parser.add_argument(
        "--min-session-trial",
        type=int,
        default=None,
        help="Keep only trials with session_trial_order >= this value (skip warm-up steps).",
    )
    parser.add_argument(
        "--max-session-trial",
        type=int,
        default=None,
        help="Keep only trials with session_trial_order <= this value.",
    )
    parser.add_argument(
        "--include-csv",
        type=str,
        default=None,
        help=(
            "Path to a CSV of externally QC-selected dates, animals, sessions, and/or "
            "trials. Matches on whichever columns overlap (date/experiment_date, "
            "source_folder, session_id, animal_id, vr, current_trial, session_trial_order)."
        ),
    )
    parser.add_argument(
        "--source-dir",
        type=str,
        default=None,
        help="Optional directory whose subfolder names restrict source_folder (e.g. Jaman/Milkyway).",
    )
    parser.add_argument(
        "--no-auto-qc",
        action="store_true",
        help="Skip automated prop_flying/stops/duration QC (use when externally QC-filtered).",
    )
    parser.add_argument(
        "--sampler",
        type=str,
        choices=["nutpie", "numpyro", "blackjax"],
        default="nutpie",
        help=(
            "MCMC NUTS sampler: 'nutpie' (CPU Rust/Numba, low-rank adaptation), "
            "'numpyro' or 'blackjax' (JAX GPU-accelerated when CUDA is available)."
        ),
    )
    parser.add_argument(
        "--loio-backend",
        type=str,
        choices=["auto", "jax", "numpy"],
        default="auto",
        help=(
            "Adaptive LOIO backend (unwrap PR #239): 'auto' uses JAX on GPU/TPU "
            "and 15-thread NumPy on CPU; 'jax' forces unwrap's JAX backend; "
            "'numpy' forces multi-threaded NumPy."
        ),
    )
    parser.add_argument(
        "--input-csv",
        type=str,
        default=None,
        help="Optional override path for trial summary CSV (e.g. cache/codex_reconciled/vr_trials_reconciled.csv).",
    )
    parser.add_argument(
        "--out-tag",
        type=str,
        default=None,
        help="Optional suffix tag for output directories and cache prefixes (e.g. 'reconciled').",
    )
    parser.add_argument(
        "--loio-float32",
        action="store_true",
        help="Use float32 with --loio-backend jax (faster on GPU/CPU, ~1e-3 ELPD tolerance).",
    )


def _parse_csv_list(raw: str | list[str] | None) -> list[str] | None:
    if raw is None:
        return None
    if isinstance(raw, (list, tuple, set)):
        items = [str(x).strip() for x in raw if str(x).strip()]
    else:
        items = [s.strip() for s in str(raw).split(",") if s.strip()]
    return items or None


def apply_selection_filter(
    df: pd.DataFrame,
    *,
    dates: str | list[str] | None = None,
    animals: str | list[str] | None = None,
    sessions: str | list[str] | None = None,
    trials: str | list[int | str] | None = None,
    min_session_trial: int | None = None,
    max_session_trial: int | None = None,
    include_csv: str | Path | None = None,
    source_dir: str | Path | None = None,
) -> tuple[pd.DataFrame, str]:
    """Filter trial DataFrame by user-supplied dates, animals, sessions, trials, or CSV.

    Returns (filtered_df, filter_tag) where filter_tag summarizes active filters
    for cache-key safety and logging.
    """
    out = df.copy()
    n_start = len(out)
    tags: list[str] = []

    if source_dir is not None:
        sdir = Path(source_dir)
        if not sdir.exists():
            raise FileNotFoundError(f"--source-dir does not exist: {sdir}")
        subfolders = {p.name for p in sdir.iterdir() if p.is_dir()}
        out = out[out["source_folder"].astype(str).isin(subfolders)].copy()
        tags.append(f"dir={sdir.name}({len(subfolders)})")

    date_list = _parse_csv_list(dates)
    if date_list:
        norm_dates = {
            f"{d[:4]}-{d[4:6]}-{d[6:8]}" if len(d) == 8 and d.isdigit() else d
            for d in date_list
        }
        exp_d = out["experiment_date"].astype(str).str.slice(0, 10)
        sf_d = (
            out["source_folder"].astype(str).str.slice(0, 4)
            + "-"
            + out["source_folder"].astype(str).str.slice(4, 6)
            + "-"
            + out["source_folder"].astype(str).str.slice(6, 8)
        )
        out = out[exp_d.isin(norm_dates) | sf_d.isin(norm_dates)].copy()
        tags.append(f"dates={len(norm_dates)}")

    anim_list = _parse_csv_list(animals)
    if anim_list:
        out = out[out["animal_id"].astype(str).isin(set(anim_list))].copy()
        tags.append(f"animals={len(anim_list)}")

    sess_list = _parse_csv_list(sessions)
    if sess_list:
        s_set = set(sess_list)
        out = out[
            out["session_id"].astype(str).isin(s_set)
            | out["source_folder"].astype(str).isin(s_set)
        ].copy()
        tags.append(f"sessions={len(s_set)}")

    trial_list = _parse_csv_list(trials)
    if trial_list:
        t_ints = {int(t) for t in trial_list}
        col = "current_trial" if "current_trial" in out.columns else "session_trial_order"
        out = out[out[col].astype("Int64").isin(t_ints)].copy()
        tags.append(f"trials={len(t_ints)}")

    if min_session_trial is not None:
        out = out[out["session_trial_order"].astype(float) >= float(min_session_trial)].copy()
        tags.append(f"min_tr={min_session_trial}")

    if max_session_trial is not None:
        out = out[out["session_trial_order"].astype(float) <= float(max_session_trial)].copy()
        tags.append(f"max_tr={max_session_trial}")

    if include_csv is not None:
        inc_path = Path(include_csv)
        if not inc_path.exists():
            raise FileNotFoundError(f"--include-csv does not exist: {inc_path}")
        inc = pd.read_csv(inc_path, dtype=str)
        # Normalise common alias column names from external QC spreadsheets
        rename_map = {}
        for col in inc.columns:
            low = col.strip().lower()
            if low == "date" and "experiment_date" not in inc.columns:
                rename_map[col] = "experiment_date"
            elif low == "animal" and "animal_id" not in inc.columns:
                rename_map[col] = "animal_id"
            elif low == "trial" and "current_trial" not in inc.columns:
                rename_map[col] = "current_trial"
            elif low == "folder" and "source_folder" not in inc.columns:
                rename_map[col] = "source_folder"
        if rename_map:
            inc = inc.rename(columns=rename_map)

        key_candidates = [
            "experiment_date",
            "source_folder",
            "session_id",
            "animal_id",
            "vr",
            "current_trial",
            "session_trial_order",
        ]
        join_cols = [c for c in key_candidates if c in inc.columns and c in out.columns]
        if not join_cols:
            raise ValueError(
                f"--include-csv ({inc_path}) has no recognized filter columns among {key_candidates}. "
                f"Found: {list(inc.columns)}"
            )
        inc_keys = inc[join_cols].dropna(how="all").drop_duplicates().copy()

        def _norm_date_str(v: Any) -> str:
            if pd.isna(v):
                return ""
            s = str(v).strip().replace("/", "-")
            if len(s) == 8 and s.isdigit():
                return f"{s[:4]}-{s[4:6]}-{s[6:8]}"
            return s[:10]

        def _norm_id_str(v: Any) -> str:
            if pd.isna(v):
                return ""
            s = str(v).strip()
            if s.endswith(".0") and s[:-2].lstrip("-").isdigit():
                return s[:-2]
            return s

        for c in join_cols:
            if c == "experiment_date":
                inc_keys[c] = inc_keys[c].map(_norm_date_str)
                out["_tmp_date"] = out["experiment_date"].map(_norm_date_str)
            elif c in ("current_trial", "session_trial_order"):
                inc_keys[c] = pd.to_numeric(inc_keys[c], errors="coerce").astype("Int64")
                out[f"_tmp_{c}"] = pd.to_numeric(out[c], errors="coerce").astype("Int64")
            else:
                inc_keys[c] = inc_keys[c].map(_norm_id_str)
                out[f"_tmp_{c}"] = out[c].map(_norm_id_str)

        left_on = ["_tmp_date" if c == "experiment_date" else f"_tmp_{c}" for c in join_cols]
        # Row-wise exact match on non-NA values in each include row
        keep_mask = np.zeros(len(out), dtype=bool)
        for _, r in inc_keys.iterrows():
            m_row = np.ones(len(out), dtype=bool)
            has_any = False
            for lcol, rcol in zip(left_on, join_cols):
                val = r[rcol]
                if pd.notna(val) and str(val) != "" and str(val).lower() != "nan":
                    has_any = True
                    cmp_s = (out[lcol] == val).fillna(False).to_numpy(dtype=bool)
                    m_row &= cmp_s
            if has_any:
                keep_mask |= m_row
        out = out.loc[keep_mask].drop(columns=left_on).copy()
        tags.append(f"csv={inc_path.stem}({','.join(join_cols)})")

    filter_tag = "|".join(tags) if tags else "all"
    if tags:
        print(
            f"Selection filter [{filter_tag}]: {n_start} -> {len(out)} trials "
            f"({out['animal_id'].nunique()} animals, {out['session_id'].nunique()} sessions)"
        )
    return out, filter_tag


def get_unwrap_git_commit() -> str:
    """Return the git commit SHA of the installed/sibling unwrap repo if available."""
    unwrap_root = Path(unwrap.__file__).resolve().parent.parent
    try:
        out = subprocess.check_output(
            ["git", "-C", str(unwrap_root), "rev-parse", "--short", "HEAD"],
            stderr=subprocess.DEVNULL,
            text=True,
        ).strip()
        return out or "unknown"
    except Exception:
        return "unknown"


def record_environment(table_dir: Path, seed: int) -> pd.DataFrame:
    """Write package versions, unwrap commit, OS, and seed to 00_environment.csv."""
    table_dir.mkdir(parents=True, exist_ok=True)
    unwrap_sha = get_unwrap_git_commit()
    rows = [
        ("Python", sys.version.split()[0]),
        ("OS", f"{platform.system()} {platform.release()}"),
        ("seed", str(seed)),
        ("unwrap", f"{getattr(unwrap, '__version__', '0.0.1')} (git {unwrap_sha})"),
        ("bambi", bmb.__version__),
        ("pymc", pm.__version__),
        ("arviz", az.__version__),
        ("nutpie", nutpie.__version__),
        ("pytensor", pytensor.__version__),
        ("numpy", np.__version__),
        ("scipy", scipy.__version__),
        ("pandas", pd.__version__),
        ("matplotlib", mpl.__version__),
    ]
    try:
        import jax

        devs = ",".join(f"{d.platform}:{d.id}" for d in jax.devices())
        rows.append(("jax", f"{jax.__version__} ({devs})"))
    except Exception:
        rows.append(("jax", "not installed"))
    df = pd.DataFrame(rows, columns=["component", "version"])
    df.to_csv(table_dir / "00_environment.csv", index=False)
    print(
        f"Environment: Python {sys.version.split()[0]} | unwrap {unwrap_sha} | "
        f"bambi {bmb.__version__} | pymc {pm.__version__} | arviz {az.__version__} | "
        f"nutpie {nutpie.__version__} | seed={seed}"
    )
    return df


def dataframe_hash(df: pd.DataFrame, cols: list[str] | None = None) -> str:
    """Deterministic SHA-256 hash of selected DataFrame columns for cache safety."""
    sub = df[cols] if cols is not None else df
    raw = pd.util.hash_pandas_object(sub, index=False).to_numpy().tobytes()
    return hashlib.sha256(raw).hexdigest()[:16]


# ── Circular statistics helpers ───────────────────────────────────────────────

def deg2rad_wrap(deg: np.ndarray | pd.Series) -> np.ndarray:
    return wrap_pi(np.deg2rad(np.asarray(deg, dtype=float)))


def rad2deg_180(rad: np.ndarray | pd.Series) -> np.ndarray:
    return np.rad2deg(wrap_pi(np.asarray(rad, dtype=float)))


def circ_mean_rad(a: np.ndarray) -> float:
    a = np.asarray(a, dtype=float)
    a = a[np.isfinite(a)]
    if a.size == 0:
        return np.nan
    return float(np.arctan2(np.mean(np.sin(a)), np.mean(np.cos(a))))


def resultant(a: np.ndarray) -> float:
    a = np.asarray(a, dtype=float)
    a = a[np.isfinite(a)]
    if a.size == 0:
        return np.nan
    return float(resultant_length_angles(a))


def safe_inverse_A1(r: float) -> float:
    if not np.isfinite(r) or r <= 0.0:
        return 0.0
    if r >= 0.9995:
        return 1.0 / (2.0 * (1.0 - min(r, 0.99999)))
    return float(inverse_bessel_ratio(float(r)))


def rayleigh_p(R: float, n: int) -> float:
    if not np.isfinite(R) or n < 3:
        return np.nan
    z = n * R * R
    p = np.exp(-z) * (
        1.0
        + (2.0 * z - z * z) / (4.0 * n)
        - (24.0 * z - 132.0 * z * z + 76.0 * z**3 - 9.0 * z**4) / (288.0 * n * n)
    )
    return float(np.clip(p, 0.0, 1.0))


def interval_row(
    x: np.ndarray, *, angular: bool = False, prob: float = 0.90
) -> dict[str, float]:
    """Posterior mean and shortest `prob` HDI (unwrapped around circular mean if angular)."""
    arr = np.asarray(x, dtype=float).ravel()
    arr = arr[np.isfinite(arr)]
    if angular:
        m = circ_mean_rad(arr)
        dev = wrap_pi(arr - m)
        lo_d, hi_d = linear_hdi(dev, prob=prob)
        return {"mean": float(m), "low": float(m + lo_d), "high": float(m + hi_d)}
    lo, hi = linear_hdi(arr, prob=prob)
    return {"mean": float(np.mean(arr)), "low": float(lo), "high": float(hi)}


def verify_raw_angle_convention(df_qc: pd.DataFrame, raw_vr_dir: Path | None) -> dict | None:
    """Spot-check GameObjectRotY vs atan2(dx, dz) on a raw MATREX recording."""
    if raw_vr_dir is None or not raw_vr_dir.exists():
        return None
    sessions = df_qc["source_folder"].dropna().unique()
    if len(sessions) == 0:
        return None
    sess = str(sessions[min(len(sessions) - 1, 4)])
    csvs = sorted((raw_vr_dir / sess).glob("*_VR[12]_.csv"))
    if not csvs:
        return None
    dt = pd.read_csv(
        csvs[0],
        nrows=30000,
        usecols=[
            "CurrentTrial",
            "CurrentStep",
            "GameObjectPosX",
            "GameObjectPosZ",
            "GameObjectRotY",
        ],
    )
    rot_360 = np.mod(dt["GameObjectRotY"].to_numpy(float), 360.0)
    dx = np.diff(dt["GameObjectPosX"].to_numpy(float), prepend=np.nan)
    dz = np.diff(dt["GameObjectPosZ"].to_numpy(float), prepend=np.nan)
    same_seg = (
        (np.diff(dt["CurrentTrial"].to_numpy(float), prepend=np.nan) == 0)
        & (np.diff(dt["CurrentStep"].to_numpy(float), prepend=np.nan) == 0)
    )
    step_len = np.hypot(dx, dz)
    mov_cw_z = np.mod(np.rad2deg(np.arctan2(dx, dz)), 360.0)
    ok = same_seg & np.isfinite(rot_360) & np.isfinite(step_len) & (step_len > 1e-4)
    err = np.abs(np.mod(rot_360[ok] - mov_cw_z[ok] + 180.0, 360.0) - 180.0)
    med_err = float(np.median(err))
    q95_err = float(np.quantile(err, 0.95))
    print(
        f"Angle convention verified on {csvs[0].name} ({int(ok.sum())} moving frames): "
        f"median |RotY - atan2(dx, dz)| = {med_err:.4f} deg (95th pct {q95_err:.4f} deg)"
    )
    return {
        "file": csvs[0].name,
        "n_frames": int(ok.sum()),
        "med_err": med_err,
        "q95_err": q95_err,
    }


# ── Model fitting & caching (Bambi + PyMC + nutpie) ───────────────────────────

def fit_or_load_bambi(
    name: str,
    model: bmb.Model,
    *,
    cache_dir: Path,
    prefix: str,
    data_hash: str,
    seed: int,
    draws: int = 1000,
    tune: int = 1500,
    chains: int = 4,
    cores: int = 4,
    target_accept: float = 0.90,
    adaptation: str = "low_rank",
    sampler: str = "nutpie",
    force_refit: bool = False,
) -> az.InferenceData:
    """Fit a Bambi/PyMC model using nutpie (CPU) or numpyro/blackjax (JAX GPU)."""
    cache_dir.mkdir(parents=True, exist_ok=True)
    nc_path = cache_dir / f"{prefix}_{name}.nc"
    meta_path = cache_dir / f"{prefix}_{name}.meta.json"
    # str(model) lists formula, family, link, n and every prior, so a prior or
    # family change refits; the hash covers every data column a formula names,
    # so callers can't leave one (e.g. tod_sin1) out of data_hash.
    model_str = str(model)
    used_cols = [c for c in model.data.columns if re.search(rf"\b{re.escape(str(c))}\b", model_str)]
    meta_expected = {
        "name": name,
        "data_hash": data_hash,
        "model_data_hash": dataframe_hash(model.data, used_cols),
        "seed": int(seed),
        "draws": int(draws),
        "tune": int(tune),
        "chains": int(chains),
        "target_accept": float(target_accept),
        "adaptation": adaptation if sampler == "nutpie" else sampler,
        "model": model_str,
    }

    if not force_refit and nc_path.exists() and meta_path.exists():
        try:
            saved_meta = json.loads(meta_path.read_text(encoding="utf-8"))
            if saved_meta == meta_expected:
                print(f"Loading cached fit: {nc_path.name}")
                return az.from_netcdf(nc_path)
        except Exception:
            pass

    if not model.built:
        model.build()

    pm_model = model.backend.model
    keep = [v.name for v in pm_model.free_RVs]
    keep += [
        v.name
        for v in pm_model.deterministics
        if not any(
            str(d).startswith("__obs__")
            for d in pm_model.named_vars_to_dims.get(v.name, ())
        )
    ]

    t0 = time.perf_counter()
    if sampler == "nutpie":
        print(
            f"Fitting {name} with nutpie (chains={chains}, tune={tune}, draws={draws}, "
            f"target_accept={target_accept:.2f}, adaptation={adaptation})..."
        )
        compiled = nutpie.compile_pymc_model(pm_model, var_names=keep)
        idata = nutpie.sample(
            compiled,
            draws=draws,
            tune=tune,
            chains=chains,
            cores=cores,
            seed=seed,
            target_accept=target_accept,
            adaptation=adaptation,
            progress_bar=False,
        )
    elif sampler in ("numpyro", "blackjax"):
        import jax

        jax.config.update("jax_enable_x64", True)
        has_gpu = any(d.platform in ("gpu", "tpu") for d in jax.devices())
        dev_str = ",".join(f"{d.platform}:{d.id}" for d in jax.devices())
        chain_method = "vectorized" if has_gpu else "parallel"
        print(
            f"Fitting {name} with {sampler} on JAX [{dev_str}] "
            f"(chains={chains}, chain_method={chain_method}, tune={tune}, draws={draws}, "
            f"target_accept={target_accept:.2f})..."
        )
        idata = pm.sample(
            draws=draws,
            tune=tune,
            chains=chains,
            random_seed=seed,
            target_accept=target_accept,
            nuts_sampler=sampler,
            nuts={"chain_method": chain_method},
            model=pm_model,
            var_names=keep,
            progressbar=False,
        )
    else:
        raise ValueError(f"Unknown sampler {sampler!r}; expected 'nutpie', 'numpyro', or 'blackjax'.")
    dt = time.perf_counter() - t0
    div = int(idata.sample_stats.diverging.sum())
    print(f"  Finished {name} in {dt:.1f} s (divergences={div})")

    if nc_path.exists():
        nc_path.unlink()
    idata.to_netcdf(nc_path)
    meta_path.write_text(json.dumps(meta_expected, indent=2), encoding="utf-8")
    return idata


# ── Strict convergence gate checker ───────────────────────────────────────────

def check_gates(
    idata: az.InferenceData,
    label: str,
    *,
    circ_var_names: tuple[str, ...] = (),
    family: str = "vonmises",
    max_rhat: float = 1.01,
    min_ess: float = 400.0,
) -> dict[str, Any]:
    """Audit EVERY non-obs parameter with circular R-hat/ESS on angular vars."""
    n_div = int(idata.sample_stats.diverging.sum())
    max_td = (
        int(idata.sample_stats["depth"].max())
        if "depth" in idata.sample_stats
        else (
            int(idata.sample_stats["tree_depth"].max())
            if "tree_depth" in idata.sample_stats
            else -1
        )
    )

    circ_set = set(circ_var_names)
    post = idata.posterior
    rows = []
    for var_name in post.data_vars:
        da = post[var_name]
        if any(str(d).startswith("__obs__") for d in da.dims):
            continue
        # For non-centered Normal group effects, Bambi exposes both *_offset and
        # the centered group effect; audit all parameters (including _sigma, _kappa,
        # fixed effects, and centered group effects; skip redundant raw _offset
        # only if its centered counterpart exists so parameter counts match R/brms).
        if var_name.endswith("_offset") and var_name[: -len("_offset")] in post.data_vars:
            continue

        angular = var_name in circ_set
        arr = np.asarray(da.transpose("chain", "draw", ...).values, dtype=float)
        nc, nd = arr.shape[:2]
        flat = arr.reshape(nc, nd, -1)
        extra_dims = [d for d in da.dims if d not in ("chain", "draw")]
        coord_labels = None
        if len(extra_dims) == 1 and extra_dims[0] in da.coords:
            coord_labels = [str(c) for c in da.coords[extra_dims[0]].values]

        for j in range(flat.shape[2]):
            x = flat[:, :, j]
            if flat.shape[2] == 1:
                p_lbl = var_name
            elif coord_labels is not None and len(coord_labels) == flat.shape[2]:
                p_lbl = f"{var_name}[{coord_labels[j]}]"
            else:
                p_lbl = f"{var_name}[{j}]"

            if angular:
                r_hat = float(circular_rhat(x))
                e_bulk = float(circular_ess(x, method="bulk"))
                e_tail = float(circular_ess(x, method="tail"))
                m_val = circ_mean_rad(x)
                s_val = float(scipy.stats.circstd(x.ravel(), high=np.pi, low=-np.pi))
            else:
                r_hat = float(az.rhat(x))
                e_bulk = float(az.ess(x, method="bulk"))
                e_tail = float(az.ess(x, method="tail", prob=(0.05, 0.95)))
                m_val = float(np.mean(x))
                s_val = float(np.std(x, ddof=1))

            rows.append(
                {
                    "model": label,
                    "parameter": p_lbl,
                    "angular": angular,
                    "mean": m_val,
                    "sd": s_val,
                    "rhat": r_hat,
                    "ess_bulk": e_bulk,
                    "ess_tail": e_tail,
                }
            )

    tbl = pd.DataFrame(rows)
    bad = tbl[
        (~np.isfinite(tbl["rhat"]))
        | (tbl["rhat"] >= max_rhat)
        | (~np.isfinite(tbl["ess_bulk"]))
        | (tbl["ess_bulk"] < min_ess)
        | (~np.isfinite(tbl["ess_tail"]))
        | (tbl["ess_tail"] < min_ess)
    ]
    circ_tbl = tbl[tbl["angular"]]
    passed = (n_div == 0) and (len(bad) == 0)

    worst_circ_rhat = float(circ_tbl["rhat"].max()) if len(circ_tbl) else np.nan
    min_circ_bulk = float(circ_tbl["ess_bulk"].min()) if len(circ_tbl) else np.nan
    min_circ_tail = float(circ_tbl["ess_tail"].min()) if len(circ_tbl) else np.nan
    worst_rhat = float(tbl["rhat"].max())
    min_bulk = float(tbl["ess_bulk"].min())
    min_tail = float(tbl["ess_tail"].min())

    print(
        f"[{label}] Div={n_div} | MaxTD={max_td} | Failed={len(bad)}/{len(tbl)} "
        f"({len(circ_tbl)} circ) | CircRhat={worst_circ_rhat:.4f} | "
        f"WorstRhat={worst_rhat:.4f} | MinBulk={min_bulk:.0f} | MinTail={min_tail:.0f} | "
        f"PASS={passed}"
    )
    if len(bad) > 0:
        for _, r in bad.head(8).iterrows():
            print(
                f"   FAIL {r['parameter']}: rhat={r['rhat']:.4f}, "
                f"bulk={r['ess_bulk']:.0f}, tail={r['ess_tail']:.0f}"
            )

    summary = {
        "model": label,
        "family": family,
        "divergences": n_div,
        "max_treedepth": max_td,
        "n_params": int(len(tbl)),
        "n_circ": int(len(circ_tbl)),
        "n_failed": int(len(bad)),
        "worst_circ_rhat": round(worst_circ_rhat, 4) if np.isfinite(worst_circ_rhat) else np.nan,
        "min_circ_ess_bulk": round(min_circ_bulk, 1) if np.isfinite(min_circ_bulk) else np.nan,
        "min_circ_ess_tail": round(min_circ_tail, 1) if np.isfinite(min_circ_tail) else np.nan,
        "worst_rhat": round(worst_rhat, 4),
        "min_ess_bulk": round(min_bulk, 1),
        "min_ess_tail": round(min_tail, 1),
        "gate_pass": bool(passed),
    }
    return {"summary": summary, "params": tbl, "failed": bad}


# ── Trial-level PSIS-LOO ──────────────────────────────────────────────────────

def compute_trial_loo(
    idata: az.InferenceData,
    model: bmb.Model,
    y_col: str,
    label: str,
    *,
    draw_chunk: int = 250,
    cache_path: Path | None = None,
    force: bool = False,
) -> dict[str, Any]:
    """Compute trial-level PSIS-LOO via `unwrap.inference.graph_log_likelihood` (PR #245).

    Uses unwrap's built-in chain-by-chain draw chunking (`chunk=250`) to bound
    Bambi's peak working memory while staying bit-identical to full-array LOO.
    """
    if not force and cache_path is not None and cache_path.exists():
        with cache_path.open("rb") as fh:
            return pickle.load(fh)

    idata_ll = graph_log_likelihood(idata, model, chunk=draw_chunk)
    elpd_i, pk, loo_obj = loo_pointwise(idata_ll, var_name=y_col)
    del idata_ll
    gc.collect()

    pk_rep = pareto_k_report(pk, threshold=0.7)
    out = {
        "model": label,
        "elpd_i": elpd_i,
        "pareto_k": pk,
        "elpd_loo": float(loo_obj.elpd),
        "se_elpd": float(loo_obj.se),
        "p_loo": float(loo_obj.p),
        "n_k_gt_07": int(pk_rep["n_gt"]),
        "n_k_gt_10": int(np.sum(pk > 1.0)),
        "max_k": float(pk_rep["max_k"]),
    }
    if cache_path is not None:
        cache_path.parent.mkdir(parents=True, exist_ok=True)
        with cache_path.open("wb") as fh:
            pickle.dump(out, fh)
    return out


def compare_trial_loo(loo_dict: dict[str, dict[str, Any]], family: str = "vonmises") -> pd.DataFrame:
    """Rank models by trial-level PSIS-LOO with paired ELPD differences."""
    best = max(loo_dict, key=lambda nm: loo_dict[nm]["elpd_loo"])
    rows = []
    for nm, res in loo_dict.items():
        diff, se = elpd_diff_from_pointwise(res["elpd_i"], loo_dict[best]["elpd_i"])
        rows.append(
            {
                "model": nm,
                "family": family,
                "elpd_diff": 0.0 if nm == best else diff,
                "se_diff": 0.0 if nm == best else se,
                "elpd_loo": res["elpd_loo"],
                "se_elpd": res["se_elpd"],
                "p_loo": res["p_loo"],
                "n_k_gt_07": res["n_k_gt_07"],
                "n_k_gt_10": res["n_k_gt_10"],
                "max_k": res["max_k"],
            }
        )
    return pd.DataFrame(rows).sort_values("elpd_loo", ascending=False).reset_index(drop=True)


# ── Adaptive PSIS-LOIO (unwrap PR #227 & #234 + nested session support) ──────

def _psis_weights_and_elpd(ll_da: xr.DataArray) -> tuple[np.ndarray, np.ndarray, np.ndarray, Any]:
    """Compute per-group ELPD, Pareto-k, and normalized PSIS log-weights (S, G)."""
    nc, nd, G = ll_da.shape
    tmp = az.from_dict(
        {
            "posterior": {"_": np.zeros((nc, nd))},
            "log_likelihood": {"group": ll_da.values},
        },
        dims={"group": ["group"]},
        coords={"group": ll_da.coords["group"].values},
    )
    elpd_i, pk, loo_obj = loo_pointwise(tmp, var_name="group")
    # Compute matching PSIS log-weights per group via ArviZ's azstats.psislw
    from arviz_stats.loo.loo_helper import _get_r_eff

    r_eff = _get_r_eff(tmp, nc * nd)
    log_w_mat = np.empty((nc * nd, G), dtype=float)
    for g in range(G):
        ll_g = ll_da.isel(group=g)
        lw_g, _ = (-ll_g).azstats.psislw(r_eff=r_eff, dim=("chain", "draw"))
        lw_flat = np.asarray(lw_g.transpose("chain", "draw").values, dtype=float).reshape(-1)
        log_w_mat[:, g] = lw_flat - logsumexp(lw_flat)
    return elpd_i, pk, log_w_mat, loo_obj


@njit(cache=True)
def _softplus_scalar(x: float) -> float:
    return x + np.log1p(np.exp(-x)) if x > 0.0 else np.log1p(np.exp(x))


@njit(cache=True)
def _log_i0_scalar(x: float) -> float:
    ax = abs(x)
    if ax <= 3.75:
        y = ax / 3.75
        y2 = y * y
        p = 1.0 + y2 * (
            3.5156229
            + y2
            * (
                3.0899424
                + y2 * (1.2067492 + y2 * (0.2659732 + y2 * (0.0360768 + y2 * 0.0045813)))
            )
        )
        return np.log(p)
    y = 3.75 / ax
    p = 0.39894228 + y * (
        0.01328592
        + y
        * (
            0.00225319
            + y
            * (
                -0.00157565
                + y
                * (
                    0.00916281
                    + y
                    * (
                        -0.02057706
                        + y * (0.02635537 + y * (-0.01647633 + y * 0.00392377))
                    )
                )
            )
        )
    )
    return ax - 0.5 * np.log(ax) + np.log(p)


@njit(cache=True)
def _bessel_ratio_and_deriv(k: float) -> tuple[float, float, float]:
    """Return (log I0(k), A(k), A'(k)) accurately for k >= 0."""
    li0 = _log_i0_scalar(k)
    if k < 1e-6:
        return li0, 0.5 * k, 0.5
    # High-accuracy Abramowitz-Stegun polynomial for I1(k)
    if k <= 3.75:
        y = k / 3.75
        y2 = y * y
        i0 = 1.0 + y2 * (
            3.5156229
            + y2
            * (
                3.0899424
                + y2 * (1.2067492 + y2 * (0.2659732 + y2 * (0.0360768 + y2 * 0.0045813)))
            )
        )
        i1 = k * (
            0.5
            + y2
            * (
                0.87890594
                + y2
                * (
                    0.51498869
                    + y2
                    * (
                        0.15084934
                        + y2 * (0.02658733 + y2 * (0.00301532 + y2 * 0.00032411))
                    )
                )
            )
        )
        A = i1 / i0
    else:
        y = 3.75 / k
        p0 = 0.39894228 + y * (
            0.01328592
            + y
            * (
                0.00225319
                + y
                * (
                    -0.00157565
                    + y
                    * (
                        0.00916281
                        + y
                        * (
                            -0.02057706
                            + y * (0.02635537 + y * (-0.01647633 + y * 0.00392377))
                        )
                    )
                )
            )
        )
        p1 = 0.39894228 + y * (
            -0.03988024
            + y
            * (
                -0.00362018
                + y
                * (
                    0.00163801
                    + y
                    * (
                        -0.01031555
                        + y
                        * (
                            0.02282967
                            + y * (-0.02895312 + y * (0.01787654 - y * 0.00420059))
                        )
                    )
                )
            )
        )
        A = p1 / p0
    dA = 1.0 - A / k - A * A
    return li0, A, dA


@njit(cache=True)
def _session_adaptive_1d_ll(
    cos_r: np.ndarray,
    sin_r: np.ndarray,
    eta_s: np.ndarray,
    cos_b: float,
    sin_b: float,
    sd_u: float,
    z_gh: np.ndarray,
    lw_gh: np.ndarray,
) -> float:
    """Adaptive 1D Gauss-Hermite over session offset u ~ N(0, sd_u^2) for one session."""
    n = cos_r.size
    if n == 0:
        return 0.0
    LOG_2PI = 1.8378770664093453
    if sd_u <= 1e-8:
        acc = -n * LOG_2PI
        for t in range(n):
            k = _softplus_scalar(eta_s[t])
            acc += k * (cos_r[t] * cos_b + sin_r[t] * sin_b) - _log_i0_scalar(k)
        return acc

    prec = 1.0 / (sd_u * sd_u)
    log_prior_norm = -0.5 * np.log(2.0 * np.pi * sd_u * sd_u)

    # Find mode of u via damped Newton's method (Liu & Pierce 1994)
    u = 0.0
    for _ in range(25):
        g = -u * prec
        h = -prec
        for t in range(n):
            x = eta_s[t] + u
            k = _softplus_scalar(x)
            s = 1.0 / (1.0 + np.exp(-x)) if x >= 0.0 else np.exp(x) / (1.0 + np.exp(x))
            k2 = s * (1.0 - s)
            _, A, dA = _bessel_ratio_and_deriv(k)
            c_t = cos_r[t] * cos_b + sin_r[t] * sin_b
            g += (c_t - A) * s
            h += (c_t - A) * k2 - dA * s * s
        neg_h = -h if (-h) > 1e-3 * prec else 1e-3 * prec
        step = g / neg_h
        if step > 3.0 * sd_u:
            step = 3.0 * sd_u
        elif step < -3.0 * sd_u:
            step = -3.0 * sd_u
        u += step
        if abs(step) < 1e-7:
            break

    # Curvature scale at mode
    h_mode = -prec
    for t in range(n):
        x = eta_s[t] + u
        k = _softplus_scalar(x)
        s = 1.0 / (1.0 + np.exp(-x)) if x >= 0.0 else np.exp(x) / (1.0 + np.exp(x))
        k2 = s * (1.0 - s)
        _, A, dA = _bessel_ratio_and_deriv(k)
        c_t = cos_r[t] * cos_b + sin_r[t] * sin_b
        h_mode += (c_t - A) * k2 - dA * s * s
    scale = 1.0 / np.sqrt(-h_mode if (-h_mode) > 1e-3 * prec else 1e-3 * prec)

    m = z_gh.size
    mx = -1e300
    vals = np.empty(m, dtype=np.float64)
    for r in range(m):
        uu = u + scale * z_gh[r]
        ll = -n * LOG_2PI - 0.5 * uu * uu * prec + log_prior_norm
        for t in range(n):
            k = _softplus_scalar(eta_s[t] + uu)
            ll += k * (cos_r[t] * cos_b + sin_r[t] * sin_b) - _log_i0_scalar(k)
        # Adaptive GH weight: lw_gh + 0.5 * z^2 + 0.5*log(2*pi) + log(scale)
        v = ll + lw_gh[r] + 0.5 * z_gh[r] * z_gh[r] + 0.5 * LOG_2PI + np.log(scale)
        vals[r] = v
        if v > mx:
            mx = v
    se = 0.0
    for r in range(m):
        se += np.exp(vals[r] - mx)
    return mx + np.log(se)


@njit(parallel=True, cache=True)
def _beta_nested_loio_numba(
    log_y: np.ndarray,
    log_1my: np.ndarray,
    sess_starts: np.ndarray,
    sess_ends: np.ndarray,
    anim_sess_starts: np.ndarray,
    anim_sess_ends: np.ndarray,
    cond_code: np.ndarray,
    C: int,
    mu_lin: np.ndarray,
    phi_lin: np.ndarray,
    X_mu_re: np.ndarray,
    sd_mu_re: np.ndarray,
    sd_mu_sess: np.ndarray,
    sd_phi_anim: np.ndarray,
    sd_phi_sess: np.ndarray,
    qmc_anim: np.ndarray,
    z_sess: np.ndarray,
    lw_sess: np.ndarray,
    do_cond: bool,
) -> tuple[np.ndarray, np.ndarray]:
    """Nested QMC + Gauss-Hermite marginal log-likelihood for Hierarchical Beta LOIO."""
    S = mu_lin.shape[0]
    G = anim_sess_starts.size
    M = qmc_anim.shape[0]
    d_mu = X_mu_re.shape[1]
    ns = z_sess.size
    log_M = np.log(float(M))

    out_full = np.full((S, G), np.nan)
    out_cond = np.full((S, G * C if do_cond else 1), np.nan)

    for s in prange(S):
        sd_ms = sd_mu_sess[s]
        sd_pa = sd_phi_anim[s]
        sd_ps = sd_phi_sess[s]
        for g in range(G):
            s0 = anim_sess_starts[g]
            s1 = anim_sess_ends[g]
            if s1 <= s0:
                continue
            has_c = np.zeros(C, dtype=np.int8)
            max_nt = 0
            for k in range(s0, s1):
                nt_k = sess_ends[k] - sess_starts[k]
                if nt_k > max_nt:
                    max_nt = nt_k
                for idx in range(sess_starts[k], sess_ends[k]):
                    has_c[cond_code[idx]] = 1

            acc_full = np.zeros(M, dtype=np.float64)
            acc_cond = np.zeros((C, M), dtype=np.float64)
            p_buf = np.empty((ns, max_nt), dtype=np.float64)
            phi_buf = np.empty((ns, max_nt), dtype=np.float64)
            lgphi_buf = np.empty((ns, max_nt), dtype=np.float64)
            vals_f = np.empty(ns * ns, dtype=np.float64)
            vals_c = np.empty((C, ns * ns), dtype=np.float64)

            for k in range(s0, s1):
                i0 = sess_starts[k]
                i1 = sess_ends[k]
                nt = i1 - i0
                if nt <= 0:
                    continue
                cnt_c = np.zeros(C, dtype=np.int32)
                for idx in range(i0, i1):
                    cnt_c[cond_code[idx]] += 1

                for m in range(M):
                    a_phi = sd_pa * qmc_anim[m, d_mu]
                    # Hoist 1D evaluations: p depends only on r1, phi depends only on r2
                    for t in range(nt):
                        idx = i0 + t
                        base_m = mu_lin[s, idx]
                        for j in range(d_mu):
                            base_m += sd_mu_re[s, j] * qmc_anim[m, j] * X_mu_re[idx, j]
                        base_p = phi_lin[s, idx] + a_phi
                        for r1 in range(ns):
                            em = base_m + sd_ms * z_sess[r1]
                            pm = (
                                1.0 / (1.0 + np.exp(-em))
                                if em >= 0.0
                                else np.exp(em) / (1.0 + np.exp(em))
                            )
                            p_buf[r1, t] = min(max(pm, 1e-7), 1.0 - 1e-7)
                        for r2 in range(ns):
                            ep = base_p + sd_ps * z_sess[r2]
                            ph = np.exp(min(max(ep, -12.0), 12.0))
                            phi_buf[r2, t] = ph
                            lgphi_buf[r2, t] = math.lgamma(ph)

                    mx_f = -1e300
                    mx_c = np.full(C, -1e300)
                    qidx = 0
                    for r1 in range(ns):
                        lw1 = lw_sess[r1]
                        for r2 in range(ns):
                            lw = lw1 + lw_sess[r2]
                            ll_f = lw
                            if do_cond:
                                for c in range(C):
                                    vals_c[c, qidx] = lw
                            for t in range(nt):
                                idx = i0 + t
                                pm = p_buf[r1, t]
                                ph = phi_buf[r2, t]
                                a_b = pm * ph
                                b_b = (1.0 - pm) * ph
                                lp = (
                                    (a_b - 1.0) * log_y[idx]
                                    + (b_b - 1.0) * log_1my[idx]
                                    + lgphi_buf[r2, t]
                                    - math.lgamma(a_b)
                                    - math.lgamma(b_b)
                                )
                                ll_f += lp
                                if do_cond:
                                    vals_c[cond_code[idx], qidx] += lp
                            vals_f[qidx] = ll_f
                            if ll_f > mx_f:
                                mx_f = ll_f
                            if do_cond:
                                for c in range(C):
                                    if cnt_c[c] > 0 and vals_c[c, qidx] > mx_c[c]:
                                        mx_c[c] = vals_c[c, qidx]
                            qidx += 1

                    sf = 0.0
                    for q in range(ns * ns):
                        sf += np.exp(vals_f[q] - mx_f)
                    acc_full[m] += mx_f + np.log(sf)

                    if do_cond:
                        for c in range(C):
                            if cnt_c[c] > 0:
                                sc = 0.0
                                for q in range(ns * ns):
                                    sc += np.exp(vals_c[c, q] - mx_c[c])
                                acc_cond[c, m] += mx_c[c] + np.log(sc)

            mx_a = -1e300
            for m in range(M):
                if acc_full[m] > mx_a:
                    mx_a = acc_full[m]
            sa = 0.0
            for m in range(M):
                sa += np.exp(acc_full[m] - mx_a)
            out_full[s, g] = mx_a + np.log(sa) - log_M

            if do_cond:
                for c in range(C):
                    if has_c[c]:
                        mxc = -1e300
                        for m in range(M):
                            if acc_cond[c, m] > mxc:
                                mxc = acc_cond[c, m]
                        sc = 0.0
                        for m in range(M):
                            sc += np.exp(acc_cond[c, m] - mxc)
                        out_cond[s, c * G + g] = mxc + np.log(sc) - log_M

    return out_full, out_cond


def halton_normal_mat(M: int, dim: int) -> np.ndarray:
    """Randomized-free Halton sequence mapped to standard Normal quantiles."""
    primes = [2, 3, 5, 7, 11, 13, 17, 19, 23]
    out = np.empty((M, dim), dtype=np.float64)
    for d in range(dim):
        b = primes[d]
        for i in range(1, M + 1):
            f = 1.0
            r = 0.0
            k = i
            while k > 0:
                f /= b
                r += f * (k % b)
                k //= b
            out[i - 1, d] = scipy.stats.norm.ppf(np.clip(r, 1e-6, 1.0 - 1e-6))
    return out


def _jax_has_accelerator() -> bool:
    """Return True iff JAX is importable and has at least one GPU or TPU device."""
    try:
        import jax

        return any(d.platform in ("gpu", "tpu") for d in jax.devices())
    except Exception:
        return False


def _resolve_loio_backend(backend: str) -> str:
    """Resolve 'auto' -> 'jax' when a GPU/TPU is present, else 'numpy' (threaded CPU)."""
    b = str(backend).lower()
    if b == "auto":
        return "jax" if _jax_has_accelerator() else "numpy"
    if b not in ("jax", "numpy"):
        raise ValueError(f"Unknown loio backend {backend!r}; expected 'auto', 'jax', or 'numpy'.")
    return b


def _loio_slice_worker(
    y: np.ndarray,
    group: np.ndarray,
    mu_sub: np.ndarray,
    eta_sub: np.ndarray,
    dk_sub: np.ndarray | None,
    ds_sub: np.ndarray | None,
    cs_sub: np.ndarray | None,
    slopes_sub: list[tuple[np.ndarray, np.ndarray]] | None,
    kappa_link: str,
    method: str,
    n_nodes: int,
    chunk: int,
) -> tuple[np.ndarray, np.ndarray]:
    """Worker for threaded CPU adaptive LOIO across draw slices."""
    return group_marginal_log_likelihood(
        y,
        group,
        mu_sub,
        eta_sub,
        direction_kappa=dk_sub,
        direction_sigma=ds_sub,
        concentration_sigma=cs_sub,
        concentration_slopes=slopes_sub,
        kappa_link=kappa_link,
        method=method,
        n_nodes=n_nodes,
        chunk=chunk,
        backend="numpy",
    )


def _parallel_group_marginal_ll(
    y: np.ndarray,
    group: np.ndarray,
    mu: np.ndarray,
    eta: np.ndarray,
    *,
    direction_kappa: np.ndarray | None = None,
    direction_sigma: np.ndarray | None = None,
    concentration_sigma: np.ndarray | None = None,
    concentration_slopes: list[tuple[np.ndarray, np.ndarray]] | None = None,
    kappa_link: str = "softplus",
    method: str = "adaptive",
    n_nodes: int = 7,
    chunk: int = 64,
    n_jobs: int = 15,
    backend: str = "auto",
    float32: bool = False,
) -> tuple[np.ndarray, np.ndarray]:
    """Call `unwrap.inference.group_marginal_log_likelihood` with PR #239 JAX or 15-thread CPU.

    * `backend="jax"` (or `backend="auto"` with GPU/TPU) delegates directly to
      unwrap's JAX backend (`unwrap._loio_jax`), which JIT-compiles once and
      streams draw batches on the device.
    * `backend="numpy"` (or `backend="auto"` on CPU-only hosts) partitions
      draws across up to `n_jobs` (default 15) OS threads via `prefer="threads"`:
      NumPy/SciPy C ufuncs (`i0e`, `i1e`, `einsum`, `eigh`, `add.reduceat`)
      release the GIL, giving full multi-core speed with zero process-spawn or
      PyMC/PyTensor re-import overhead.
    """
    resolved = _resolve_loio_backend(backend)
    S = mu.shape[0]
    if resolved == "jax":
        jax_chunk = max(int(chunk), 64 if concentration_slopes else 256)
        return group_marginal_log_likelihood(
            y,
            group,
            mu,
            eta,
            direction_kappa=direction_kappa,
            direction_sigma=direction_sigma,
            concentration_sigma=concentration_sigma,
            concentration_slopes=concentration_slopes,
            kappa_link=kappa_link,
            method=method,
            n_nodes=n_nodes,
            chunk=jax_chunk,
            backend="jax",
            float32=float32,
        )

    n_workers = min(int(n_jobs), max(1, os.cpu_count() or 1), max(1, S // 32))
    if n_workers <= 1 or S < 128:
        return group_marginal_log_likelihood(
            y,
            group,
            mu,
            eta,
            direction_kappa=direction_kappa,
            direction_sigma=direction_sigma,
            concentration_sigma=concentration_sigma,
            concentration_slopes=concentration_slopes,
            kappa_link=kappa_link,
            method=method,
            n_nodes=n_nodes,
            chunk=chunk,
            backend="numpy",
        )

    splits = [idx for idx in np.array_split(np.arange(S), n_workers) if idx.size > 0]
    tasks = []
    for idx in splits:
        sub_slopes = (
            [(sd_arr[idx], x_arr) for sd_arr, x_arr in concentration_slopes]
            if concentration_slopes
            else None
        )
        tasks.append(
            delayed(_loio_slice_worker)(
                y,
                group,
                mu[idx],
                eta[idx],
                None if direction_kappa is None else direction_kappa[idx],
                None if direction_sigma is None else direction_sigma[idx],
                None if concentration_sigma is None else concentration_sigma[idx],
                sub_slopes,
                kappa_link,
                method,
                n_nodes,
                chunk,
            )
        )
    parts = Parallel(n_jobs=n_workers, prefer="threads")(tasks)
    ll = np.vstack([p[0] for p in parts])
    labels = parts[0][1]
    return ll, labels


def compute_loio_vonmises(
    idata: az.InferenceData,
    model: bmb.Model,
    df: pd.DataFrame,
    y_col: str,
    label: str,
    *,
    group_col: str = "animal_id",
    session_col: str | None = "session_id",
    strat_col: str | None = None,
    strat_levels: list[str] | None = None,
    slope_cols: tuple[str, ...] = (),
    n_nodes: int = 7,
    method: str = "adaptive",
    cache_path: Path | None = None,
    force: bool = False,
    n_jobs: int = 15,
    backend: str = "auto",
    float32: bool = False,
) -> dict[str, Any]:
    """Leave-One-Individual-Out PSIS-LOIO using unwrap PR #227/#234/#239 engine.

    Uses `unwrap.inference.group_marginal_log_likelihood(..., method="adaptive")`
    with closed-form VonMises `direction_kappa`, `concentration_sigma`, and
    `concentration_slopes`, dispatched to either unwrap's JAX backend (PR #239)
    or 15-thread GIL-releasing NumPy on CPU.
    """
    if not force and cache_path is not None and cache_path.exists():
        with cache_path.open("rb") as fh:
            cached = pickle.load(fh)
        print(
            f"  Loaded cached Adaptive PSIS-LOIO [{label}]: "
            f"ELPD={cached['elpd']:.2f} (SE={cached['se']:.2f}), "
            f"max_k={cached['pareto_k'].max():.3f}, "
            f"k>0.7: {cached['needs_refit'].size}/{cached['groups'].size}"
        )
        return cached

    t0 = time.perf_counter()
    pred_pop = model.predict(
        idata, kind="response_params", include_group_specific=False, inplace=False
    )
    mu_pop = pred_pop.posterior["mu"].values
    kap_pop = pred_pop.posterior["kappa"].values
    eta_pop = inverse_softplus(kap_pop)
    del pred_pop

    y = df[y_col].to_numpy(dtype=float)
    groups = df[group_col].astype(str).to_numpy()
    post = idata.posterior
    nc, nd = int(post.sizes["chain"]), int(post.sizes["draw"])
    S = nc * nd

    dir_kappa = f"1|{group_col}_kappa" if f"1|{group_col}_kappa" in post.data_vars else None
    dir_sigma = f"1|{group_col}_sigma" if f"1|{group_col}_sigma" in post.data_vars else None

    anim_kap_var = f"kappa_1|{group_col}_sigma"
    sess_kap_var = f"kappa_1|{session_col}_sigma" if session_col else None

    if anim_kap_var in post.data_vars and sess_kap_var and sess_kap_var in post.data_vars:
        sd_a = np.asarray(post[anim_kap_var].transpose("chain", "draw").values, dtype=float)
        sd_u = np.asarray(post[sess_kap_var].transpose("chain", "draw").values, dtype=float)
        cs_flat = np.hypot(sd_a, sd_u).reshape(S)
    elif anim_kap_var in post.data_vars:
        cs_flat = np.asarray(post[anim_kap_var].transpose("chain", "draw").values, dtype=float).reshape(S)
    elif sess_kap_var and sess_kap_var in post.data_vars:
        cs_flat = np.asarray(post[sess_kap_var].transpose("chain", "draw").values, dtype=float).reshape(S)
    else:
        cs_flat = None

    dir_k_flat = (
        np.asarray(post[dir_kappa].transpose("chain", "draw").values, float).reshape(S)
        if dir_kappa
        else None
    )
    dir_s_flat = (
        np.asarray(post[dir_sigma].transpose("chain", "draw").values, float).reshape(S)
        if dir_sigma
        else None
    )
    slopes_flat = []
    for col in slope_cols:
        vname = f"kappa_{col}|{group_col}_sigma"
        if vname in post.data_vars:
            slopes_flat.append(
                (
                    np.asarray(post[vname].transpose("chain", "draw").values, float).reshape(S),
                    df[col].to_numpy(dtype=float),
                )
            )

    mu_flat = mu_pop.reshape(S, -1)
    eta_flat = eta_pop.reshape(S, -1)

    resolved_backend = _resolve_loio_backend(backend)
    ll, anim_labels_arr = _parallel_group_marginal_ll(
        y,
        groups,
        mu_flat,
        eta_flat,
        direction_kappa=dir_k_flat,
        direction_sigma=dir_s_flat,
        concentration_sigma=cs_flat,
        concentration_slopes=slopes_flat or None,
        kappa_link="softplus",
        method=method,
        n_nodes=n_nodes,
        chunk=16 if len(slopes_flat) >= 3 else (32 if slopes_flat else 64),
        n_jobs=n_jobs,
        backend=resolved_backend,
        float32=float32,
    )
    ll_da = xr.DataArray(
        ll.reshape(nc, nd, anim_labels_arr.size),
        dims=("chain", "draw", "group"),
        coords={"group": anim_labels_arr},
    )
    elpd_i, pk, log_w, loo_obj = _psis_weights_and_elpd(ll_da)
    res = GroupLOO(elpd_i, pk, anim_labels_arr, ll_da, loo_obj, 0.7)

    # Optional stratified paired LOIO per condition / AGL band using the full-animal
    # PSIS leave-one-individual-out importance weights + unwrap's adaptive engine.
    # Constant-within-stratum slope variances fold exactly into concentration_sigma
    # so every binary/categorical stratum collapses to exact 1D adaptive sinh rule.
    elpd_ic = None
    if strat_col is not None and strat_levels is not None:
        anim_labels = list(res.groups)
        anim_to_idx = {a: i for i, a in enumerate(anim_labels)}
        elpd_ic = pd.DataFrame(
            np.nan, index=anim_labels, columns=list(strat_levels), dtype=float
        )
        strat_vals = df[strat_col].astype(str).to_numpy()
        for lvl in strat_levels:
            mask = strat_vals == lvl
            if not np.any(mask):
                continue
            cs_sub = None if cs_flat is None else cs_flat.copy()
            sub_slopes = []
            for sd_arr, x_arr in slopes_flat:
                xm = x_arr[mask]
                if np.allclose(xm, xm[0]):
                    c_val = float(xm[0])
                    if c_val != 0.0:
                        cs_sub = abs(c_val) * sd_arr if cs_sub is None else np.hypot(cs_sub, c_val * sd_arr)
                else:
                    sub_slopes.append((sd_arr, xm))
            ll_sub, sub_labels = _parallel_group_marginal_ll(
                y[mask],
                groups[mask],
                mu_flat[:, mask],
                eta_flat[:, mask],
                direction_kappa=dir_k_flat,
                direction_sigma=dir_s_flat,
                concentration_sigma=cs_sub,
                concentration_slopes=sub_slopes or None,
                kappa_link="softplus",
                method=method,
                n_nodes=n_nodes,
                chunk=32 if sub_slopes else 64,
                n_jobs=n_jobs,
                backend=resolved_backend,
                float32=float32,
            )
            for j, a_lbl in enumerate(sub_labels):
                gi = anim_to_idx[str(a_lbl)]
                ll_cg = ll_sub[:, j]
                if np.all(np.isfinite(ll_cg)):
                    elpd_ic.loc[str(a_lbl), lvl] = float(logsumexp(log_w[:, gi] + ll_cg))

    dt = time.perf_counter() - t0
    b_tag = f"{resolved_backend}{'/f32' if (resolved_backend == 'jax' and float32) else ''}"
    print(
        f"  Adaptive PSIS-LOIO [{label}] ({b_tag}) in {dt:.2f} s: "
        f"ELPD={res.elpd:.2f} (SE={res.se:.2f}), max_k={res.pareto_k.max():.3f}, "
        f"k>0.7: {res.needs_refit.size}/{res.groups.size}"
    )
    out = {
        "model": label,
        "group_loo": res,
        "elpd_i": res.elpd_i,
        "elpd_ic": elpd_ic,
        "elpd": res.elpd,
        "se": res.se,
        "pareto_k": res.pareto_k,
        "groups": res.groups,
        "needs_refit": res.needs_refit,
        "log_lik": res.log_lik,
    }
    if cache_path is not None:
        cache_path.parent.mkdir(parents=True, exist_ok=True)
        with cache_path.open("wb") as fh:
            pickle.dump(out, fh)
    return out


def compute_loio_beta(
    idata: az.InferenceData,
    model: bmb.Model,
    df: pd.DataFrame,
    y_col: str,
    label: str,
    *,
    group_col: str = "animal_id",
    session_col: str = "session_id",
    strat_col: str | None = None,
    strat_levels: list[str] | None = None,
    mu_slope_cols: tuple[str, ...] = (),
    n_qmc: int = 64,
    n_sess_gh: int = 5,
    cache_path: Path | None = None,
    force: bool = False,
    n_jobs: int = 15,
) -> dict[str, Any]:
    """Nested Individual PSIS-LOIO for Hierarchical Beta models (Family 1 AGL)."""
    if not force and cache_path is not None and cache_path.exists():
        with cache_path.open("rb") as fh:
            cached = pickle.load(fh)
        print(
            f"  Loaded cached Nested Beta PSIS-LOIO [{label}]: "
            f"ELPD={cached['elpd']:.2f} (SE={cached['se']:.2f}), "
            f"max_k={cached['pareto_k'].max():.3f}, "
            f"k>0.7: {cached['needs_refit'].size}/{cached['groups'].size}"
        )
        return cached
    t0 = time.perf_counter()
    try:
        set_num_threads(max(1, min(int(n_jobs), get_num_threads())))
    except Exception:
        pass
    pred_pop = model.predict(
        idata, kind="response_params", include_group_specific=False, inplace=False
    )
    mu_pop = np.clip(pred_pop.posterior["mu"].values, 1e-7, 1.0 - 1e-7)
    phi_pop = np.clip(pred_pop.posterior["kappa"].values, 1e-7, None)
    del pred_pop

    nc, nd, n = mu_pop.shape
    S = nc * nd
    mu_lin = scipy.special.logit(mu_pop).reshape(S, n)
    phi_lin = np.log(phi_pop).reshape(S, n)

    post = idata.posterior
    df_ord = df.reset_index(drop=True).copy()
    df_ord["_orig_idx"] = np.arange(n)
    df_ord["_g"] = df_ord[group_col].astype(str)
    df_ord["_s"] = df_ord[session_col].astype(str)
    df_ord = df_ord.sort_values(["_g", "_s"], kind="stable").reset_index(drop=True)
    order = df_ord["_orig_idx"].to_numpy(int)

    y = df_ord[y_col].to_numpy(float)
    mu_lin = mu_lin[:, order]
    phi_lin = phi_lin[:, order]

    anim_labels = sorted(df_ord["_g"].unique().tolist())
    G = len(anim_labels)
    sess_starts_l, sess_ends_l = [], []
    anim_sess_starts = np.zeros(G, dtype=np.int64)
    anim_sess_ends = np.zeros(G, dtype=np.int64)
    s_cursor = 0
    for gi, albl in enumerate(anim_labels):
        anim_sess_starts[gi] = s_cursor
        sub = df_ord[df_ord["_g"] == albl]
        for _, sgrp in sub.groupby("_s", sort=True):
            idxs = sgrp.index.to_numpy()
            sess_starts_l.append(int(idxs[0]))
            sess_ends_l.append(int(idxs[-1]) + 1)
            s_cursor += 1
        anim_sess_ends[gi] = s_cursor

    sess_starts = np.asarray(sess_starts_l, dtype=np.int64)
    sess_ends = np.asarray(sess_ends_l, dtype=np.int64)

    # Random effects design matrix for mu: intercept + optional slopes
    X_cols = [np.ones(n, dtype=np.float64)]
    sd_cols = [
        np.asarray(post[f"1|{group_col}_sigma"].transpose("chain", "draw").values, float).reshape(S)
    ]
    for col in mu_slope_cols:
        vname = f"{col}|{group_col}_sigma"
        if vname in post.data_vars:
            X_cols.append(df_ord[col].to_numpy(dtype=np.float64))
            sd_cols.append(
                np.asarray(post[vname].transpose("chain", "draw").values, float).reshape(S)
            )
    X_mu_re = np.column_stack(X_cols)
    sd_mu_re = np.column_stack(sd_cols)

    sd_mu_sess = (
        np.asarray(post[f"1|{session_col}_sigma"].transpose("chain", "draw").values, float).reshape(S)
        if f"1|{session_col}_sigma" in post.data_vars
        else np.zeros(S, dtype=np.float64)
    )
    sd_phi_anim = (
        np.asarray(post[f"kappa_1|{group_col}_sigma"].transpose("chain", "draw").values, float).reshape(S)
        if f"kappa_1|{group_col}_sigma" in post.data_vars
        else np.zeros(S, dtype=np.float64)
    )
    sd_phi_sess = (
        np.asarray(post[f"kappa_1|{session_col}_sigma"].transpose("chain", "draw").values, float).reshape(S)
        if f"kappa_1|{session_col}_sigma" in post.data_vars
        else np.zeros(S, dtype=np.float64)
    )

    do_cond = strat_col is not None and strat_levels is not None
    if do_cond:
        lvl_map = {lvl: i for i, lvl in enumerate(strat_levels)}
        cond_code = np.asarray([lvl_map[str(v)] for v in df_ord[strat_col]], dtype=np.int64)
        C = len(strat_levels)
    else:
        cond_code = np.zeros(n, dtype=np.int64)
        C = 1

    qmc_anim = halton_normal_mat(n_qmc, X_mu_re.shape[1] + 1)
    z_s, w_s = np.polynomial.hermite_e.hermegauss(n_sess_gh)
    lw_s = np.log(w_s) - 0.5 * np.log(2.0 * np.pi)

    y_c = np.clip(y, 1e-7, 1.0 - 1e-7)
    ll_full, ll_cond = _beta_nested_loio_numba(
        np.log(y_c),
        np.log(1.0 - y_c),
        sess_starts,
        sess_ends,
        anim_sess_starts,
        anim_sess_ends,
        cond_code,
        C,
        mu_lin,
        phi_lin,
        X_mu_re,
        sd_mu_re,
        sd_mu_sess,
        sd_phi_anim,
        sd_phi_sess,
        qmc_anim,
        z_s.astype(np.float64),
        lw_s.astype(np.float64),
        do_cond,
    )

    ll_da = xr.DataArray(
        ll_full.reshape(nc, nd, G),
        dims=("chain", "draw", "group"),
        coords={"group": np.asarray(anim_labels)},
    )
    elpd_i, pk, log_w, loo_obj = _psis_weights_and_elpd(ll_da)
    gloo = GroupLOO(elpd_i, pk, np.asarray(anim_labels), ll_da, loo_obj, 0.7)

    elpd_ic = None
    if do_cond:
        elpd_ic = pd.DataFrame(np.nan, index=anim_labels, columns=list(strat_levels), dtype=float)
        for ci, lvl in enumerate(strat_levels):
            for gi, albl in enumerate(anim_labels):
                ll_cg = ll_cond[:, ci * G + gi]
                if np.all(np.isfinite(ll_cg)):
                    elpd_ic.loc[albl, lvl] = float(logsumexp(log_w[:, gi] + ll_cg))

    dt = time.perf_counter() - t0
    print(
        f"  Nested Beta PSIS-LOIO [{label}] in {dt:.2f} s: "
        f"ELPD={gloo.elpd:.2f} (SE={gloo.se:.2f}), max_k={gloo.pareto_k.max():.3f}, "
        f"k>0.7: {gloo.needs_refit.size}/{G}"
    )
    out = {
        "model": label,
        "group_loo": gloo,
        "elpd_i": gloo.elpd_i,
        "elpd_ic": elpd_ic,
        "elpd": gloo.elpd,
        "se": gloo.se,
        "pareto_k": gloo.pareto_k,
        "groups": gloo.groups,
        "needs_refit": gloo.needs_refit,
        "log_lik": gloo.log_lik,
    }
    if cache_path is not None:
        cache_path.parent.mkdir(parents=True, exist_ok=True)
        with cache_path.open("wb") as fh:
            pickle.dump(out, fh)
    return out


def compare_loio_dict(loio_dict: dict[str, dict[str, Any]], family: str = "vonmises") -> pd.DataFrame:
    """Rank models via unwrap.inference.compare_group_loo."""
    g_map = {nm: res["group_loo"] for nm, res in loio_dict.items()}
    tbl = compare_group_loo(g_map).rename(
        columns={
            "elpd": "elpd_loio",
            "se": "se_loio",
            "n_k_over_threshold": "n_k_gt_07",
        }
    )
    tbl.insert(1, "family", family)
    return tbl


# ── Residual Circular Autocorrelation Diagnostic (lags 1, 2, 3) ──────────────

def compute_circular_residual_autocorrelation(
    idata: az.InferenceData,
    model: bmb.Model,
    df: pd.DataFrame,
    y_col: str,
    model_name: str,
    *,
    session_col: str = "session_id",
    order_col: str = "session_trial_order",
    lags: tuple[int, ...] = (1, 2, 3),
    n_draws: int = 250,
    n_perm: int = 400,
    seed: int = 20261230,
) -> pd.DataFrame:
    """Compute circular residual autocorrelation at exact lag steps within sessions.

    Respects session boundaries and trial-order gaps: a pair (t1, t2) enters lag k
    only when session_id[t1] == session_id[t2] and order[t2] - order[t1] == k.
    Compares posterior residual correlation against a within-session permutation null.
    """
    y = df[y_col].to_numpy(dtype=float)
    sess = df[session_col].astype(str).to_numpy()
    pos = pd.to_numeric(df[order_col], errors="coerce").to_numpy(dtype=float)

    nc = int(idata.posterior.sizes["chain"])
    nd = int(idata.posterior.sizes["draw"])
    per_chain = max(1, int(np.ceil(n_draws / nc)))
    draw_sel = np.linspace(0, nd - 1, min(nd, per_chain), dtype=int)
    sub_idata = xr.DataTree.from_dict({"posterior": idata.posterior.isel(draw=draw_sel)})
    pred = model.predict(sub_idata, kind="response_params", inplace=False)
    mu_sub = wrap_pi(pred.posterior["mu"].values).reshape(-1, len(df))[:n_draws]
    kap_sub = pred.posterior["kappa"].values.reshape(-1, len(df))[:n_draws]
    del pred, sub_idata

    # Expected unit vector E[exp(i y)] = A1(kappa) * exp(i mu)
    exp_vec = A_of_kappa(kap_sub) * np.exp(1j * mu_sub)  # (D, N)
    obs_vec = np.exp(1j * y)[None, :]  # (1, N)
    resid = obs_vec - exp_vec  # (D, N) complex
    resid_mean = resid.mean(axis=0)  # (N,) for permutation null

    # Build exact lag pairs respecting session boundaries and trial-order gaps
    sess_groups: dict[str, np.ndarray] = {}
    for idx, s in enumerate(sess):
        sess_groups.setdefault(s, []).append(idx)
    sess_groups = {s: np.asarray(idxs, dtype=int) for s, idxs in sess_groups.items()}

    rng = np.random.default_rng(seed)
    rows = []
    for k in lags:
        i1_list: list[int] = []
        i2_list: list[int] = []
        for s, idxs in sess_groups.items():
            p_map = {
                int(round(pos[i])): i
                for i in idxs
                if np.isfinite(pos[i]) and np.isfinite(y[i])
            }
            for p_val, idx1 in p_map.items():
                idx2 = p_map.get(p_val + k)
                if idx2 is not None:
                    i1_list.append(idx1)
                    i2_list.append(idx2)
        n_pairs = len(i1_list)
        if n_pairs < 5:
            rows.append(
                {
                    "model": model_name,
                    "y_col": y_col,
                    "lag": k,
                    "pairs": n_pairs,
                    "mean": np.nan,
                    "lo90": np.nan,
                    "hi90": np.nan,
                    "null_mean": np.nan,
                    "null_lo90": np.nan,
                    "null_hi90": np.nan,
                    "exceeds_null90": False,
                }
            )
            continue

        i1 = np.asarray(i1_list, dtype=int)
        i2 = np.asarray(i2_list, dtype=int)
        e1 = resid[:, i1]
        e2 = resid[:, i2]
        num = np.sum(e1.real * e2.real + e1.imag * e2.imag, axis=1)
        den = np.sqrt(
            np.sum(e1.real**2 + e1.imag**2, axis=1)
            * np.sum(e2.real**2 + e2.imag**2, axis=1)
        )
        r_draws = np.where(den > 0, num / den, 0.0)
        iv = interval_row(r_draws, prob=0.90)

        # Within-session permutation null on posterior-mean residuals
        null_r = np.empty(n_perm, dtype=float)
        perm_vec = resid_mean.copy()
        for pi in range(n_perm):
            for idxs in sess_groups.values():
                if len(idxs) > 1:
                    perm_vec[idxs] = rng.permutation(resid_mean[idxs])
            pe1 = perm_vec[i1]
            pe2 = perm_vec[i2]
            pden = np.sqrt(np.sum(np.abs(pe1) ** 2) * np.sum(np.abs(pe2) ** 2))
            null_r[pi] = float(np.sum(pe1.real * pe2.real + pe1.imag * pe2.imag) / pden) if pden > 0 else 0.0
        n_lo, n_hi = np.quantile(null_r, [0.05, 0.95])
        rows.append(
            {
                "model": model_name,
                "y_col": y_col,
                "lag": int(k),
                "pairs": int(n_pairs),
                "mean": float(iv["mean"]),
                "lo90": float(iv["low"]),
                "hi90": float(iv["high"]),
                "null_mean": float(np.mean(null_r)),
                "null_lo90": float(n_lo),
                "null_hi90": float(n_hi),
                "exceeds_null90": bool(iv["mean"] > n_hi),
            }
        )
    return pd.DataFrame(rows)
