"""Import reconciled VR trial and long-distance tables from the Codex audit bundle.

Reads `Moth_VR_2026_with_unwrap.zip` (read-only) and exports drop-in reconciled CSVs
into `cache/codex_reconciled/` compatible with `vr_unwrap_heading.py`,
`vr_agl_straightness.py`, and `vr_long_distance.py`:
  * `cache/codex_reconciled/vr_trials_reconciled.csv` (9,116 reconciled trials)
  * `cache/codex_reconciled/long_minutes.csv`         (6,304 qualifying 1-min bins)
  * `cache/codex_reconciled/long_trials.csv`          (210 long-distance trials)
  * `cache/codex_reconciled/import_summary.json`      (provenance & counts)

Reconciliation improvements over legacy `R/vr_extract_trials.R`:
  1. Reconciles animal IDs against the lab register + FlyMetaData.json (removes the
     3 AGL placeholder IDs splitting Moths 70 & 71 and unidentified 20261117_161505:VR1).
  2. Excludes hardware/log anomalies (e.g. rotated ceiling display on 20261120_134843_VR1)
     and trials overlapping active `autoTrimEnabled`.
  3. Uses the camera-validated 2-second bilateral wing-movement flight screen while
     retaining `qc90`, `mean_hdg_b5`, `keep_hdg_b5`, `R_rot_b5`, `keep_R_b5`,
     `early_bearing`/`late_bearing`, `late_R`, `seed_mode`, and `order_regime`.
  4. Expands Milky Way coverage through Dec 17, 2026 (including the Dec 14-17
     shuffled cue-order phase) and adds the 40-min Long Distance dataset.

Usage:
  python python/vr_import_codex.py
  python python/vr_import_codex.py --zip ../../../Dropbox/MPI/Moths/Documents/Codex/Moth_VR_2026_with_unwrap.zip
"""

from __future__ import annotations

import argparse
import hashlib
import io
import json
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

DEFAULT_ZIP_CANDIDATES = [
    Path("../../../Dropbox/MPI/Moths/Documents/Codex/Moth_VR_2026_with_unwrap.zip"),
    Path("C:/Users/Edward/Dropbox/MPI/Moths/Documents/Codex/Moth_VR_2026_with_unwrap.zip"),
    Path("/mnt/c/Users/Edward/Dropbox/MPI/Moths/Documents/Codex/Moth_VR_2026_with_unwrap.zip"),
]
DEFAULT_OUT_DIR = Path("cache/codex_reconciled")


def resolve_zip_path(user_path: str | Path | None = None) -> Path:
    if user_path is not None:
        p = Path(user_path)
        if not p.exists():
            raise FileNotFoundError(f"Codex zip not found: {p}")
        return p
    for cand in DEFAULT_ZIP_CANDIDATES:
        if cand.exists():
            return cand
    raise FileNotFoundError(
        "Could not locate Moth_VR_2026_with_unwrap.zip. Pass --zip <path>."
    )


def _read_zip_csv(zf: zipfile.ZipFile, member: str, **kwargs) -> pd.DataFrame:
    with zf.open(member) as fp:
        return pd.read_csv(io.BytesIO(fp.read()), low_memory=False, **kwargs)


def import_codex_tables(zip_path: Path, out_dir: Path) -> dict:
    out_dir.mkdir(parents=True, exist_ok=True)
    print(f"Importing reconciled tables from: {zip_path}")

    with zipfile.ZipFile(zip_path, "r") as zf:
        inc = _read_zip_csv(zf, "Moth_VR_2026/02_included_trials.csv")
        bridge = _read_zip_csv(zf, "Moth_VR_2026/unwrap_results/inputs/trials.csv")
        agl_trips = _read_zip_csv(zf, "Moth_VR_2026/tables/agl_triplets.csv")
        long_min = _read_zip_csv(zf, "Moth_VR_2026/unwrap_results/inputs/long_minutes.csv")
        long_tr = _read_zip_csv(zf, "Moth_VR_2026/unwrap_results/inputs/long_trials.csv")

    assert inc["trial_id"].is_unique, "02_included_trials.csv has duplicate trial_id"
    assert bridge["trial_id"].is_unique, "inputs/trials.csv has duplicate trial_id"
    assert set(inc["trial_id"]) == set(bridge["trial_id"]), "trial_id mismatch between 02_included_trials and inputs/trials"

    bridge_extra_cols = [
        "trial_id",
        "start_raw_deg",
        "mean_hdg_b5",
        "R_rot_b5",
        "keep_hdg_b5",
        "keep_R_b5",
        "b5_s",
        "keep_b5_s",
        "duration_sec",
        "prop_flying",
        "n_flight_stops",
        "qc90",
        "repo_selected",
    ]
    merged = inc.merge(bridge[bridge_extra_cols], on="trial_id", how="inner", validate="1:1")

    # Mark exact 125 matched Jaman AGL triplets (8 verified moths)
    trip_keys = set(zip(agl_trips["key"].astype(str), agl_trips["loop"].astype(int)))
    merged["in_agl_triplet"] = [
        (fam == "AGL") and bool(lok) and ((str(k), int(lp)) in trip_keys)
        for fam, lok, k, lp in zip(
            merged["family"],
            merged["late_ok"],
            merged["key"],
            merged["loop"].fillna(-1).astype(int),
        )
    ]

    # Clean integer-string animal IDs
    aid_clean = merged["animal_id"].apply(
        lambda v: str(int(v)) if pd.notna(v) and float(v).is_integer() else str(v)
    )
    clock_h = pd.to_numeric(merged["clock_hour"], errors="coerce").to_numpy(dtype=float)
    tod_rad = 2.0 * np.pi * clock_h / 24.0

    # Harmonised output table: drop-in compatible with vr_unwrap_heading.py & vr_agl_straightness.py
    # while retaining every reconciled Codex diagnostic column.
    out_df = pd.DataFrame(
        {
            "trial_id": merged["trial_id"].astype(str),
            "source_folder": merged["run_id"].astype(str),
            "session_id": merged["key"].astype(str),
            "experiment_date": merged["date"].astype(str),
            "animal_id": aid_clean,
            "vr": merged["vr"].astype(str),
            "family": merged["family"].astype(str),
            "condition_codex": merged["condition"].astype(str),
            "config_file": merged["config"].astype(str),
            "current_trial": merged["order"].astype(int),
            "session_trial_order": merged["order"].astype(int),
            "loop": merged["loop"],
            "step": merged["step"],
            "planned_s": merged["planned_s"],
            "agl_m": merged["agl_m"],
            "start_heading_deg": merged["start_raw_deg"].fillna(merged["observed_yaw"]),
            "observed_yaw": merged["observed_yaw"],
            "start_deg": merged["start_deg"],
            # Use bilateral-masked post-5s heading & R as primary reconciled values,
            # while keeping unmasked mean_hdg_b5 / R_rot_b5 and second-half late_* alongside
            "mean_hdg_b5": merged["keep_hdg_b5"].fillna(merged["mean_hdg_b5"]),
            "mean_hdg_b5_unmasked": merged["mean_hdg_b5"],
            "keep_hdg_b5": merged["keep_hdg_b5"],
            "R_rot_b5": merged["keep_R_b5"].fillna(merged["R_rot_b5"]),
            "R_rot_b5_unmasked": merged["R_rot_b5"],
            "keep_R_b5": merged["keep_R_b5"],
            "R_mov_b5": merged["late_R"],  # cross-check straightness metric for AGL plots
            "R": merged["R"],
            "bearing": merged["bearing"],
            "early_R": merged["early_R"],
            "early_bearing": merged["early_bearing"],
            "late_R": merged["late_R"],
            "late_bearing": merged["late_bearing"],
            "late_turn_dps": merged["late_turn_dps"],
            "late_net_dps": merged["late_net_dps"],
            "duration_sec": merged["duration_sec"],
            "span_s": merged["span_s"],
            "usable_s": merged["usable_s"],
            "usable_frac": merged["usable_frac"],
            "flight_frac": merged["flight_frac"],
            "prop_flying": merged["prop_flying"],
            "n_flight_stops": merged["n_flight_stops"],
            "qc90": merged["qc90"].astype(bool),
            "late_ok": merged["late_ok"].astype(bool),
            "both_ok": merged["both_ok"].astype(bool),
            "clean": merged["clean"].astype(bool),
            "balanced": merged["balanced"].astype(bool),
            "in_agl_triplet": merged["in_agl_triplet"].astype(bool),
            "seed_mode": merged["seed_mode"].astype(str),
            "order_regime": merged["order_regime"].fillna("fixed_agl").astype(str),
            "id_status": merged["id_status"].astype(str),
            "sex": merged["sex"].astype(str),
            "trim_overlap": merged["trim_overlap"],
            "clock_hour": clock_h,
            "tod_sin1": np.sin(tod_rad),
            "tod_cos1": np.cos(tod_rad),
            "median_tortuosity": np.nan,
            "repo_selected": merged["repo_selected"],
        }
    )

    trials_path = out_dir / "vr_trials_reconciled.csv"
    long_min_path = out_dir / "long_minutes.csv"
    long_tr_path = out_dir / "long_trials.csv"

    out_df.to_csv(trials_path, index=False)
    long_min.to_csv(long_min_path, index=False)
    long_tr.to_csv(long_tr_path, index=False)

    # Summary audit
    mw60 = out_df[(out_df["family"] == "MW") & (out_df["planned_s"] == 60)]
    agl_all = out_df[out_df["family"] == "AGL"]
    agl_t = out_df[out_df["in_agl_triplet"]]
    summary = {
        "source_zip": str(zip_path),
        "total_trials": int(len(out_df)),
        "total_animals": int(out_df["animal_id"].nunique()),
        "date_range": [str(out_df["experiment_date"].min()), str(out_df["experiment_date"].max())],
        "families": out_df["family"].value_counts().to_dict(),
        "mw_60s_all": {
            "trials": int(len(mw60)),
            "animals": int(mw60["animal_id"].nunique()),
            "sessions": int(mw60["session_id"].nunique()),
            "late_ok": int(mw60["late_ok"].sum()),
            "both_ok": int(mw60["both_ok"].sum()),
            "qc90": int(mw60["qc90"].sum()),
            "order_regimes": mw60["order_regime"].value_counts().to_dict(),
            "seed_modes": mw60["seed_mode"].value_counts().to_dict(),
        },
        "agl_jaman": {
            "included_trials": int(len(agl_all)),
            "included_animals": int(agl_all["animal_id"].nunique()),
            "triplet_trials": int(len(agl_t)),
            "triplet_animals": int(agl_t["animal_id"].nunique()),
            "triplet_sessions": int(agl_t["session_id"].nunique()),
            "triplet_both_ok": int(agl_t["both_ok"].sum()),
        },
        "long_distance": {
            "trials": int(len(long_tr)),
            "minutes": int(len(long_min)),
            "animals": int(long_min["animal_id"].nunique()),
            "sessions": int(long_min["key"].nunique()),
        },
        "sha256": {
            "vr_trials_reconciled.csv": hashlib.sha256(trials_path.read_bytes()).hexdigest()[:16],
            "long_minutes.csv": hashlib.sha256(long_min_path.read_bytes()).hexdigest()[:16],
            "long_trials.csv": hashlib.sha256(long_tr_path.read_bytes()).hexdigest()[:16],
        },
    }
    (out_dir / "import_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))
    print(f"Wrote reconciled datasets to {out_dir}")
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description="Import reconciled VR trial tables from Codex bundle.")
    parser.add_argument("--zip", type=str, default=None, help="Path to Moth_VR_2026_with_unwrap.zip")
    parser.add_argument("--out-dir", type=str, default=str(DEFAULT_OUT_DIR), help="Output directory")
    args = parser.parse_args()
    import_codex_tables(resolve_zip_path(args.zip), Path(args.out_dir))


if __name__ == "__main__":
    main()
