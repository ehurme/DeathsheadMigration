# CLAUDE.md

Guidance for Claude Code in this repo. `AGENTS.md` has a longer inventory of scripts and packages; this file covers what you need to work safely and flags where `AGENTS.md` has drifted from the repo.

## What this is

Research analysis scripts for Death's-head hawkmoth (*Acherontia atropos*) migration: Movebank tag tracks (2024 TinyFox, 2025 NanoFox/WildCloud), ERA5 weather annotation, VIIRS artificial light at night (ALAN), iNaturalist/GBIF occurrences, and VR flight-choice trials. It is **not a package**: there's no build, no tests, no CI, and no dependency manifest. Scripts are run interactively, top to bottom, in RStudio (`DeathsheadMigration.Rproj`) with the working directory at the repo root.

- `R/`: all substantive analysis (~26 standalone scripts).
- `python/`: iNaturalist fetching (`pynaturalist_get_observation.py`, two notebooks) and Earth Engine VIIRS extraction (`VIIRS_lightatnight_europe.ipynb`).
- `cache/`: RDS caches written by scripts. It is gitignored (`/cache/`) and currently empty.

## External dependencies (scripts won't run without them)

1. **Dropbox data**, reached by relative paths from the repo root: `../../../Dropbox/MPI/Moths/{Data,Plots}/...`. Moving the repo breaks these.
2. **Sibling repo** `../SigfoxTagPrep/R/`, which supplies most helpers via `source()`: `import_nanofox_movebank`, `annotate_era5`, `calculate_wind_features`, `scantrack`, `extract_avg_night_env`, `extract_sunset_env`, `add_env_many_offsets`, `plot_variable_env_ridges`, `mt_add_start`, `pressure_to_altitude_m`, `scan_night_wind_profile`, `lagerveld_flight_profile`, `extract_elevation_segments`. To find out what a helper does, read it there. It isn't defined in this repo.
3. **Credentials** in `../../../Desktop/movebank_login.R` (Movebank login plus map-tile tokens), used by `movevis_animation.R` and `moth_tracks_satellite_map.R`. Never copy these into the repo.

You usually can't execute the scripts from this environment. Check changes by reading the code carefully, and tell the user which script and section they should rerun.

## Core data objects

`import_nanofox_movebank(study_id = 4588350807)` returns a list that is saved as a `.robj` with four objects:
- `moths`: the full list.
- `m`: full event data (`move2`).
- `ml`: location fixes (`move2`/`sf`). Most analyses use this one.
- `md`: daily summaries.

Several dated snapshots exist, and **different scripts load different ones**:
- `moth_move2.R` → `moths24_25_move2_20260828.robj`
- `moth_ALAN_migration.R`, `export_shape_moth_full.R`, `moth_tracks_satellite_map.R` → `moths24_25_move2_20260710.robj`
- `m2_*`, `moth_azimuth.R`, `displacement_d_threshold.R` → undated `moths24_25_move2.robj`

When you update a pipeline, check which snapshot it reads before you assume which columns exist. Columns differ by tag year: 2024 has daily VeDBA, 2025 has per-message VeDBA and pressure. `moth_move2.R` detects columns per year for this reason.

## Main pipelines

- **`R/moth_move2.R`** (primary, ~1050 lines, sections `# ── N. ... ──`):
  1. Import (section 0 calls the Movebank API only when the dated `.robj` snapshot is missing. For a new download, change the date in `snapshot_file`).
  2. Bearings and ground speed.
  3. GMM (`mclust`) classification of non-movers, partial movers and migrants on net displacement.
  4. VeDBA flight/rest segmentation.
  5. Individual-night unit.
  6. ERA5 annotation of candidate migration nights. Cached per year as `cache/ml_era5_annotated_<year>.rds`, and the "Cache invalidation" block removes it.
  7. Wind-selectivity summaries (`cache/individual_night_wind.rds`, `good_nights.rds`) and plots to Dropbox `Plots/`.
- **`R/moth_ALAN_migration.R`** (~760 lines, sections `## ---- N. ... ----`):
  1. Migration nights (≥ `min_displacement_km`).
  2. Tracks interpolated at 250 m across monthly `Data/ALAN/VIIRS_avg_rad_Europe_*.tif`.
  3. Random-bearing null paths.
  4. `lmer` comparison of used vs. available.
  5. An iSSF arm (`amt`, EPSG:3035) with simulated paths.

  Results cache to `cache/*.rds`. Config sits at the top, with `set.seed(42)`.
- **`R/moth_all_tracks.R`** combines Movebank 2024/2025, WildCloud 2026 and CTT 2026 into one harmonised `locs` table, maps it, and reruns the `moth_move2.R` analyses on all years.
  - Analyses: GMM classification, individual-night unit, per-year ERA5 annotation, `find_complete_nights`, wind profiles and wind selectivity.
  - It sources `wildcloud_2026.R` / `ctt_tracks.R` if their `.robj` files are missing.
  - Movement metrics are recomputed identically for every source. `tag_pressure_hpa` holds each firmware's pressure used for flight-level matching; CTT has none.
  - ERA5 caches are `cache/all_era5_annotated_<year>.rds`, separate from `moth_move2.R`'s.
  - Sections 0–4 are saved before ERA5. The script stops there if the `era5_dir` network share is unreachable.
  - `mclust` masks `dplyr::count` and `purrr::map`. Re-running `library()` doesn't move it once `moth_move2.R` has attached it in the session. The 2026 scripts therefore call `dplyr::count()` / `purrr::map()` explicitly; keep doing so. `Mclust()` itself needs `mclust` attached; `mclust::Mclust` alone fails to find `mclustBIC`.
- **2026 import helpers** (sourced by the 2026 scripts):
  - [R/read_tagging_sheet.R](R/read_tagging_sheet.R) turns `Data/Moth tagging 2026.xlsx` into one row per tag. It parses the mixed local-time formats, merges duplicate tag rows with a warning, and falls back to capture coordinates.
  - [R/read_wildcloud_records.R](R/read_wildcloud_records.R) parses any WildCloud records CSV. Sensor columns come from their "`<var> <N> min ago (<unit>)`" headers, so firmwares (30dayFSP, 10day) share one schema.
  - Use `data.table::fread` in these helpers rather than `library(data.table)`, which masks `dplyr::first`.
- **`R/wildcloud_2026.R`**: combines all collaborators' 2026 WildCloud exports (paths in `wc_files`, temporary until the tracks are on Movebank).
  - Outputs are `wc_messages` (union of firmware columns), long and wide sensor tables, and a `move2` object in `Data/rdata/wildcloud_2026.robj`, plus plots in `Plots/wildcloud_2026/`.
  - Tags with no release time in the sheet use `season_start`.
- **`R/ctt_tracks.R`**: 2026 CTT tags (Bluetooth, crowd-sourced iOS fixes, ~GPS precision, irregular gaps). It doesn't use Movebank or SigfoxTagPrep. Inputs are `Data/*detections_export*.csv` plus `Data/Moth tagging 2026.xlsx` (rows where `firmware == "CTT"`, mixed deployment-time formats in local time). The script drops pre-release test fixes, de-duplicates multi-phone detections, prepends the release point, and measures per-night distance between the last fixes of consecutive tracked nights. Outputs go to `Data/rdata/ctt_2026_move2.robj` and `Plots/CTT/`. `conf` is *assumed* to be an error radius in m.
- **`R/m2_extract_*.R` → `R/m2_ridgeplots.R`**: per-fix, sunset, and average-night ERA5 extraction saved to Dropbox `Data/rdata/`, then ridge plots.
- The remaining scripts are visualisation (`animate_*`, `movevis_animation.R`, `moth_tracks_satellite_map.R`), data prep (`prep_wildcloud_movebank.R`, `export_shape_moth_full.R`) and exploration.

**Shared settings:** [R/shared.R](R/shared.R) holds `min_displacement_km` (50 km), `SSW_MIN`/`SSW_MAX`, the flight speeds (`vmp_use` etc.), `solar_night()`, `safe_min`/`safe_max` and `save_plot_retry()`. The main pipelines, `moth_tracks_satellite_map.R` and the 2026 scripts source it. Change these values there, never in a script. Every script that flags migration nights uses the `moth_move2.R` section 5 rule: Haversine distance from the end of the previous consecutive solar night (else the first fix of the night) to the end of this night.

## Legacy and broken scripts (don't use as templates)

- `animate_moth_raster*.R` use older paths (`Dropbox/MPI/Wingbeat/Moths/...`, ERA5 from `Dropbox/MPI/Noctule/Data/ECMWF/`). `displacement_d_threshold.R` saves into `Dropbox/MPI/Leisleri/`.

## Where AGENTS.md is out of date

- The `moth_full_points.*` and `moth_full_tracks.*` shapefiles and `python/results/` aren't in the repo. Shapefiles and CSVs are gitignored.
- It doesn't list `animate_neon.R`.

## Conventions

- Newer scripts: base pipe `|>`, `message()` for progress, config variables grouped at the top, `# ── Section ──` headers. Older scripts use `%>%`. Match whichever style the file you're editing uses.
- `snake_case` names. Load packages with `library()` at the top.
- Write plots to Dropbox `Plots/`. When you save several plots in a row into Dropbox, use `save_plot_retry()` (from `R/shared.R`) to get past transient Dropbox file locks.
- Paths: Dropbox paths are relative to the repo root (`../../../Dropbox/...`). Nextcloud paths use `file.path(Sys.getenv("USERPROFILE"), "Nextcloud/...")`. Never hard-code `C:/Users/<name>`: the scripts run under two user profiles.
- Gitignored: `.rds`, `.RData`, `.csv`, `.png`, `.pdf`, and shapefile components. Don't commit data outputs or anything with credentials.
