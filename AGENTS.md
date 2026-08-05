# Agent Guide — DeathsheadMigration

This file is written for AI coding agents. It describes the project as it actually exists today.

## 1. Project overview

`DeathsheadMigration` is a research codebase for analysing migration of the Death's-head hawkmoth, *Acherontia atropos*. The work combines:

- **Bio-logging / telemetry** — movement data from TinyFox/NanoFox tags and Movebank.
- **Environmental annotation** — ERA5 reanalysis weather matched to tracks (wind, temperature, pressure, cloud cover, precipitation).
- **Artificial light at night (ALAN)** — VIIRS monthly `avg_rad` composites used to test whether migrating moths select for or against lit areas.
- **Citizen-science occurrence data** — iNaturalist/GBIF observations for phenology and distribution maps.
- **Virtual-reality experiments** — analysis of flight-choice CSV logs.

The repository is intentionally a collection of analysis scripts rather than a reusable package. Most outputs (plots, animations, RDS caches, shapefiles) are generated and stored elsewhere; this repo holds the code and a small set of committed artefacts.

## 2. Repository layout

```text
.
├── R/                              # R analysis scripts (primary code)
│   ├── moth_move2.R                # Core pipeline: import Movebank data, classify movers/migrants, ERA5 annotation
│   ├── moth_ALAN_migration.R     # ALAN exposure analysis + random-bearing null model + iSSF
│   ├── export_shape_moth_full.R    # Export Movebank tracks to point/line shapefiles
│   ├── moth_tracks_satellite_map.R # Static map of tracks on satellite basemap
│   ├── m2_extract_env.R            # Extract per-fix ERA5 environmental variables
│   ├── m2_extract_avg_night_env.R  # Average nightly weather around previous location
│   ├── m2_extract_sunset_weather.R # Sunset-centred weather extraction
│   ├── m2_ridgeplots.R             # Ridge plots of weather at migration times
│   ├── displacement_d_threshold.R  # Gaussian mixture model to set migration threshold
│   ├── moth_azimuth.R              # Circular kernel density of flight bearings
│   ├── prep_wildcloud_movebank.R   # Convert WildCloud CSVs to Movebank upload format
│   ├── animate_*.R                 # Map and raster animations (gganimate, moveVis, av)
│   ├── inaturalist_mothmap.R       # Occurrence maps from iNaturalist/GBIF
│   ├── moth_inat.R                 # GBIF/iNaturalist summary plots
│   ├── Explore_moths.R             # Early exploratory plots and summary stats
│   ├── VR_trials.R                 # Virtual-reality flight choice analysis
│   └── NSD.R                       # Net squared displacement / altitude / wingbeat exploration
├── python/                         # Python notebooks and one script
│   ├── pynaturalist_get_observation.py   # Fetch A. atropos observations from iNaturalist
│   ├── dhhm_inat_pipeline.ipynb    # Integrated iNat fetch → clean → SDM/phenology/migration-wave notebook
│   ├── pyinaturalist_atropos.ipynb # Another iNaturalist fetch notebook
│   └── VIIRS_lightatnight_europe.ipynb   # Google Earth Engine VIIRS extraction
├── cache/                          # Intermediate RDS/CSV outputs from ALAN and iSSF runs
├── python/results/                 # CSV outputs from the iNaturalist pipeline
├── moth_full_points.*              # Committed point shapefile exported by R/export_shape_moth_full.R
├── moth_full_tracks.*              # Committed line shapefile exported by R/export_shape_moth_full.R
├── DeathsheadMigration.Rproj       # RStudio project file
├── README.md                       # One-line project title only
└── LICENSE                         # Apache-2.0
```

## 3. Technology stack

### Primary language
- **R** — all substantive analysis lives in `R/`.

### Secondary language
- **Python** — only for iNaturalist data retrieval and light-at-night extraction via Google Earth Engine (`python/`).

### Key R packages used across the codebase
- Movement / telemetry: `move2`, `move`, `moveVis`, `amt`, `circular`.
- Spatial: `sf`, `terra`, `tidyterra`, `rnaturalearth`, `maptiles`, `ggspatial`, `elevatr`.
- Visualisation: `ggplot2`, `gganimate`, `ggridges`, `ggpubr`, `cowplot`, `ggshadow`, `plotly`.
- Modelling / stats: `mclust`, `lme4`.
- Data handling: `tidyverse`, `data.table`, `janitor`, `lubridate`, `units`.
- Other: `geosphere`, `suncalc`, `av`, `gifski`, `fs`, `rinat`.

### Python packages (notebooks)
- `pyinaturalist`, `pandas`, `geopandas`, `numpy`, `matplotlib`, `seaborn`, `scikit-learn`, `scipy`, `rioxarray`, `rasterio`, `geodatasets`, `earthengine-api`, `geemap`.

### Project / dependency management
- **There is no `DESCRIPTION`, `renv.lock`, `requirements.txt`, `pyproject.toml`, `setup.py`, or `package.json`.**
- Dependencies are loaded ad-hoc with `library()` / `pacman::p_load()` at the top of each script.
- To run scripts you must install the required packages manually in your R / Python environment.

## 4. Build, run, and test commands

### No build system
- This is a script collection, not a package. There is nothing to compile, no `R CMD build`, and no `make` target.

### How to run analyses
1. Open `DeathsheadMigration.Rproj` in RStudio or set the working directory to the repository root.
2. Install missing R packages (see package list above) with `install.packages()`.
3. Ensure external data paths exist (see §5 Data layout).
4. Source/run individual scripts, e.g.:
   ```r
   source("R/moth_move2.R")
   source("R/moth_ALAN_migration.R")
   ```
5. For Python notebooks, use Jupyter or VS Code with the appropriate conda/virtual environment and install packages with `pip install` as shown in the notebook cells.

### No automated tests
- There are no unit tests, no CI configuration (`.github/workflows/`), and no test runner.
- Validation is manual: run a script, inspect plots/outputs, and check that RDS/CSV/shapefile outputs were created.

### Typical manual checks
- `cache/` contains expected `.rds`/`.csv` files after running `R/moth_ALAN_migration.R`.
- `python/results/` contains expected CSVs after running `python/dhhm_inat_pipeline.ipynb`.
- Shapefiles `moth_full_points.*` and `moth_full_tracks.*` are regenerated by `R/export_shape_moth_full.R`.

## 5. Data layout and external dependencies

### Data is stored outside the repository
Most scripts reference a Dropbox folder via relative paths:

```r
"../../../Dropbox/MPI/Moths/..."
```

This resolves to the user's Dropbox from the repository root. Key subfolders referenced:

- `Data/movebank/` — processed Movebank movement objects (`.robj`).
- `Data/rdata/` — intermediate R data files.
- `Data/ALAN/` — monthly VIIRS `avg_rad` GeoTIFFs for Europe.
- `Data/wildcloud/` — WildCloud tag CSV exports.
- `Data/VR/` — virtual-reality experiment logs.
- `Data/GBIF/` and `Data/iNaturalist/` — citizen-science occurrence exports.
- `Plots/` — generated maps, animations, and figures.
- `../SigfoxTagPrep/R/` — helper functions sourced from a sibling repository.

### Shared helper repository
Several scripts source functions from a sibling directory:

```r
source("../SigfoxTagPrep/R/import_nanofox_movebank.R")
source("../SigfoxTagPrep/R/annotate_era5.R")
source("../SigfoxTagPrep/R/calculate_wind_features.R")
source("../SigfoxTagPrep/R/add_env_many_offsets.R")
source("../SigfoxTagPrep/R/extract_avg_night_env.R")
source("../SigfoxTagPrep/R/extract_sunset_env.R")
source("../SigfoxTagPrep/R/plot_variable_env_ridges.R")
```

`R/prep_wildcloud_movebank.R` expects a `wc_multicsv_to_dpl()` function from the same sibling repo.

### Google Earth Engine
`python/VIIRS_lightatnight_europe.ipynb` authenticates to Earth Engine with a hard-coded project ID. Running it requires a valid GEE account and authentication.

### Credentials / secrets
- `R/movevis_animation.R` and `R/moth_tracks_satellite_map.R` source `../../../Desktop/movebank_login.R`, which defines `mb_login` / `mb_pass` and map-service tokens.
- Do not commit this file or any token/password file.
- `.gitignore` already ignores `.Renviron`, `.httr-oauth`, and other common R credential files.

## 6. Code style and conventions

### R style observed in the codebase
- Use `library()` at the top of scripts; one script uses `pacman::p_load()`.
- Use the tidyverse pipe (`|>` in newer scripts, `%>%` in older ones).
- `snake_case` for variable and function names.
- Section headers with `# ── Section name ──` or `# ---- Section ----`.
- Prefer `message()` over `print()` for progress.
- Config variables (paths, thresholds, random seed) are grouped near the top of each script.
- Scripts are standalone; there is no shared config file.

### Output conventions
- RDS caches are written to `cache/` or to `../../../Dropbox/MPI/Moths/Data/rdata/`.
- Plots are saved to `../../../Dropbox/MPI/Moths/Plots/` or `../../../Dropbox/MPI/Moths/Plots/animations/`.
- Shapefiles are written to the repository root by `R/export_shape_moth_full.R`.

### Plotting helpers
- `save_plot_retry()` in `R/moth_ALAN_migration.R` retries `ggsave()` a few times because Dropbox file locking can cause intermittent "cannot open file" errors.

## 7. Key analysis workflows

1. **Movement import and classification** (`R/moth_move2.R`)
   - Loads Movebank-derived `.robj`.
   - Computes bearings, ground speed, displacement.
   - Uses `mclust` to classify individuals as non-movers / partial-movers / migrants.
   - Segments flight bouts from VeDBA.
   - Annotates with ERA5 weather profiles.

2. **Migration-night ALAN analysis** (`R/moth_ALAN_migration.R`)
   - Identifies nights with ≥ 50 km net displacement.
   - Interpolates tracks at 250 m and extracts VIIRS `avg_rad`.
   - Builds random-bearing null paths.
   - Fits a lognormal linear mixed-effects model (`lme4::lmer`) comparing observed vs. available ALAN exposure.
   - Also runs integrated step-selection function (iSSF) simulations.

3. **iNaturalist / GBIF phenology** (`python/dhhm_inat_pipeline.ipynb`, `R/inaturalist_mothmap.R`)
   - Fetches observations, cleans them, runs SDM-style random-forest models and phenology peak detection.

4. **Visualisation**
   - Static maps: `R/moth_tracks_satellite_map.R`.
   - Animations: `R/animate_moth_map.R`, `R/movevis_animation.R`, `R/animate_moth_raster_*.R`.
   - Occurrence animations: `R/inaturalist_mothmap.R`.

## 8. Testing instructions

- There is no test suite. When modifying a script, run the entire script end-to-end and compare outputs to the previous version (RDS files, CSVs, plots).
- Because many scripts depend on external data and sibling-repo helpers, running them outside the original environment will likely fail unless those paths and packages are recreated.

## 9. Security considerations

- **Never commit credentials.** Tokens and Movebank passwords live in files outside the repo (`../../../Desktop/movebank_login.R`, `.Renviron`, etc.).
- **Do not commit large generated files.** `.gitignore` already excludes `.RData`, `.rds`, `.csv`, `.png`, `.pdf`, shapefiles, and animation outputs.
- **Dropbox paths are relative to the repo location.** Scripts assume the repo sits three levels below the Dropbox root. Moving the repo will break most data paths.
- **Earth Engine authentication** is interactive the first time; do not attempt to automate it with stored credentials.

## 10. Licensing

- The project is licensed under Apache-2.0 (`LICENSE`).

## 11. Common gotchas

- Scripts assume a sibling repository `../SigfoxTagPrep/R/` exists.
- `moth_ALAN_migration.R` caches results in `cache/`; delete the cache files to force re-computation.
- `moth_move2.R` caches ERA5 annotation per year in `cache/`. Uncomment the `file.remove(...)` lines near the cache section to invalidate.
- Some scripts mix 2024 (TinyFox) and 2025 (WildCloud/NanoFox) tag data; year-specific columns differ.
- Several animation scripts write to `../../../Dropbox/MPI/Moths/Plots/animations/`; ensure the directory exists or the script will fail.
