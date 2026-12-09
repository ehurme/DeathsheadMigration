# Extract trial-level flight, straightness, and reorientation summaries from
# MATREX VR recordings (adapted from pvnkmrksk/daarideepa ingestion conventions).
#
# Designed for the Landscape x Stars x Milky Way VR choice experiments on
# Death's-head hawkmoths (Acherontia atropos), and extensible to other MATREX
# VR experiments.
#
# Key safeguards ported from daarideepa:
#   1. Atomic segment key: SourceFile + CurrentTrial + CurrentStep (integer-coerced).
#   2. Canonical AnimalMetadata.json (and legacy FlyMetaData.json) matching by
#      normalised VR rig label (e.g. VR1, VR2) inside each session folder, with
#      trailing-comma-tolerant JSON parsing.
#   3. Restarted-file trial concatenation per AnimalID@VR in chronological order.
#   4. Modal SceneName per segment (eliminates 1-frame stale scene transitions).
#   5. Time-weighted flight fraction respecting MATREX's 1-second input-gap clear.
#   6. Selective fread() column loading for fast ingestion of large frame logs.
#
# Outputs:
#   - cache/vr_trials_summary.rds  (one row per stimulus trial segment)
#   - cache/vr_trials_summary.csv  (optional flat export for inspection)

library(data.table)
library(tidyverse)
library(jsonlite)
library(lubridate)

# ── Config ────────────────────────────────────────────────────────────────────

# Root directories containing session folders (each with *_VR*.csv and AnimalMetadata.json).
# Milkyway data moved to Jaman/Milkyway; scan both Milkyway and Selwyn RunData and
# deduplicate exact copies automatically in discover_vr_csvs().
vr_data_candidates <- c(
  file.path(Sys.getenv("USERPROFILE"), "Nextcloud/DeathsHeadHawkMoth/2026Season/Jaman/Milkyway"),
  file.path(Sys.getenv("USERPROFILE"), "Nextcloud/DeathsHeadHawkMoth/2026Season/Jaman/Selwyn RunData"),
  "C:/Users/ehurme/Nextcloud/DeathsHeadHawkMoth/2026Season/Jaman/Milkyway",
  "C:/Users/ehurme/Nextcloud/DeathsHeadHawkMoth/2026Season/Jaman/Selwyn RunData"
)
vr_data_dir <- unique(vr_data_candidates[dir.exists(vr_data_candidates)])
if (length(vr_data_dir) == 0) vr_data_dir <- vr_data_candidates[1:2]

cache_dir   <- "cache"
output_rds  <- file.path(cache_dir, "vr_trials_summary.rds")
output_csv  <- file.path(cache_dir, "vr_trials_summary.csv")

# Stimulus phase filter (MATREX logs preStimulus / stimulus / postStimulus)
target_phase <- "stimulus"

# Burn-in windows (seconds after trial start) for post-teleportation straightness.
# Moths are teleported to origin with a random heading each trial; trimming the
# initial reorientation turn prevents motivated moths from looking less straight.
burn_in_windows_sec <- c(0, 5, 10, 15)

# Flight-stop debounce: non-flight gaps shorter than this (seconds) are treated
# as single-frame sensor flicker rather than a true flight interruption.
min_stop_duration_sec <- 0.25

# Rolling window (frames) for local tortuosity (matches daarideepa default = 15)
tortuosity_window <- 15L

# Default flight quality-control thresholds (also varied in vr_multiverse.R)
default_min_prop_flying <- 0.90
default_max_flight_stops <- 2L
default_min_duration_sec <- 20

# Light-dark cycle hours (local time) for descriptive day/night indicator
ld_night_start_hour <- 17
ld_night_end_hour   <- 6

# Explicit ConfigFile -> cue mapping table.
# Edit or extend this table to match your exact JSON config filenames.
# `config_basename` is matched against basename(ConfigFile) (case-insensitive).
# Set `is_baseline = TRUE` for the full-cue (or reference) condition used to
# estimate non-circular individual bearing-maintenance motivation.
cue_lookup_table <- tibble::tribble(
  ~config_basename,              ~condition,      ~landscape, ~stars, ~milkyway, ~is_baseline,
  "choice_LSM.json",             "L+S+M",         1L,         1L,     1L,        TRUE,
  "choice_LS_.json",             "L+S",           1L,         1L,     0L,        FALSE,
  "choice_L_M.json",             "L+M",           1L,         0L,     1L,        FALSE,
  "choice_L__.json",             "L_only",        1L,         0L,     0L,        FALSE,
  "choice__SM.json",             "S+M",           0L,         1L,     1L,        FALSE,
  "choice__S_.json",             "S_only",        0L,         1L,     0L,        FALSE,
  "choice___M.json",             "M_only",        0L,         0L,     1L,        FALSE,
  "choice____.json",             "None",          0L,         0L,     0L,        FALSE,
  "01-night-sky.json",           "NightSky_Full", 1L,         1L,     1L,        TRUE
)
# Configs not listed (e.g. choice_LSM-autotrim.json) fall back to the
# `choice_<L|_><S|_><M|_>` filename pattern in map_stimulus_cues(); altitude
# night-sky configs (01-night-sky-10m/100m/1000m, night-sky-*) stay unmapped
# (NA cues) and are excluded from the cue models.

# ── Circular & helper functions ───────────────────────────────────────────────

normalise_vr <- function(x) {
  x <- as.character(x)
  m <- stringr::str_match(x, "(?i)(?<![A-Za-z0-9])VR\\s*0*([0-9]+)(?![A-Za-z0-9])")[, 2]
  ifelse(is.na(m), NA_character_, paste0("VR", as.integer(m)))
}

clean_id_value <- function(x) {
  x <- trimws(as.character(x))
  bad <- is.na(x) | x == "" | tolower(x) %in% c("nan", "none", "null", "unknown")
  ifelse(bad, NA_character_, x)
}

# Shortest signed angular difference a - b in degrees, wrapped to (-180, 180]
ang_diff_deg <- function(a, b) {
  d <- ((a - b + 180) %% 360) - 180
  ifelse(d == -180, 180, d)
}

# Time-weighted circular mean heading (degrees in [0, 360)) and resultant R in [0, 1]
circular_summary <- function(angle_deg, weights = NULL) {
  ok <- is.finite(angle_deg)
  if (is.null(weights)) {
    w <- rep(1, length(angle_deg))
  } else {
    w <- ifelse(is.finite(weights) & weights > 0, weights, 0)
  }
  ok <- ok & (w > 0)
  if (!any(ok)) {
    return(list(mean_deg = NA_real_, R = NA_real_, total_w = 0))
  }
  rad <- angle_deg[ok] * pi / 180
  w   <- w[ok]
  tw  <- sum(w)
  s   <- sum(w * sin(rad))
  c_  <- sum(w * cos(rad))
  R   <- sqrt(s^2 + c_^2) / tw
  mean_deg <- (atan2(s, c_) * 180 / pi) %% 360
  list(mean_deg = mean_deg, R = pmin(pmax(R, 0), 1), total_w = tw)
}

# Rayleigh test p-value approximation (Zar 2010) for K trial mean headings
rayleigh_p <- function(R, n) {
  if (is.na(R) || is.na(n) || n < 3) return(NA_real_)
  z <- n * R^2
  p <- exp(-z) * (1 + (2 * z - z^2) / (4 * n) -
                    (24 * z - 132 * z^2 + 76 * z^3 - 9 * z^4) / (288 * n^2))
  pmin(pmax(p, 0), 1)
}

# Parse JSON tolerating Unity-style trailing commas (matches daarideepa::loads_tolerant)
read_json_tolerant <- function(path) {
  if (!file.exists(path)) return(NULL)
  txt <- paste(readLines(path, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  out <- tryCatch(jsonlite::fromJSON(txt, simplifyVector = FALSE), error = function(e) NULL)
  if (!is.null(out)) return(out)
  txt_clean <- gsub(",(\\s*[}\\]])", "\\1", txt, perl = TRUE)
  tryCatch(jsonlite::fromJSON(txt_clean, simplifyVector = FALSE), error = function(e) NULL)
}

# Find AnimalMetadata.json (or legacy FlyMetaData.json) inside one session folder
find_animal_metadata <- function(folder) {
  patterns <- c(
    "AnimalMetaData\\.json$", "AnimalMetadata\\.json$",
    "^animal_metadata\\.json$", "FlyMetaData\\.json$", "metadata\\.json$"
  )
  files <- list.files(folder, full.names = TRUE)
  for (pat in patterns) {
    hits <- sort(files[grepl(pat, basename(files), ignore.case = TRUE)])
    if (length(hits) > 0) return(hits[1])
  }
  NA_character_
}

# Extract animal metadata record for a specific VR rig
lookup_animal_meta <- function(meta, vr_label) {
  empty <- list(
    animal_id = NA_character_, species = NA_character_, sex = NA_character_,
    age_days = NA_real_, starved_hours = NA_real_,
    experiment_name = NA_character_, experimenter = NA_character_,
    animal_comments = NA_character_
  )
  if (is.null(meta) || !is.list(meta)) return(empty)

  empty$experiment_name <- clean_id_value(meta$ExperimentName %||% NA_character_)
  empty$experimenter    <- clean_id_value(meta$ExperimenterName %||% NA_character_)

  if (is.na(vr_label)) return(empty)

  # Canonical key precedence matching daarideepa: Animals > Flies > FlyMetaData
  animal_list <- NULL
  for (k in c("Animals", "animals", "Flies", "flies", "FlyMetaData", "fly_metadata")) {
    if (!is.null(meta[[k]]) && is.list(meta[[k]])) {
      animal_list <- meta[[k]]
      break
    }
  }
  if (is.null(animal_list) || length(animal_list) == 0) return(empty)

  for (rec in animal_list) {
    if (!is.list(rec)) next
    rec_vr <- normalise_vr(rec$VR %||% NA_character_)
    if (!is.na(rec_vr) && rec_vr == vr_label) {
      aid <- clean_id_value(rec$AnimalID %||% rec$FlyID %||% NA_character_)
      return(list(
        animal_id       = aid,
        species         = clean_id_value(rec$SpeciesName %||% NA_character_),
        sex             = clean_id_value(rec$Sex %||% NA_character_),
        age_days        = suppressWarnings(as.numeric(rec$AgeDays %||% NA_real_)),
        starved_hours   = suppressWarnings(as.numeric(rec$StarvedSinceHours %||% NA_real_)),
        experiment_name = empty$experiment_name,
        experimenter    = empty$experimenter,
        animal_comments = clean_id_value(rec$Comments %||% NA_character_)
      ))
    }
  }
  empty
}

# Optional fallback mapping CurrentStep -> ConfigFile from *_sequenceConfig.json
read_sequence_config_map <- function(folder, csv_basename) {
  parts <- strsplit(csv_basename, "_", fixed = TRUE)[[1]]
  prefixes <- unique(c(
    if (length(parts) >= 2) paste(parts[1:2], collapse = "_"),
    if (length(parts) >= 3) paste(parts[1:3], collapse = "_"),
    parts[1]
  ))
  seq_path <- NA_character_
  for (p in prefixes) {
    cand <- file.path(folder, paste0(p, "_ControlScene_sequenceConfig.json"))
    if (file.exists(cand)) { seq_path <- cand; break }
  }
  if (is.na(seq_path)) return(character(0))
  dat <- read_json_tolerant(seq_path)
  if (is.null(dat) || is.null(dat$sequences)) return(character(0))
  res <- character(0)
  for (i in seq_along(dat$sequences)) {
    seq_item <- dat$sequences[[i]]
    cfg <- seq_item$parameters$configFile %||% NULL
    if (!is.null(cfg)) res[as.character(i - 1L)] <- as.character(cfg)
  }
  res
}

# Parse boolean/numeric/character flightDetected column robustly
parse_flight_detected <- function(x, variance = NULL, threshold = NULL) {
  if (!is.null(x)) {
    if (is.logical(x)) {
      return(x)
    }
    s <- tolower(trimws(as.character(x)))
    out <- rep(NA, length(s))
    out[s %in% c("true", "t", "1", "1.0")]  <- TRUE
    out[s %in% c("false", "f", "0", "0.0")] <- FALSE
    if (any(!is.na(out))) return(out)
  }
  # Fallback to variance > threshold (matches daarideepa::_prepare_flight)
  if (!is.null(variance)) {
    v <- suppressWarnings(as.numeric(variance))
    th <- if (!is.null(threshold)) suppressWarnings(as.numeric(threshold)) else rep(0.01, length(v))
    th[!is.finite(th) | th < 0] <- 0.01
    out <- rep(NA, length(v))
    ok <- is.finite(v) & v >= 0
    out[ok] <- v[ok] > th[ok]
    return(out)
  }
  rep(NA, max(length(x), length(variance), 0L))
}

# Parse boolean-like columns (e.g. trackerAppliedThisFrame, flightCheckEnabled)
parse_logical_col <- function(x) {
  if (is.null(x)) return(NULL)
  if (is.logical(x)) return(x)
  s <- tolower(trimws(as.character(x)))
  out <- rep(NA, length(s))
  out[s %in% c("true", "t", "1", "1.0")]  <- TRUE
  out[s %in% c("false", "f", "0", "0.0")] <- FALSE
  out
}

# Debounced flight-bout & interruption counter.
# Ignores brief non-flight drops shorter than `min_stop_sec` (sensor flicker).
count_flight_bouts <- function(is_flying, dt_sec, min_stop_sec = 0.25) {
  ok <- !is.na(is_flying) & is.finite(dt_sec) & dt_sec >= 0
  if (!any(ok)) {
    return(list(n_bouts = NA_integer_, n_stops = NA_integer_, max_stop_sec = NA_real_))
  }
  fl <- is_flying[ok]
  dt <- dt_sec[ok]
  r  <- rle(fl)
  idx_end   <- cumsum(r$lengths)
  idx_start <- idx_end - r$lengths + 1L
  run_dur   <- vapply(seq_along(r$values), function(i) sum(dt[idx_start[i]:idx_end[i]]), numeric(1))

  # Smooth out brief FALSE gaps sandwiched between TRUE bouts
  vals <- r$values
  if (length(vals) >= 3L) {
    for (i in 2:(length(vals) - 1L)) {
      if (!vals[i] && vals[i - 1L] && vals[i + 1L] && run_dur[i] < min_stop_sec) {
        vals[i] <- TRUE
      }
    }
    # Re-merge consecutive identical runs
    keep <- c(TRUE, vals[-1L] != vals[-length(vals)])
    merged_vals <- vals[keep]
    grp <- cumsum(keep)
    merged_dur <- tapply(run_dur, grp, sum)
  } else {
    merged_vals <- vals
    merged_dur  <- run_dur
  }

  n_bouts <- sum(merged_vals)
  # Stops = transitions from flying (TRUE) -> not flying (FALSE)
  n_stops <- if (length(merged_vals) >= 2L) {
    sum(merged_vals[-length(merged_vals)] & !merged_vals[-1L])
  } else {
    0L
  }
  non_fly_durs <- as.numeric(merged_dur[!merged_vals])
  max_stop <- if (length(non_fly_durs) > 0) max(non_fly_durs) else 0

  list(
    n_bouts      = as.integer(n_bouts),
    n_stops      = as.integer(n_stops),
    max_stop_sec = max_stop
  )
}

# Local rolling tortuosity (path / chord over `w` frames; 1 = perfectly straight)
median_local_tortuosity <- function(x, z, w = 15L) {
  n <- length(x)
  if (n < w) return(NA_real_)
  dx <- diff(x)
  dz <- diff(z)
  step <- sqrt(dx^2 + dz^2)
  cs <- c(0, cumsum(step))
  path_len <- cs[w:n] - cs[1:(n - w + 1L)]
  chord <- sqrt((x[w:n] - x[1:(n - w + 1L)])^2 + (z[w:n] - z[1:(n - w + 1L)])^2)
  ratio <- path_len / chord
  ratio[!is.finite(ratio) | chord <= 0] <- NA_real_
  ratio <- pmax(ratio, 1.0)
  if (all(is.na(ratio))) return(NA_real_)
  stats::median(ratio, na.rm = TRUE)
}

# Map ConfigFile -> (condition, landscape, stars, milkyway, is_baseline)
map_stimulus_cues <- function(config_file, lookup = cue_lookup_table) {
  bn <- tolower(basename(as.character(config_file)))
  lk <- lookup |>
    mutate(key = tolower(basename(config_basename)))

  mapped <- tibble(config_file = as.character(config_file), key = bn) |>
    left_join(lk |> select(key, condition, landscape, stars, milkyway, is_baseline), by = "key")

  # Heuristic fallback for unmapped configs following `choice_<L><S><M>_*` or keywords
  unmapped_idx <- which(is.na(mapped$condition))
  if (length(unmapped_idx) > 0) {
    for (i in unmapped_idx) {
      k <- mapped$key[i]
      # Pattern like choice_lsm_..., choice__sm_..., choice_____...
      # Terminator may be "_", ".", "-" (e.g. choice_lsm.json, choice_lsm-autotrim.json)
      m <- stringr::str_match(k, "choice_([l_])([s_])([m_])(?:[_.-]|$)")
      if (!is.na(m[1, 1])) {
        L <- as.integer(m[1, 2] == "l")
        S <- as.integer(m[1, 3] == "s")
        M <- as.integer(m[1, 4] == "m")
        lbl <- paste(c(if (L == 1L) "L", if (S == 1L) "S", if (M == 1L) "M"), collapse = "+")
        if (lbl == "") lbl <- "None"
        mapped$condition[i]   <- lbl
        mapped$landscape[i]   <- L
        mapped$stars[i]       <- S
        mapped$milkyway[i]    <- M
        mapped$is_baseline[i] <- (L == 1L && S == 1L && M == 1L)
      } else {
        # Keep raw filename stem as condition; flag binary cues as NA so user notices
        mapped$condition[i]   <- tools::file_path_sans_ext(basename(mapped$config_file[i]))
        mapped$is_baseline[i] <- FALSE
      }
    }
  }
  mapped |> select(-key)
}

# ── 1. Discover & deduplicate trajectory CSV files ────────────────────────────

discover_vr_csvs <- function(root_dir) {
  existing <- root_dir[dir.exists(root_dir)]
  if (length(existing) == 0) {
    stop("VR data directory does not exist: ", paste(root_dir, collapse = ", "))
  }
  all_files <- sort(unique(unlist(lapply(existing, function(rd) {
    list.files(
      rd,
      pattern = "\\.csv(\\.gz)?$",
      recursive = TRUE,
      full.names = TRUE,
      ignore.case = TRUE
    )
  }))))
  if (length(all_files) == 0) {
    stop("No .csv or .csv.gz files found under: ", root_dir)
  }

  required_cols <- c("Current Time", "CurrentTrial", "CurrentStep",
                     "GameObjectPosX", "GameObjectPosZ")

  # Inspect header row only to skip non-trajectory CSVs
  valid <- vapply(all_files, function(f) {
    hdr <- tryCatch(
      names(data.table::fread(f, nrows = 0, showProgress = FALSE)),
      error = function(e) character(0)
    )
    all(required_cols %in% hdr)
  }, logical(1))

  kept <- all_files[valid]
  if (length(kept) == 0) {
    stop("Found ", length(all_files), " CSV(s), but none contained required MATREX trajectory columns.")
  }

  # Drop exact duplicate copies (same basename + byte size), preferring metadata-rich folders
  info <- file.info(kept)
  dup_key <- paste(basename(kept), info$size, sep = "::")
  if (anyDuplicated(dup_key)) {
    meta_score <- vapply(dirname(kept), function(d) {
      sum(grepl("\\.json$", list.files(d), ignore.case = TRUE))
    }, integer(1))
    ord <- order(dup_key, -meta_score, kept)
    kept <- kept[ord][!duplicated(dup_key[ord])]
  }

  message("Discovered ", length(kept), " compatible MATREX VR CSV file(s) ",
          "(skipped ", sum(!valid), " non-trajectory CSVs)")
  sort(kept)
}

# ── 2. Extract trial summaries from a single CSV file ─────────────────────────

extract_one_vr_csv <- function(filepath,
                               phase_filter = target_phase,
                               burn_in_sec = burn_in_windows_sec,
                               min_stop_sec = min_stop_duration_sec,
                               tort_w = tortuosity_window) {
  # Only load columns required for trajectory, flight QC, phase, and metadata
  wanted_cols <- c(
    "Current Time", "monotonicTime", "VR",
    "SceneName", "CurrentSequenceScene", "Scene", "CurrentScene", "SequenceScene",
    "ConfigFile", "CurrentTrial", "CurrentStep", "loopIndex", "cumulativeStep",
    "presentationId", "experimentPhase",
    "GameObjectPosX", "GameObjectPosY", "GameObjectPosZ", "GameObjectRotY",
    "skyboxId", "skyboxSampleUtc",
    "flightDetected", "flightVarianceRadiansSquared",
    "flightThresholdRadiansSquared", "flightCheckEnabled",
    "autoTrimState", "trackerAppliedThisFrame",
    "AnimalID", "AnimalId", "FlyID", "FlyId", "Sex", "SpeciesName"
  )

  hdr <- names(data.table::fread(filepath, nrows = 0, showProgress = FALSE))
  sel <- intersect(wanted_cols, hdr)

  dt <- data.table::fread(
    filepath,
    select = sel,
    showProgress = FALSE,
    fill = TRUE,
    na.strings = c("", "NA", "NaN", "null", "NULL")
  )
  if (nrow(dt) == 0) return(NULL)

  # Coerce required numeric columns
  for (col in c("CurrentTrial", "CurrentStep", "GameObjectPosX", "GameObjectPosZ")) {
    data.table::set(dt, j = col, value = suppressWarnings(as.numeric(dt[[col]])))
  }
  if ("GameObjectPosY" %in% names(dt)) {
    data.table::set(dt, j = "GameObjectPosY", value = suppressWarnings(as.numeric(dt[["GameObjectPosY"]])))
  }
  if ("GameObjectRotY" %in% names(dt)) {
    data.table::set(dt, j = "GameObjectRotY", value = suppressWarnings(as.numeric(dt[["GameObjectRotY"]])))
  }
  if ("monotonicTime" %in% names(dt)) {
    data.table::set(dt, j = "monotonicTime", value = suppressWarnings(as.numeric(dt[["monotonicTime"]])))
  }

  # Parse wall-clock timestamp (handles ISO with/without Z or sub-second decimals)
  raw_time <- as.character(dt[["Current Time"]])
  parsed_time <- suppressWarnings(lubridate::ymd_hms(raw_time, quiet = TRUE))
  if (all(is.na(parsed_time))) {
    parsed_time <- suppressWarnings(as.POSIXct(raw_time, tz = "UTC"))
  }
  dt[, wall_time := parsed_time]

  dt <- dt[!is.na(wall_time) & is.finite(CurrentTrial) & is.finite(CurrentStep) &
             is.finite(GameObjectPosX) & is.finite(GameObjectPosZ)]
  if (nrow(dt) == 0) return(NULL)

  csv_dir  <- dirname(filepath)
  csv_base <- basename(filepath)

  # Resolve ConfigFile (with sequenceConfig.json fallback)
  if (!"ConfigFile" %in% names(dt) || all(is.na(dt$ConfigFile))) {
    seq_map <- read_sequence_config_map(csv_dir, csv_base)
    if (length(seq_map) > 0) {
      dt[, ConfigFile := seq_map[as.character(as.integer(CurrentStep))]]
      dt[is.na(ConfigFile), ConfigFile := "unknown"]
    } else {
      dt[, ConfigFile := "unknown"]
    }
  } else {
    dt[, ConfigFile := as.character(ConfigFile)]
    dt[is.na(ConfigFile) | ConfigFile == "", ConfigFile := "unknown"]
  }

  # Resolve best row-level scene (SceneName > CurrentSequenceScene > Scene > ...)
  scene_cols <- intersect(
    c("SceneName", "CurrentSequenceScene", "Scene", "CurrentScene", "SequenceScene"),
    names(dt)
  )
  scene_vec <- rep(NA_character_, nrow(dt))
  for (sc in scene_cols) {
    cand <- clean_id_value(dt[[sc]])
    fill_idx <- is.na(scene_vec) & !is.na(cand)
    scene_vec[fill_idx] <- cand[fill_idx]
  }
  scene_vec[is.na(scene_vec)] <- "unknown"
  dt[, scene_name := scene_vec]

  # Resolve VR rig label and AnimalMetadata.json
  vr_from_name <- normalise_vr(csv_base)
  vr_from_col  <- if ("VR" %in% names(dt)) {
    vals <- stats::na.omit(normalise_vr(unique(dt$VR)))
    if (length(vals) > 0) vals[1] else NA_character_
  } else NA_character_
  vr_label <- if (!is.na(vr_from_name)) vr_from_name else vr_from_col

  meta_path <- find_animal_metadata(csv_dir)
  meta_json <- if (!is.na(meta_path)) read_json_tolerant(meta_path) else NULL
  meta_info <- lookup_animal_meta(meta_json, vr_label)

  # Animal ID precedence: AnimalMetadata.json > CSV AnimalID/FlyID > session:VR fallback
  csv_aid <- NA_character_
  for (col in c("AnimalID", "AnimalId", "FlyID", "FlyId")) {
    if (col %in% names(dt)) {
      vals <- stats::na.omit(clean_id_value(unique(dt[[col]])))
      if (length(vals) > 0) { csv_aid <- vals[1]; break }
    }
  }
  session_lbl <- stringr::str_extract(csv_base, "^\\d{8}_\\d{6}")
  if (is.na(session_lbl)) session_lbl <- tools::file_path_sans_ext(csv_base)
  fallback_aid <- if (!is.na(vr_label)) paste0(session_lbl, ":", vr_label) else session_lbl

  animal_id <- meta_info$animal_id %||% NA_character_
  if (is.na(animal_id)) animal_id <- csv_aid
  if (is.na(animal_id)) animal_id <- fallback_aid

  # Atomic segment ID (folder + filename + integer-coerced trial and step)
  dt[, `:=`(
    trial_int = as.integer(round(CurrentTrial)),
    step_int  = as.integer(round(CurrentStep))
  )]
  dt[, seg_id := paste0(basename(csv_dir), "/", csv_base, "_T", trial_int, "_S", step_int)]

  # Sort chronologically within each segment
  if ("monotonicTime" %in% names(dt) && !all(is.na(dt$monotonicTime))) {
    data.table::setorder(dt, trial_int, step_int, wall_time, monotonicTime)
  } else {
    data.table::setorder(dt, trial_int, step_int, wall_time)
  }

  # Modal scene per segment (removes 1-frame stale Unity transition labels)
  modal_scene <- dt[, .N, by = .(seg_id, scene_name)][
    order(seg_id, -N), .SD[1], by = seg_id
  ][, .(seg_id, modal_scene = scene_name)]
  dt <- modal_scene[dt, on = "seg_id"]
  dt[, scene_name := modal_scene][, modal_scene := NULL]

  # Filter to target experiment phase (e.g. "stimulus") if column is populated
  if (!is.null(phase_filter) && "experimentPhase" %in% names(dt)) {
    non_na_phase <- dt[!is.na(experimentPhase) & experimentPhase != ""]
    if (nrow(non_na_phase) > 0 && any(tolower(non_na_phase$experimentPhase) == tolower(phase_filter))) {
      dt <- dt[tolower(experimentPhase) == tolower(phase_filter)]
    }
  }
  if (nrow(dt) == 0) return(NULL)

  # Parse flight status & closed-loop status
  dt[, is_flying := parse_flight_detected(
    if ("flightDetected" %in% names(dt)) flightDetected else NULL,
    if ("flightVarianceRadiansSquared" %in% names(dt)) flightVarianceRadiansSquared else NULL,
    if ("flightThresholdRadiansSquared" %in% names(dt)) flightThresholdRadiansSquared else NULL
  )]
  if ("trackerAppliedThisFrame" %in% names(dt)) {
    dt[, closed_loop := parse_logical_col(trackerAppliedThisFrame)]
  } else if ("autoTrimState" %in% names(dt)) {
    dt[, closed_loop := !grepl("PAUSED|OPEN LOOP", as.character(autoTrimState), ignore.case = TRUE)]
  } else {
    dt[, closed_loop := NA]
  }

  # Summarise each contiguous segment
  seg_summaries <- dt[, {
    n_frames <- .N
    if (n_frames < 5L) {
      NULL
    } else {
      # Prefer monotonicTime for intra-segment dt; fall back to wall_time
      t_wall <- as.numeric(wall_time)
      if ("monotonicTime" %in% names(.SD) && all(is.finite(monotonicTime))) {
        t_rel <- monotonicTime - monotonicTime[1L]
      } else {
        t_rel <- t_wall - t_wall[1L]
      }
      duration_sec <- max(t_rel) - min(t_rel)

      # Forward interval dt_step (for state/orientation at frame i) and backward
      # interval dt_back (for displacement/movement from frame i-1 -> i),
      # respecting MATREX's 1-second detector gap clear rule.
      raw_dt  <- diff(t_rel)
      raw_dt[!is.finite(raw_dt) | raw_dt <= 0 | raw_dt > 1.0] <- 0
      dt_step <- c(raw_dt, 0)
      dt_back <- c(0, raw_dt)

      # Flight QC metrics (time-weighted)
      obs_time <- sum(dt_step[!is.na(is_flying)])
      fly_time <- sum(dt_step[!is.na(is_flying) & is_flying])
      prop_flying <- if (obs_time > 0 && duration_sec > 0) fly_time / duration_sec else NA_real_
      prop_flying_obs <- if (obs_time > 0) fly_time / obs_time else NA_real_

      bouts <- count_flight_bouts(is_flying, dt_step, min_stop_sec = min_stop_sec)

      prop_closed_loop <- if (any(!is.na(closed_loop)) && sum(dt_step) > 0) {
        sum(dt_step[!is.na(closed_loop) & closed_loop]) / sum(dt_step)
      } else NA_real_

      # Kinematics & heading
      x <- GameObjectPosX
      z <- GameObjectPosZ
      alt_mean <- if ("GameObjectPosY" %in% names(.SD)) mean(GameObjectPosY, na.rm = TRUE) else NA_real_

      has_rot <- "GameObjectRotY" %in% names(.SD) && any(is.finite(GameObjectRotY))
      rot_deg <- if (has_rot) GameObjectRotY %% 360 else rep(NA_real_, n_frames)

      dx <- c(NA_real_, diff(x))
      dz <- c(NA_real_, diff(z))
      step_len <- sqrt(dx^2 + dz^2)
      mov_deg <- (atan2(dx, dz) * 180 / pi) %% 360
      mov_deg[is.na(step_len) | step_len <= 1e-6] <- NA_real_

      # Starting heading right after teleportation/reset (first finite frame)
      start_heading_deg <- if (has_rot) {
        rot_deg[which(is.finite(rot_deg))[1L]]
      } else {
        idx_m <- which(is.finite(mov_deg))
        if (length(idx_m) > 0) mov_deg[idx_m[1L]] else NA_real_
      }

      # Compute straightness & circular mean for each burn-in window
      win_list <- list()
      for (b in burn_in_sec) {
        tag <- paste0("b", as.integer(b))
        idx <- which(t_rel >= b)
        if (length(idx) < 5L) {
          win_list[[paste0("R_rot_", tag)]]   <- NA_real_
          win_list[[paste0("R_mov_", tag)]]   <- NA_real_
          win_list[[paste0("S_path_", tag)]]  <- NA_real_
          win_list[[paste0("mean_hdg_", tag)]] <- NA_real_
          win_list[[paste0("disp_m_", tag)]]  <- NA_real_
          win_list[[paste0("path_m_", tag)]]  <- NA_real_
        } else {
          xw <- x[idx]; zw <- z[idx]; dtw <- dt_step[idx]; dtbw <- dt_back[idx]
          # Restrict step lengths to inside the window
          dxw <- diff(xw); dzw <- diff(zw)
          path_m <- sum(sqrt(dxw^2 + dzw^2), na.rm = TRUE)
          disp_m <- sqrt((xw[length(xw)] - xw[1L])^2 + (zw[length(zw)] - zw[1L])^2)
          S_path <- if (is.finite(path_m) && path_m > 1e-6) pmin(disp_m / path_m, 1.0) else NA_real_

          cs_rot <- circular_summary(rot_deg[idx], weights = dtw)
          cs_mov <- circular_summary(mov_deg[idx], weights = dtbw)

          win_list[[paste0("R_rot_", tag)]]    <- cs_rot$R
          win_list[[paste0("R_mov_", tag)]]    <- cs_mov$R
          win_list[[paste0("S_path_", tag)]]   <- S_path
          win_list[[paste0("mean_hdg_", tag)]] <- if (is.finite(cs_rot$mean_deg)) cs_rot$mean_deg else cs_mov$mean_deg
          win_list[[paste0("disp_m_", tag)]]   <- disp_m
          win_list[[paste0("path_m_", tag)]]   <- path_m
        }
      }

      # Primary full-trial metrics + local tortuosity
      med_tort <- median_local_tortuosity(x, z, w = tort_w)
      valid_spd <- dt_back > 0 & is.finite(step_len)
      med_speed <- if (any(valid_spd)) {
        stats::median(step_len[valid_spd] / dt_back[valid_spd], na.rm = TRUE)
      } else NA_real_

      mid_time <- wall_time[1L] + (wall_time[n_frames] - wall_time[1L]) / 2

      c(
        list(
          source_folder     = basename(csv_dir),
          source_file       = csv_base,
          session_label     = session_lbl,
          vr                = ifelse(is.na(vr_label), "unknown", vr_label),
          animal_id         = animal_id,
          animal_vr_key     = paste0(animal_id, "@", ifelse(is.na(vr_label), "unknown", vr_label)),
          species           = meta_info$species %||% NA_character_,
          sex               = meta_info$sex %||% NA_character_,
          age_days          = meta_info$age_days %||% NA_real_,
          starved_hours     = meta_info$starved_hours %||% NA_real_,
          experiment_name   = meta_info$experiment_name %||% NA_character_,
          experimenter      = meta_info$experimenter %||% NA_character_,
          scene_name        = scene_name[1L],
          config_file       = ConfigFile[1L],
          orig_trial        = trial_int[1L],
          current_step      = step_int[1L],
          presentation_id   = if ("presentationId" %in% names(.SD)) as.character(presentationId[1L]) else NA_character_,
          skybox_id         = if ("skyboxId" %in% names(.SD)) as.character(skyboxId[1L]) else NA_character_,
          start_time        = wall_time[1L],
          mid_time          = mid_time,
          end_time          = wall_time[n_frames],
          n_frames          = n_frames,
          duration_sec      = duration_sec,
          mean_altitude_m   = alt_mean,
          median_speed_mps  = med_speed,
          median_tortuosity = med_tort,
          prop_flying       = prop_flying,
          prop_flying_obs   = prop_flying_obs,
          n_flight_bouts    = bouts$n_bouts,
          n_flight_stops    = bouts$n_stops,
          max_stop_sec      = bouts$max_stop_sec,
          prop_closed_loop  = prop_closed_loop,
          start_heading_deg = start_heading_deg
        ),
        win_list
      )
    }
  }, by = seg_id]

  tibble::as_tibble(seg_summaries)
}

# ── 3. Concatenate restarted files, order trials, & compute reorientation ─────

build_vr_trial_dataset <- function(root_dir = vr_data_dir,
                                   cue_lookup = cue_lookup_table,
                                   primary_burn_in = 5L) {
  csv_files <- discover_vr_csvs(root_dir)

  parts <- vector("list", length(csv_files))
  for (i in seq_along(csv_files)) {
    message(sprintf("[%d/%d] Extracting %s", i, length(csv_files), basename(csv_files[i])))
    parts[[i]] <- tryCatch(
      extract_one_vr_csv(csv_files[i]),
      error = function(e) {
        warning("Failed to parse ", csv_files[i], ": ", conditionMessage(e))
        NULL
      }
    )
  }

  trials <- bind_rows(parts)
  if (nrow(trials) == 0) {
    stop("No valid stimulus trials extracted from ", root_dir)
  }

  # Concatenate restarted CSVs per animal_vr_key (daarideepa::concatenate_restarted_trials)
  file_ranges <- trials |>
    group_by(animal_vr_key, source_folder, source_file) |>
    summarise(
      file_start = min(start_time, na.rm = TRUE),
      trial_min  = min(orig_trial, na.rm = TRUE),
      trial_max  = max(orig_trial, na.rm = TRUE),
      .groups    = "drop"
    ) |>
    arrange(animal_vr_key, file_start, source_folder, source_file) |>
    group_by(animal_vr_key) |>
    mutate(
      trial_offset = {
        off <- numeric(n())
        running_max <- NA_real_
        for (j in seq_len(n())) {
          if (!is.na(running_max) && trial_min[j] <= running_max) {
            off[j] <- running_max - trial_min[j] + 1
          }
          adj_hi <- trial_max[j] + off[j]
          running_max <- if (is.na(running_max)) adj_hi else max(running_max, adj_hi)
        }
        off
      }
    ) |>
    ungroup()

  trials <- trials |>
    left_join(file_ranges |> select(animal_vr_key, source_folder, source_file, trial_offset),
              by = c("animal_vr_key", "source_folder", "source_file")) |>
    mutate(
      current_trial = as.integer(orig_trial + trial_offset),
      experiment_date = as.Date(start_time),
      session_id = paste(animal_id, source_folder, vr, sep = "__")
    ) |>
    arrange(animal_id, start_time, current_trial, current_step)

  # Map stimulus cues (landscape, stars, milkyway, condition, is_baseline)
  cue_cols <- map_stimulus_cues(trials$config_file, lookup = cue_lookup)
  trials <- bind_cols(trials, cue_cols |> select(-config_file))

  unmapped_cfgs <- trials |>
    filter(is.na(landscape) | is.na(stars) | is.na(milkyway)) |>
    distinct(config_file) |>
    pull(config_file)
  if (length(unmapped_cfgs) > 0) {
    warning(
      "Some ConfigFile values are not mapped to (landscape, stars, milkyway):\n  - ",
      paste(unmapped_cfgs, collapse = "\n  - "),
      "\nAdd them to `cue_lookup_table` in R/vr_extract_trials.R."
    )
  }

  # Chronological trial ordering, elapsed session time, and circadian time-of-day
  # (with Mundlak between-session vs within-session decomposition)
  trials <- trials |>
    group_by(animal_id) |>
    mutate(
      trial_order = row_number(),
      n_trials_animal = n()
    ) |>
    ungroup() |>
    group_by(session_id) |>
    mutate(
      session_trial_order = row_number(),
      session_start_time  = min(start_time, na.rm = TRUE),
      elapsed_min         = as.numeric(difftime(mid_time, session_start_time, units = "mins")),
      session_start_hour  = lubridate::hour(session_start_time) +
                            lubridate::minute(session_start_time) / 60 +
                            lubridate::second(session_start_time) / 3600
    ) |>
    ungroup() |>
    mutate(
      hour_of_day = lubridate::hour(mid_time) +
                    lubridate::minute(mid_time) / 60 +
                    lubridate::second(mid_time) / 3600,
      # Circular Fourier harmonics (24 h period) for trial-level time of day
      tod_rad  = 2 * pi * hour_of_day / 24,
      tod_sin1 = sin(tod_rad),
      tod_cos1 = cos(tod_rad),
      tod_sin2 = sin(2 * tod_rad),
      tod_cos2 = cos(2 * tod_rad),
      # Between-session time-of-day harmonics (Mundlak decomposition)
      sess_tod_rad  = 2 * pi * session_start_hour / 24,
      sess_tod_sin1 = sin(sess_tod_rad),
      sess_tod_cos1 = cos(sess_tod_rad),
      is_subjective_night = (hour_of_day >= ld_night_start_hour | hour_of_day < ld_night_end_hour)
    )

  # Default QC flag (strict 90% flying + limited stop-start interruptions)
  trials <- trials |>
    mutate(
      pass_qc_default = !is.na(prop_flying) &
        prop_flying >= default_min_prop_flying &
        !is.na(n_flight_stops) &
        n_flight_stops <= default_max_flight_stops &
        duration_sec >= default_min_duration_sec
    )

  # ── Bearing maintenance & reorientation metrics ─────────────────────────────
  # Uses steady-state heading from primary burn-in window (default 5 s) so the
  # initial post-teleportation turn is separated from the settled bearing.
  hdg_col <- paste0("mean_hdg_b", primary_burn_in)
  R_col   <- paste0("R_rot_b", primary_burn_in)
  if (!hdg_col %in% names(trials)) {
    hdg_col <- "mean_hdg_b0"
    R_col   <- "R_rot_b0"
  }

  trials <- trials |>
    mutate(
      settled_heading_deg = .data[[hdg_col]],
      R_primary           = .data[[R_col]]
    ) |>
    group_by(session_id) |>
    arrange(session_trial_order, .by_group = TRUE) |>
    mutate(
      prev_heading_deg      = dplyr::lag(settled_heading_deg),
      prev_pass_qc          = dplyr::lag(pass_qc_default),
      prev_R_primary        = dplyr::lag(R_primary),
      prev_condition        = dplyr::lag(condition),
      # Random reset offset: how far the new random start heading was from prior bearing
      reset_offset_deg      = ang_diff_deg(start_heading_deg, prev_heading_deg),
      abs_reset_offset_deg  = abs(reset_offset_deg),
      # Bearing return error: how close the settled heading returned to prior bearing
      bearing_diff_prev_deg = ang_diff_deg(settled_heading_deg, prev_heading_deg),
      abs_bearing_diff_deg  = abs(bearing_diff_prev_deg),
      # Cosine bearing return in [-1, 1]: +1 = returned to exact prior bearing, 0 = random
      cos_bearing_return    = cos(bearing_diff_prev_deg * pi / 180),
      # Active reorientation gain: > 0 means moth turned AWAY from random start toward prior bearing
      reorientation_gain    = cos(bearing_diff_prev_deg * pi / 180) - cos(reset_offset_deg * pi / 180),
      # How far the moth turned away from its random starting heading
      turn_from_start_deg   = abs(ang_diff_deg(settled_heading_deg, start_heading_deg))
    ) |>
    ungroup()

  # Individual-level bearing consistency (migratory motivation proxy).
  # IMPORTANT: `indiv_R_baseline` uses ONLY baseline/full-cue QC-passing trials
  # to avoid circularity when testing cue manipulations. `indiv_R_all` is also
  # computed for descriptive reporting and sensitivity checks.
  indiv_all <- trials |>
    filter(pass_qc_default, is.finite(settled_heading_deg)) |>
    group_by(animal_id) |>
    summarise(
      n_qc_trials_animal = n(),
      indiv_R_all        = circular_summary(settled_heading_deg)$R,
      indiv_mean_hdg_all = circular_summary(settled_heading_deg)$mean_deg,
      indiv_rayleigh_p   = rayleigh_p(indiv_R_all, n_qc_trials_animal),
      indiv_mean_cos_ret = {
        vals <- cos_bearing_return[!is.na(prev_pass_qc) & prev_pass_qc & !is.na(abs_reset_offset_deg) & abs_reset_offset_deg >= 30]
        if (any(is.finite(vals))) mean(vals, na.rm = TRUE) else NA_real_
      },
      .groups            = "drop"
    )

  indiv_base <- trials |>
    filter(pass_qc_default, is_baseline, is.finite(settled_heading_deg)) |>
    group_by(animal_id) |>
    summarise(
      n_base_qc_trials   = n(),
      indiv_R_baseline   = if (n() >= 2L) circular_summary(settled_heading_deg)$R else NA_real_,
      indiv_cos_ret_base = {
        vals <- cos_bearing_return[!is.na(prev_pass_qc) & prev_pass_qc & !is.na(abs_reset_offset_deg) & abs_reset_offset_deg >= 30]
        if (any(is.finite(vals))) mean(vals, na.rm = TRUE) else NA_real_
      },
      .groups            = "drop"
    )

  trials <- trials |>
    left_join(indiv_all, by = "animal_id") |>
    left_join(indiv_base, by = "animal_id") |>
    mutate(
      # Clean scaled covariates for modeling
      trial_order_z = as.numeric(scale(trial_order)),
      elapsed_min_z = as.numeric(scale(elapsed_min))
    )

  trials
}

# ── 4. Run extraction when sourced/executed directly ──────────────────────────

# (sys.nframe() == 0 is FALSE under RStudio's Source button, so use a flag that
# other scripts set when they only want the functions.)
if (!isTRUE(get0("vr_sourcing_helpers", envir = globalenv()))) {
  dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  trials_df <- build_vr_trial_dataset(vr_data_dir)

  saveRDS(trials_df, output_rds)
  readr::write_csv(trials_df, output_csv)

  message("Saved ", nrow(trials_df), " trials from ",
          n_distinct(trials_df$animal_id), " animals (",
          sum(trials_df$pass_qc_default, na.rm = TRUE), " pass default flight QC)")
  message("Output RDS: ", output_rds)
}
