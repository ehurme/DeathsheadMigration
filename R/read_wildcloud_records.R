# =============================================================================
# read_wildcloud_records.R
#
# Parse a WildCloud "records" CSV export (semicolon-separated, one row per
# Sigfox message) into a common format, whatever the tag firmware.
#
# Firmwares differ only in their sensor columns, and every sensor column
# names its own offset and unit, e.g.
#   30dayFSP: "VeDBA sum 144 min ago (m/s²)", "Pressure 36 min ago (mbar)"
#   10day:    "VeDBA sum 48 min ago (m/s^2)", "Average temperature 12 min ago (°C)"
# so these are parsed from the header instead of a per-firmware lookup table,
# and a new firmware only needs an entry in wc_sensor_vars if it adds a
# variable. Unrecognised columns are kept (snake_case) with a message.
#
# Returns list(messages, sensors):
#   messages  one row per message: tag_id, timestamp, lat, lon, radius_m, link
#             metadata and single-value sensors (3-h min/max temperature, 10day
#             min-temperature class, current pressure). Columns a firmware
#             doesn't have are simply absent, so bind_rows() gives the union.
#   sensors   long table, one row per sub-sample: tag_id, msg_time,
#             sample_time (= msg_time - min_ago), variable, value, unit,
#             window_min (spacing between sub-samples)
# =============================================================================

library(dplyr)
library(tidyr)
library(stringr)
library(janitor)   # data.table is used via data.table::fread only: attaching it masks dplyr::first/last

# Message-level columns: header regex -> standard name
wc_message_cols <- c(
  "^Device$"                       = "tag_id",
  "^Time \\(UTC\\)$"               = "timestamp",
  "^Raw Data$"                     = "raw_data",
  "^Position$"                     = "position",
  "^Radius \\(m\\)"                = "radius_raw",
  "^Sequence Number$"              = "seq_number",
  "^LQI$"                          = "lqi",
  "^Link Quality$"                 = "link_quality",
  "^Operator Name$"                = "operator",
  "^Country Code$"                 = "country_code",
  "^Base Stations"                 = "base_stations",
  "^Compression$"                  = "compression",
  "^Min Temperature of last 3 hrs" = "temp_min_3h_c",
  "^Max Temperature of last 3 hrs" = "temp_max_3h_c",
  "^Min\\. Temp"                   = "temp_min_class",   # categorical, e.g. ">10", ">5 / <=10"
  "^Current pressure"              = "pressure_now_mbar"
)

# Sub-sampled sensor variables ("<name> <N> min ago (<unit>)"): regex -> name
wc_sensor_vars <- c(
  "^VeDBA sum"           = "vedba_sum",
  "^Average temperature" = "temp_avg_c",
  "^Pressure"            = "pressure_mbar"
)

wc_sub_pattern <- "^(.+?) (\\d+) min ago \\((.+)\\)$"

.match_names <- function(x, lookup) {
  out <- rep(NA_character_, length(x))
  for (p in names(lookup)) out[is.na(out) & str_detect(x, p)] <- lookup[[p]]
  out
}

read_wildcloud_records <- function(file) {
  raw <- data.table::fread(file, sep = ";", colClasses = "character", encoding = "UTF-8",
               na.strings = c("", "N/A", "NA", "undefined")) |>
    as_tibble()
  names(raw) <- str_squish(str_remove(names(raw), "^﻿"))

  is_sub   <- str_detect(names(raw), wc_sub_pattern)
  msg_name <- .match_names(names(raw), wc_message_cols)

  unknown <- names(raw)[!is_sub & is.na(msg_name)]
  if (length(unknown)) {
    message("  ", basename(file), ": keeping unrecognised column(s) ",
            paste0("'", unknown, "'", collapse = ", "))
    msg_name[!is_sub & is.na(msg_name)] <- make_clean_names(unknown)
  }

  # ── Messages ──────────────────────────────────────────────────────────────
  messages <- raw[, !is_sub]
  names(messages) <- msg_name[!is_sub]

  messages <- messages |>
    mutate(
      timestamp = as.POSIXct(timestamp, format = "%d.%m.%Y, %H:%M:%S", tz = "UTC"),
      lat       = as.numeric(str_extract(position, "^[^,]+")),
      lon       = as.numeric(str_extract(position, "[^,]+$")),
      # "5700 (2/1)" = radius in m, then (source/status)
      radius_m             = as.numeric(str_extract(radius_raw, "^\\d+")),
      radius_source_status = str_extract(radius_raw, "(?<=\\().+(?=\\))"),
      n_base_stations      = if_else(is.na(base_stations), NA_integer_,
                                     str_count(base_stations, "\\|") + 1L),
      across(any_of(c("seq_number", "link_quality", "country_code")), as.integer),
      across(any_of(c("temp_min_3h_c", "temp_max_3h_c", "pressure_now_mbar")), as.numeric)
    ) |>
    select(-position, -radius_raw)

  # ── Sensors (long) ────────────────────────────────────────────────────────
  sub_cols <- names(raw)[is_sub]
  parts    <- str_match(sub_cols, wc_sub_pattern)
  sensor_map <- tibble(
    column   = sub_cols,
    variable = coalesce(.match_names(parts[, 2], wc_sensor_vars), make_clean_names(parts[, 2])),
    min_ago  = as.numeric(parts[, 3]),
    unit     = str_replace(parts[, 4], "\\^2", "²")   # "m/s^2" and "m/s²" are the same unit
  ) |>
    group_by(variable) |>
    mutate(window_min = if (n() > 1) min(diff(sort(unique(min_ago)))) else NA_real_) |>
    ungroup()

  new_vars <- setdiff(sensor_map$variable, wc_sensor_vars)
  if (length(new_vars))
    message("  ", basename(file), ": unrecognised sensor variable(s) ",
            paste(new_vars, collapse = ", "), " (add to wc_sensor_vars)")

  sensors <- raw |>
    transmute(tag_id = Device,
              msg_time = as.POSIXct(`Time (UTC)`, format = "%d.%m.%Y, %H:%M:%S", tz = "UTC"),
              across(all_of(sub_cols))) |>
    pivot_longer(all_of(sub_cols), names_to = "column", values_to = "value") |>
    left_join(sensor_map, by = "column") |>
    mutate(value = as.numeric(value), sample_time = msg_time - min_ago * 60) |>
    filter(!is.na(value)) |>
    select(tag_id, msg_time, sample_time, variable, value, unit, min_ago, window_min)

  # Short label of what this export contains, e.g. "vedba_sum+pressure_mbar @36 min"
  fmt <- sensor_map |> distinct(variable, window_min)
  format_label <- paste0(paste(sort(fmt$variable), collapse = "+"),
                         " @", paste(unique(na.omit(fmt$window_min)), collapse = "/"), " min")

  list(messages = messages |> mutate(wc_format = format_label),
       sensors  = sensors  |> mutate(wc_format = format_label))
}
