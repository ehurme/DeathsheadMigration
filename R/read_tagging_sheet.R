# =============================================================================
# read_tagging_sheet.R
#
# Read the hand-maintained tagging sheet (Data/Moth tagging 2026.xlsx) into
# one clean row per tag. Shared by the CTT, WildCloud and combined imports.
#
# The sheet is edited by several people, so:
#   - deployment times mix "m/d/Y H:M:S CET", "Y-m-d H:M CET" and bare Excel
#     serial dates (date only), all in local time;
#   - a tag can appear on more than one row. Rows are merged, preferring the
#     one with a clock time, then the most filled-in one, and a warning names
#     the tag so the sheet can be fixed.
# =============================================================================

library(dplyr)
library(stringr)
library(lubridate)
library(readxl)
library(janitor)

#   - slashes are month-first ("9/28/2026"), dots are day-first ("28.09.2026"),
#     so "09/10/2026" is 10 Sep, never 9 Oct
parse_deploy_time <- function(x, tz) {
  x      <- str_squish(str_remove(x, "\\s*CES?T$"))
  serial <- suppressWarnings(as.numeric(x))
  out    <- parse_date_time(x, orders = c("Ymd HM", "Ymd HMS", "mdY HMS", "mdY HM"),
                            tz = tz, quiet = TRUE)
  dotted <- str_detect(x, "^\\d{1,2}\\.\\d{1,2}\\.\\d{4}") %in% TRUE
  out[dotted] <- parse_date_time(x[dotted], orders = c("dmY HM", "dmY HMS", "dmY"),
                                 tz = tz, quiet = TRUE)
  is_serial <- !is.na(serial)
  out[is_serial] <- force_tz(as.POSIXct(serial[is_serial] * 86400, origin = "1899-12-30",
                                        tz = "UTC"), tz)
  out
}

# TRUE when the entry carries a time of day: "HH:MM", or an Excel serial
# with a fractional day (46293.875 = 21:00)
has_clock_time <- function(x) {
  str_detect(x, ":") | (str_detect(x, "^[0-9]+\\.[0-9]+$") &
                          suppressWarnings(as.numeric(x)) %% 1 != 0)
}

# Self-check of the formats collaborators have used (all 2026-09-28 21:00 CEST)
local({
  want <- as.POSIXct("2026-09-28 19:00", tz = "UTC")
  ok   <- c("9/28/2026 21:00:00 CEST", "2026-09-28 21:00 CET", "28.09.2026 21:00", "46293.875")
  stopifnot(
    all(parse_deploy_time(ok, "Europe/Berlin") == want),
    parse_deploy_time("46293", "Europe/Berlin") == as.POSIXct("2026-09-27 22:00", tz = "UTC"),
    parse_deploy_time("09/10/2026 21:00", "Europe/Berlin") == as.POSIXct("2026-09-10 19:00", tz = "UTC"),
    identical(has_clock_time(c(ok, "46293", "28.09.2026")), c(TRUE, TRUE, TRUE, TRUE, FALSE, FALSE))
  )
})

#' @param file      path to the tagging sheet
#' @param tz        time zone of the sheet's wall-clock times ("CET" label, but
#'                  CEST applies in summer, so use a DST-aware zone)
#' @param overrides optional tibble(tag_id, deploy_time) of corrected release
#'                  times (POSIXct in any tz); these count as having a clock time
#' @return one row per tag; deploy_time in UTC, deploy_has_clock FALSE for
#'         date-only entries (local midnight used) and NA when missing
read_tagging_sheet <- function(file, tz = "Europe/Berlin", overrides = NULL) {
  # Read everything as text so readxl's type guessing can't change between
  # edits (e.g. turn deployment_time into dates once every row is a date)
  sheet <- read_excel(file, col_types = "text") |>
    clean_names() |>
    filter(!is.na(tag_id)) |>
    transmute(
      sheet_row = row_number() + 1L,
      tag_id    = toupper(str_squish(tag_id)),
      individual, contact, firmware, sex, capture_stage, inaturalist,
      weight          = as.numeric(weight),
      weight_with_tag = as.numeric(weight_with_tag),
      deploy_time      = parse_deploy_time(deployment_time, tz),
      deploy_has_clock = if_else(is.na(deploy_time), NA, has_clock_time(deployment_time)),
      capture_lat = as.numeric(capture_lat),
      capture_lon = as.numeric(capture_lon),
      # fall back to the capture site when no release coordinates were entered
      deploy_lat  = coalesce(as.numeric(deployment_lat), capture_lat),
      deploy_lon  = coalesce(as.numeric(deployment_lon), capture_lon)
    )

  dup_tags <- unique(sheet$tag_id[duplicated(sheet$tag_id)])
  if (length(dup_tags))
    warning("Tag(s) on more than one sheet row, merged: ",
            paste(dup_tags, collapse = ", "),
            ". Check rows ", paste(sheet$sheet_row[sheet$tag_id %in% dup_tags], collapse = ", "))

  sheet <- sheet |>
    mutate(.n_filled = rowSums(!is.na(pick(everything())))) |>
    arrange(tag_id, desc(coalesce(deploy_has_clock, FALSE)), desc(.n_filled)) |>
    group_by(tag_id) |>
    # deploy_time and deploy_has_clock are NA together, so both come from the
    # same (preferred) row
    summarise(across(everything(), \(x) dplyr::first(x[!is.na(x)])), .groups = "drop") |>
    select(-.n_filled)

  if (!is.null(overrides) && nrow(overrides)) {
    sheet <- sheet |>
      rows_update(overrides |> mutate(deploy_time = with_tz(deploy_time, tz)),
                  by = "tag_id", unmatched = "ignore") |>
      mutate(deploy_has_clock = if_else(tag_id %in% overrides$tag_id, TRUE, deploy_has_clock))
  }

  sheet |> mutate(deploy_time = with_tz(deploy_time, "UTC"))
}
