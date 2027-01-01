# =============================================================================
# moth_roosting_and_24h_loop.R
#
# Step 4 of the moth tag-sensor analysis (adapted from ExploreTinyFox Parts 6
# and 8.2 / 8.4 to ectothermic-at-rest / heterothermic-in-flight A. atropos):
#   4.1 Verified-alive QA filter (separating live moth roosts from dropped/dead
#       tags baking in full sun)
#   4.2 Daytime roost microhabitats, offset-free Thermal Buffering Ratio
#       (tag_range / era5_range), diurnal thermal & activity curves, weather
#       & post-migration effects, and dusk pre-flight thermal check
#   4.3 Post-migration stopover momentum (254 consecutive night pairs, 2024-26)
#       and the full 24-hour energy loop (daytime roost -> dusk launch &
#       evening departure)
#   4.4 Real 36-minute multi-day thermal case studies (outdoor foliage roosting
#       + dusk flights vs. 9EC0D0's 33-34 C thermoregulated hive-like anomaly)
#
# Input:   cache/moth_sensors_prep.rds (Step 1)
#          cache/moth_step3_env.rds    (Step 3 synoptic sunset weather)
# Outputs: cache/sensor_analysis/tab_s4_*.csv
#          Plots/SensorAnalysis/fig_08..09*.png
# =============================================================================

library(tidyverse)
library(lubridate)
library(suncalc)
library(lme4)
library(patchwork)

source("R/shared.R")

safe_med  <- function(x) if (all(is.na(x))) NA_real_ else median(x, na.rm = TRUE)
safe_mean <- function(x) if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)

## ---- Config ----------------------------------------------------------------
dropbox_moths <- "../../../Dropbox/MPI/Moths"
prep_rds      <- "cache/moth_sensors_prep.rds"
env3_rds      <- "cache/moth_step3_env.rds"
tab_dir       <- "cache/sensor_analysis"
out_dir       <- file.path(dropbox_moths, "Plots/SensorAnalysis")
for (d in c(tab_dir, out_dir)) if (!dir.exists(d)) dir.create(d, recursive = TRUE)

prep           <- readRDS(prep_rds)
env3           <- readRDS(env3_rds)
moth_meta      <- prep$moth_meta
sensor_windows <- prep$sensor_windows
moth_nights    <- prep$moth_nights |>
  left_join(env3$nights_synoptic, by = c("individual_local_identifier", "night"))

theme_s4 <- theme_minimal(base_size = 11.5) +
  theme(
    plot.title       = element_text(face = "bold", size = 12.2),
    plot.subtitle    = element_text(colour = "grey35", size = 9.1),
    plot.caption     = element_text(colour = "grey45", size = 8.4, hjust = 0),
    panel.grid.minor = element_blank(),
    strip.text       = element_text(face = "bold", size = 9.5),
    plot.background  = element_rect(fill = "white", colour = NA)
  )

## ---- 4.1 Verified-Alive QA Filter (Drop Dead/Dropped-Tag Baking Days) ------
# For VeDBA-equipped moths, require day_date <= last date with >= 2 active
# windows (prevents 25-day dead-on-ground streaks like 9EC0FB from polluting
# roost statistics). For the 3 Col de Jaman moths lacking VeDBA (9EADEC,
# 9EB5BA, 9ED37D), fall back to last date with nightly_disp_km >= 10 km
# (above Sigfox localization noise).
vedba_daily <- sensor_windows |>
  mutate(day_date = as.Date(win_time)) |>
  group_by(individual_local_identifier, day_date) |>
  summarise(
    has_vedba_obs = any(!is.na(vedba_active)),
    n_act_win     = sum(vedba_active == TRUE, na.rm = TRUE),
    .groups       = "drop"
  )

moth_has_vedba <- vedba_daily |>
  group_by(individual_local_identifier) |>
  summarise(has_vedba = any(has_vedba_obs), .groups = "drop")

last_vedba_v2 <- vedba_daily |>
  filter(n_act_win >= 2) |>
  group_by(individual_local_identifier) |>
  summarise(last_vedba_day = max(day_date), .groups = "drop")

last_move_10 <- moth_nights |>
  filter(!is.na(nightly_disp_km), nightly_disp_km >= 10) |>
  group_by(individual_local_identifier) |>
  summarise(last_move_day = max(night) + 1L, .groups = "drop")

alive_cutoffs <- moth_meta |>
  select(individual_local_identifier, firmware, release_site) |>
  left_join(moth_has_vedba, by = "individual_local_identifier") |>
  left_join(last_vedba_v2,  by = "individual_local_identifier") |>
  left_join(last_move_10,   by = "individual_local_identifier") |>
  mutate(
    has_vedba      = coalesce(has_vedba, FALSE),
    last_alive_day = if_else(has_vedba, last_vedba_day, last_move_day)
  )

# Fine-scale temperature + ERA5 windows (NanoFox 36-min + WildCloud 10day 12-min)
sw_temp <- sensor_windows |>
  filter(!is.na(temp_c), !is.na(era5_t2m_c), !is.na(lat), !is.na(lon)) |>
  mutate(day_date = as.Date(win_time)) |>
  left_join(alive_cutoffs |> select(individual_local_identifier, has_vedba, last_alive_day),
            by = "individual_local_identifier") |>
  mutate(alive_verified = !is.na(last_alive_day) & day_date <= last_alive_day)

st <- getSunlightTimes(
  data = tibble(date = sw_temp$day_date, lat = sw_temp$lat, lon = sw_temp$lon),
  keep = c("sunrise", "sunset", "solarNoon"), tz = "UTC"
)

sw_temp <- sw_temp |>
  mutate(
    sunrise    = st$sunrise,
    sunset     = st$sunset,
    solar_noon = st$solarNoon,
    is_day     = win_time >= sunrise & win_time <= sunset,
    hrs_sr     = as.numeric(difftime(win_time, sunrise,    units = "hours")),
    hrs_ss     = as.numeric(difftime(win_time, sunset,     units = "hours")),
    hrs_noon   = as.numeric(difftime(win_time, solar_noon, units = "hours")),
    dT         = temp_c - era5_t2m_c
  )

# Link each daytime roost (day_date) to the previous night (night == day_date - 1)
# and same evening (night == day_date)
night_lookup <- moth_nights |>
  select(individual_local_identifier, night, nightly_disp_km,
         ss_tw100, ss_ws100, ss_t2m_c, ss_tp_mm, ss_tcc, dp_past24)

moth_days_all <- sw_temp |>
  filter(is_day) |>
  group_by(individual_local_identifier, firmware, day_date, alive_verified) |>
  summarise(
    n_win          = n(),
    span_h         = as.numeric(difftime(max(win_time), min(win_time), units = "hours")),
    tag_min        = min(temp_c),
    tag_max        = max(temp_c),
    tag_mean       = mean(temp_c),
    tag_range      = tag_max - tag_min,
    era5_min       = min(era5_t2m_c),
    era5_max       = max(era5_t2m_c),
    era5_mean      = mean(era5_t2m_c),
    era5_range     = era5_max - era5_min,
    dT_mean        = mean(dT),
    dT_morn        = if (any(hrs_noon < -1)) mean(dT[hrs_noon < -1]) else NA_real_,
    dT_aft         = if (any(hrs_noon >= 0 & hrs_noon <= 5)) mean(dT[hrs_noon >= 0 & hrs_noon <= 5]) else NA_real_,
    dT_max         = max(dT),
    day_tcc        = mean(era5_tcc, na.rm = TRUE),
    day_ws10       = mean(era5_ws10, na.rm = TRUE),
    day_tp_mm      = sum(era5_tp_mm, na.rm = TRUE),
    day_active_pct = mean(vedba_active, na.rm = TRUE) * 100,
    .groups        = "drop"
  ) |>
  filter(n_win >= 4) |>
  mutate(
    buf_ratio  = ifelse(era5_range >= 2.0, tag_range / era5_range, NA_real_),
    prev_night = day_date - days(1)
  ) |>
  left_join(night_lookup |> select(individual_local_identifier, night, prev_disp_km = nightly_disp_km),
            by = c("individual_local_identifier", "prev_night" = "night")) |>
  left_join(night_lookup |> rename(eve_disp_km = nightly_disp_km),
            by = c("individual_local_identifier", "day_date" = "night")) |>
  mutate(
    post_mig = !is.na(prev_disp_km) & prev_disp_km >= 30,
    roost_class = factor(case_when(
      !is.na(buf_ratio) & buf_ratio < 0.30 & dT_mean >= 8.0 ~ "Thermostatted / Hive-like",
      (!is.na(buf_ratio) & buf_ratio > 1.35) | (!is.na(dT_aft) & dT_aft >= 3.0) ~ "Sun-Exposed / Solar",
      !is.na(buf_ratio) & buf_ratio < 0.85 & (is.na(dT_aft) | dT_aft < 2.0)     ~ "Shaded / Buffered",
      TRUE                                                                       ~ "Ambient-Tracking Foliage"
    ), levels = c("Shaded / Buffered", "Ambient-Tracking Foliage",
                  "Sun-Exposed / Solar", "Thermostatted / Hive-like"))
  )

cat("\n=== QA Check: Verified-Alive vs Post-Last-Flight Moth-Days (n_win >= 4) ===\n")
qa_alive <- moth_days_all |>
  group_by(alive_verified) |>
  summarise(
    n_days      = n(),
    n_moths     = n_distinct(individual_local_identifier),
    med_buf     = round(safe_med(buf_ratio), 2),
    iqr_buf     = sprintf("%.2f-%.2f", quantile(buf_ratio, 0.25, na.rm = TRUE),
                          quantile(buf_ratio, 0.75, na.rm = TRUE)),
    med_dT_aft  = round(safe_med(dT_aft), 2),
    pct_over30C = round(mean(tag_max >= 30) * 100, 1),
    .groups     = "drop"
  )
print(qa_alive, width = Inf)

moth_days <- moth_days_all |> filter(alive_verified)

## ---- 4.2 Daytime Roost Microhabitats & Buffering Ratio Models --------------
tab_roost <- moth_days |>
  group_by(roost_class) |>
  summarise(
    n_days        = n(),
    pct_days      = round(n() / nrow(moth_days) * 100, 1),
    n_moths       = n_distinct(individual_local_identifier),
    med_buf_ratio = round(safe_med(buf_ratio), 2),
    med_dT_aft    = round(safe_med(dT_aft), 2),
    med_tag_max   = round(safe_med(tag_max), 1),
    med_era5_mean = round(safe_med(era5_mean), 1),
    med_cloud     = round(safe_med(day_tcc), 2),
    pct_post_mig  = round(mean(post_mig, na.rm = TRUE) * 100, 1),
    .groups       = "drop"
  )
write_csv(tab_roost, file.path(tab_dir, "tab_s4_01_roost_microhabitats.csv"))
cat("\n=== Table S4-1: Verified-Alive Daytime Moth Roost Microhabitats ===\n")
print(tab_roost, width = Inf)

# Mixed models on verified-alive outdoor roosts (excluding the 2 hive-like 33-34 C days of 9EC0D0)
roost_mod_df <- moth_days |>
  filter(roost_class != "Thermostatted / Hive-like",
         !is.na(buf_ratio), buf_ratio > 0.1, !is.na(dT_aft),
         !is.na(day_tcc), !is.na(day_ws10), !is.na(era5_mean)) |>
  mutate(
    log_buf  = log(buf_ratio),
    cloud_z  = as.numeric(scale(day_tcc)),
    ws_z     = as.numeric(scale(day_ws10)),
    temp_z   = as.numeric(scale(era5_mean)),
    rain_bin = as.integer(day_tp_mm >= 0.5),
    post_m   = as.integer(post_mig)
  )

m_buf <- lmer(log_buf ~ cloud_z + ws_z + temp_z + rain_bin + post_m +
                (1 | individual_local_identifier), data = roost_mod_df)
m_aft <- lmer(dT_aft  ~ cloud_z + ws_z + temp_z + rain_bin + post_m +
                (1 | individual_local_identifier), data = roost_mod_df)

extract_lm_rows <- function(mod, outcome_lbl, is_log = FALSE) {
  cf <- summary(mod)$coefficients
  terms <- setdiff(rownames(cf), "(Intercept)")
  lbl_map <- c(
    cloud_z  = "Daytime cloud cover (+1 SD)",
    ws_z     = "Daytime wind speed (+1 SD)",
    temp_z   = "Daytime air temp (+1 SD)",
    rain_bin = "Rainy day (>= 0.5 mm)",
    post_m   = "Post-migration day (>= 30 km prev)"
  )
  tibble(
    outcome   = outcome_lbl,
    predictor = unname(lbl_map[terms]),
    term      = terms,
    estimate  = round(cf[terms, "Estimate"], 3),
    se        = round(cf[terms, "Std. Error"], 3),
    t_value   = round(cf[terms, "t value"], 2),
    effect    = if (is_log) sprintf("%+.1f%%", (exp(cf[terms, "Estimate"]) - 1) * 100)
                else sprintf("%+.2f degC", cf[terms, "Estimate"]),
    ci90_lo   = if (is_log) round((exp(cf[terms, "Estimate"] - 1.645 * cf[terms, "Std. Error"]) - 1) * 100, 1)
                else round(cf[terms, "Estimate"] - 1.645 * cf[terms, "Std. Error"], 2),
    ci90_hi   = if (is_log) round((exp(cf[terms, "Estimate"] + 1.645 * cf[terms, "Std. Error"]) - 1) * 100, 1)
                else round(cf[terms, "Estimate"] + 1.645 * cf[terms, "Std. Error"], 2),
    n_days    = nobs(mod),
    n_moths   = n_distinct(model.frame(mod)$individual_local_identifier)
  )
}

tab_roost_mod <- bind_rows(
  extract_lm_rows(m_buf, "Thermal buffering ratio (% change)", is_log = TRUE),
  extract_lm_rows(m_aft, "Afternoon dT (tag - ERA5, degC)",    is_log = FALSE)
)
write_csv(tab_roost_mod, file.path(tab_dir, "tab_s4_02_roost_models.csv"))
cat("\n=== Table S4-2: Daytime Roost Weather & Post-Migration Mixed Models ===\n")
print(tab_roost_mod, width = Inf)

# Diurnal 24-h curve across verified-alive outdoor windows (excluding 9EC0D0 hive days)
sw_alive <- sw_temp |>
  filter(alive_verified,
         !(individual_local_identifier == "Ach_atr_2025_9EC0D0" & day_date >= as.Date("2025-09-07"))) |>
  mutate(prev_night = day_date - days(1)) |>
  left_join(night_lookup |> select(individual_local_identifier, night, prev_disp_km = nightly_disp_km),
            by = c("individual_local_identifier", "prev_night" = "night")) |>
  mutate(
    day_type = if_else(!is.na(prev_disp_km) & prev_disp_km >= 30,
                       "Post-migration day (>= 30 km prev)", "Local / stationary day (< 30 km prev)"),
    hr_utc   = hour(win_time) + minute(win_time) / 60,
    hr_noon_bin = floor(hrs_noon)
  )

diurnal_sum <- sw_alive |>
  filter(hr_noon_bin >= -11, hr_noon_bin <= 11) |>
  group_by(day_type, hr_noon_bin) |>
  summarise(
    n       = n(),
    mean_dT = mean(dT, na.rm = TRUE),
    se_dT   = sd(dT, na.rm = TRUE) / sqrt(n()),
    pct_act = mean(vedba_active, na.rm = TRUE) * 100,
    .groups = "drop"
  )

# Pre-flight / dusk thermal step (-2.5 h to +3 h around sunset)
# Baseline-centre each night on its own pre-sunset mean (-2.5 to -0.5 h) so
# constant microhabitat offsets cancel out and thoracic flight heat stands out.
night_act_flag <- sw_alive |>
  filter(hrs_ss >= -0.5, hrs_ss <= 6, !is.na(vedba_active)) |>
  group_by(individual_local_identifier, night) |>
  summarise(
    night_flew  = any(vedba_active),
    first_act_h = if (any(vedba_active)) min(hrs_ss[vedba_active]) else NA_real_,
    .groups     = "drop"
  )

dusk_nights_raw <- sw_alive |>
  filter(hrs_ss >= -2.5, hrs_ss <= 3) |>
  inner_join(night_act_flag, by = c("individual_local_identifier", "night")) |>
  group_by(individual_local_identifier, night) |>
  mutate(
    pre_dT   = if (any(hrs_ss >= -2.5 & hrs_ss <= -0.5)) mean(dT[hrs_ss >= -2.5 & hrs_ss <= -0.5]) else NA_real_,
    delta_dT = dT - pre_dT
  ) |>
  ungroup() |>
  filter(!is.na(delta_dT))

# Paired test on active nights: post-sunset (+0.5..+2 h) vs pre-sunset (-2.5..-0.5 h)
dusk_step_paired <- dusk_nights_raw |>
  filter(night_flew, hrs_ss >= 0.5, hrs_ss <= 2.0) |>
  group_by(individual_local_identifier, night) |>
  summarise(step_dT = mean(delta_dT), .groups = "drop")
wt_dusk <- wilcox.test(dusk_step_paired$step_dT, mu = 0, alternative = "greater")
message(sprintf("Dusk thoracic heat step on active nights (+0.5..2h vs pre-sunset): med %+.2f degC, mean %+.2f degC (Wilcoxon p = %.4f, n = %d nights)",
                median(dusk_step_paired$step_dT), mean(dusk_step_paired$step_dT),
                wt_dusk$p.value, nrow(dusk_step_paired)))

dusk_thermal <- dusk_nights_raw |>
  mutate(
    ss_bin     = round(hrs_ss * 2) / 2, # 30-min bins around sunset
    flight_grp = if_else(night_flew, "Active flight night", "Inactive / resting night")
  ) |>
  group_by(flight_grp, ss_bin) |>
  summarise(
    n       = n(),
    mean_dT = mean(delta_dT, na.rm = TRUE),
    se_dT   = sd(delta_dT, na.rm = TRUE) / sqrt(n()),
    pct_act = mean(vedba_active, na.rm = TRUE) * 100,
    .groups = "drop"
  ) |>
  filter(n >= 4)

# Figure 8: Daytime Roosting Microhabitats, Buffering Ratio & Dusk Warm-Up
p8a <- ggplot(diurnal_sum, aes(hr_noon_bin + 0.5, mean_dT, colour = day_type, fill = day_type)) +
  annotate("rect", xmin = -6, xmax = 6, ymin = -Inf, ymax = Inf, fill = "#FEF9C3", alpha = 0.35) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey45") +
  geom_vline(xintercept = 0, linetype = "dotted", colour = "#D97706") +
  geom_ribbon(aes(ymin = mean_dT - 1.96 * se_dT, ymax = mean_dT + 1.96 * se_dT),
              alpha = 0.18, colour = NA) +
  geom_line(linewidth = 0.95) +
  geom_point(size = 2.0) +
  scale_x_continuous(breaks = seq(-12, 12, by = 3)) +
  scale_colour_manual(values = c("Post-migration day (>= 30 km prev)"    = "#059669",
                                 "Local / stationary day (< 30 km prev)" = "#475569"), name = NULL) +
  scale_fill_manual(values = c("Post-migration day (>= 30 km prev)"    = "#059669",
                               "Local / stationary day (< 30 km prev)" = "#475569"), name = NULL) +
  labs(title    = "A. 24-hour thermal excess (tag - ERA5 2 m air)",
       subtitle = sprintf("Verified-alive 36-min/12-min windows (n = %d; yellow = daylight around solar noon)",
                          nrow(sw_alive)),
       x = "Hours relative to solar noon (0 = noon, ~+6 = sunset)",
       y = "Mean tag - ERA5 air temp (°C)") +
  theme_s4 + theme(legend.position = "bottom") +
  guides(colour = guide_legend(nrow = 2), fill = guide_legend(nrow = 2))

roost_cols <- c(
  "Shaded / Buffered"        = "#2563EB",
  "Ambient-Tracking Foliage" = "#64748B",
  "Sun-Exposed / Solar"      = "#EA580C",
  "Thermostatted / Hive-like" = "#7C3AED"
)

p8b <- ggplot(moth_days |> filter(!is.na(buf_ratio)), aes(buf_ratio, fill = roost_class)) +
  annotate("rect", xmin = 0.48, xmax = 0.83, ymin = 0, ymax = Inf, fill = "#DBEAFE", alpha = 0.65) +
  annotate("text", x = 0.65, y = Inf, label = "Bat cavities\n(0.48-0.83)",
           vjust = 1.3, size = 2.8, colour = "#1E40AF", fontface = "bold", lineheight = 0.92) +
  geom_vline(xintercept = 1.0, linetype = "dashed", colour = "grey35") +
  geom_histogram(binwidth = 0.22, colour = "white", alpha = 0.88) +
  scale_fill_manual(values = roost_cols, name = NULL) +
  coord_cartesian(xlim = c(0, 3.3)) +
  labs(title    = "B. Offset-free Thermal Buffering Ratio (tag / air swing)",
       subtitle = sprintf("Verified-alive moth-days (n = %d, median = %.2f vs bat cavities 0.48-0.83)",
                          sum(!is.na(moth_days$buf_ratio)),
                          safe_med(moth_days$buf_ratio)),
       x = "Thermal buffering ratio (< 1 = insulated shelter, > 1 = sun-exposed)",
       y = "Verified-alive moth-days") +
  theme_s4 + theme(legend.position = "bottom") +
  guides(fill = guide_legend(nrow = 2))

buf_plot_df <- tab_roost_mod |>
  filter(str_starts(outcome, "Thermal")) |>
  mutate(pct = (exp(estimate) - 1) * 100)

p8c <- ggplot(buf_plot_df, aes(pct, fct_rev(predictor))) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40") +
  geom_errorbar(aes(xmin = ci90_lo, xmax = ci90_hi), orientation = "y",
                width = 0.22, linewidth = 0.9, colour = "#D97706") +
  geom_point(size = 3.2, colour = "#D97706") +
  geom_text(aes(label = sprintf("%+.1f%% (t=%.2f)", pct, t_value)),
            vjust = -0.9, size = 2.9, colour = "grey20") +
  labs(title    = "C. Drivers of daytime roost exposure (buffering ratio)",
       subtitle = sprintf("Mixed model on log(buf_ratio) across %d outdoor moth-days (%d moths, 90%% CI)",
                          buf_plot_df$n_days[1], buf_plot_df$n_moths[1]),
       x = "% change in daytime thermal swing per predictor", y = NULL) +
  theme_s4 + theme(panel.grid.major.y = element_blank())

p8d <- ggplot(dusk_thermal, aes(ss_bin, mean_dT, colour = flight_grp, fill = flight_grp)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey35") +
  geom_hline(yintercept = 0, linetype = "dotted", colour = "grey50") +
  geom_ribbon(aes(ymin = mean_dT - 1.96 * se_dT, ymax = mean_dT + 1.96 * se_dT),
              alpha = 0.18, colour = NA) +
  geom_line(linewidth = 0.95) +
  geom_point(size = 2.2) +
  scale_x_continuous(breaks = seq(-2, 3, by = 1)) +
  scale_colour_manual(values = c("Active flight night"      = "#DC2626",
                                 "Inactive / resting night" = "#64748B"), name = NULL) +
  scale_fill_manual(values = c("Active flight night"      = "#DC2626",
                               "Inactive / resting night" = "#64748B"), name = NULL) +
  labs(title    = "D. Dusk thoracic heat step: flight vs. resting nights",
       subtitle = sprintf("Change in (tag - ERA5) vs. pre-sunset baseline | Active +0.5..2 h: %+.2f°C (p = %.4f, n = %d)",
                          mean(dusk_step_paired$step_dT), wt_dusk$p.value, nrow(dusk_step_paired)),
       x = "Hours relative to sunset (0 = sunset; median takeoff = +29 min)",
       y = "Change in (tag - ERA5) vs. pre-sunset (°C)") +
  theme_s4 + theme(legend.position = "bottom")

fig8 <- (p8a | p8b) / (p8c | p8d) +
  plot_annotation(
    title    = "Hawkmoth daytime roost microhabitats, thermal buffering, and dusk thermal dynamics",
    subtitle = sprintf("Verified-alive QA excludes %d post-last-flight/dropped-tag days (e.g., 9EC0FB sun-baking to 40°C)",
                       sum(!moth_days_all$alive_verified)),
    theme    = theme(plot.title = element_text(face = "bold", size = 14.2),
                     plot.subtitle = element_text(colour = "grey30", size = 10.0),
                     plot.background = element_rect(fill = "white", colour = NA))
  )
save_plot_retry(file.path(out_dir, "fig_08_moth_roost_microhabitats_and_buffering.png"), fig8,
                width = 13.8, height = 10.8, dpi = 300, bg = "white")

## ---- 4.3 Post-Migration Stopover Momentum & 24-Hour Energy Loop ------------
# 4.3a Consecutive night pairs across all 2024-2026 moths (n = 254 pairs)
consec <- moth_nights |>
  arrange(individual_local_identifier, night) |>
  group_by(individual_local_identifier) |>
  mutate(
    prev_night = lag(night),
    gap_days   = as.numeric(night - prev_night),
    prev_disp  = lag(nightly_disp_km)
  ) |>
  ungroup() |>
  filter(gap_days == 1, !is.na(prev_disp), !is.na(nightly_disp_km)) |>
  mutate(
    depart_next30 = as.integer(nightly_disp_km >= 30),
    depart_next50 = as.integer(nightly_disp_km >= 50),
    prev_band = factor(case_when(
      prev_disp >= 50 ~ "Migrated\n(>= 50 km)",
      prev_disp >= 30 ~ "Moderate\n(30-50 km)",
      prev_disp >= 10 ~ "Short\n(10-30 km)",
      TRUE            ~ "Local\n(< 10 km)"
    ), levels = c("Local\n(< 10 km)", "Short\n(10-30 km)",
                  "Moderate\n(30-50 km)", "Migrated\n(>= 50 km)"))
  )

resump_sum <- consec |>
  group_by(prev_band) |>
  summarise(
    n_pairs    = n(),
    pct_next30 = round(mean(depart_next30) * 100, 1),
    pct_next50 = round(mean(depart_next50) * 100, 1),
    med_next_km = round(median(nightly_disp_km), 1),
    .groups    = "drop"
  )

# Mixed logistic model for next-night resumption controlling for tonight's weather
consec_mod_df <- consec |>
  filter(!is.na(ss_tw100), !is.na(ss_t2m_c), !is.na(ss_tp_mm), !is.na(dp_past24)) |>
  mutate(
    prev_log_z = as.numeric(scale(log1p(prev_disp))),
    tw_z       = as.numeric(scale(ss_tw100)),
    temp_z     = as.numeric(scale(ss_t2m_c)),
    rain_z     = as.numeric(scale(log1p(pmax(0, ss_tp_mm)))),
    dp_z       = as.numeric(scale(dp_past24))
  )

m_resump <- glmer(depart_next30 ~ prev_log_z + tw_z + temp_z + rain_z + dp_z +
                    (1 | individual_local_identifier),
                  data = consec_mod_df, family = binomial,
                  control = glmerControl(optimizer = "bobyqa"))
rc <- summary(m_resump)$coefficients

tab_resump <- tibble(
  predictor = c("Prev-night distance (+1 SD log km)", "Tonight SSW tailwind (+1 SD)",
                "Tonight air temp (+1 SD)", "Tonight rain (+1 SD log mm)",
                "Past-24 h pressure rise (+1 SD)"),
  term      = c("prev_log_z", "tw_z", "temp_z", "rain_z", "dp_z"),
  log_or    = round(rc[term, "Estimate"], 3),
  se        = round(rc[term, "Std. Error"], 3),
  or        = round(exp(rc[term, "Estimate"]), 2),
  or_lo90   = round(exp(rc[term, "Estimate"] - 1.645 * rc[term, "Std. Error"]), 2),
  or_hi90   = round(exp(rc[term, "Estimate"] + 1.645 * rc[term, "Std. Error"]), 2),
  p_value   = round(rc[term, "Pr(>|z|)"], 4),
  n_pairs   = nrow(consec_mod_df),
  n_depart  = sum(consec_mod_df$depart_next30)
)
write_csv(tab_resump, file.path(tab_dir, "tab_s4_03_stopover_resumption.csv"))
cat("\n=== Table S4-3: Back-to-Back Migratory Momentum & Weather Resumption ===\n")
print(resump_sum)
print(tab_resump, width = Inf)

# 4.3b Full 24-hour energy loop: daytime roost -> dusk takeoff timing & evening departure
loop_df <- moth_days |>
  filter(roost_class != "Thermostatted / Hive-like") |>
  left_join(night_act_flag, by = c("individual_local_identifier", "day_date" = "night")) |>
  mutate(
    eve_depart30 = !is.na(eve_disp_km) & eve_disp_km >= 30,
    roost_bin    = if_else(roost_class == "Sun-Exposed / Solar", "Sun-Exposed / Solar",
                           "Shaded / Ambient")
  )

# Test 1: Does daytime afternoon warmth (dT_aft) or roost exposure advance dusk launch?
dusk_mod_df <- loop_df |>
  filter(!is.na(first_act_h), !is.na(dT_aft), !is.na(ss_t2m_c), !is.na(ss_ws100)) |>
  mutate(
    dT_aft_z = as.numeric(scale(dT_aft)),
    t2m_z    = as.numeric(scale(ss_t2m_c)),
    ws_z     = as.numeric(scale(ss_ws100))
  )
m_dusk <- lmer(first_act_h * 60 ~ dT_aft_z + t2m_z + ws_z + (1 | individual_local_identifier),
               data = dusk_mod_df)
dm <- summary(m_dusk)$coefficients

# Test 2: Does daytime afternoon warmth (dT_aft) boost same-evening departure (>= 30 km)?
# Note: 0/11 rainy evenings departed (complete separation), so fit logistic GLM
# on dry evenings (ss_tp_mm < 0.2; n = 58, 12 departures) to avoid separation bias.
eve_mod_df <- loop_df |>
  filter(!is.na(eve_disp_km), !is.na(dT_aft), !is.na(ss_t2m_c), !is.na(ss_tp_mm), !is.na(dp_past24),
         ss_tp_mm < 0.2) |>
  mutate(
    dT_aft_z = as.numeric(scale(dT_aft)),
    t2m_z    = as.numeric(scale(ss_t2m_c)),
    dp_z     = as.numeric(scale(dp_past24))
  )
m_eve <- glm(eve_depart30 ~ dT_aft_z + t2m_z + dp_z, data = eve_mod_df, family = binomial)
em <- summary(m_eve)$coefficients

tab_loop <- bind_rows(
  tibble(
    model     = "Dusk takeoff timing (min post-sunset)",
    predictor = c("Daytime afternoon dT (+1 SD)", "Sunset air temp (+1 SD)", "Sunset wind speed (+1 SD)"),
    estimate  = round(dm[c("dT_aft_z", "t2m_z", "ws_z"), "Estimate"], 2),
    se        = round(dm[c("dT_aft_z", "t2m_z", "ws_z"), "Std. Error"], 2),
    stat_val  = round(dm[c("dT_aft_z", "t2m_z", "ws_z"), "t value"], 2),
    effect    = sprintf("%+.1f min", dm[c("dT_aft_z", "t2m_z", "ws_z"), "Estimate"]),
    n_obs     = nrow(dusk_mod_df),
    n_moths   = n_distinct(dusk_mod_df$individual_local_identifier)
  ),
  tibble(
    model     = "Same-evening departure on dry nights (>= 30 km, OR)",
    predictor = c("Daytime afternoon dT (+1 SD)", "Sunset air temp (+1 SD)",
                  "Past-24 h pressure rise (+1 SD)"),
    estimate  = round(em[c("dT_aft_z", "t2m_z", "dp_z"), "Estimate"], 3),
    se        = round(em[c("dT_aft_z", "t2m_z", "dp_z"), "Std. Error"], 3),
    stat_val  = round(em[c("dT_aft_z", "t2m_z", "dp_z"), "Pr(>|z|)"], 4),
    effect    = sprintf("OR %.2f (p=%.3f)", exp(em[c("dT_aft_z", "t2m_z", "dp_z"), "Estimate"]),
                        em[c("dT_aft_z", "t2m_z", "dp_z"), "Pr(>|z|)"]),
    n_obs     = nrow(eve_mod_df),
    n_moths   = n_distinct(eve_mod_df$individual_local_identifier)
  )
)
write_csv(tab_loop, file.path(tab_dir, "tab_s4_04_24h_energy_loop.csv"))
cat("\n=== Table S4-4: 24-Hour Energy Loop (Daytime Roost -> Dusk Launch & Evening Departure) ===\n")
print(tab_loop, width = Inf)

## ---- 4.4 Real 36-Min Multi-Day Case Studies & Figure 9 ---------------------
p9a <- ggplot(resump_sum, aes(prev_band, pct_next30, fill = prev_band)) +
  geom_col(alpha = 0.88, width = 0.62) +
  geom_text(aes(label = sprintf("%.1f%%\n(n=%d)", pct_next30, n_pairs)),
            vjust = -0.25, size = 3.1, colour = "grey20", lineheight = 0.95) +
  scale_fill_manual(values = c("#94A3B8", "#60A5FA", "#34D399", "#059669"), guide = "none") +
  scale_y_continuous(limits = c(0, max(resump_sum$pct_next30) * 1.28),
                     labels = \(x) paste0(x, "%")) +
  labs(title    = "A. Back-to-back migratory momentum (n = 254 night pairs)",
       subtitle = sprintf("Adjusted for tonight's weather: prev-night distance OR = %.2f (p = %.4f)",
                          tab_resump$or[1], tab_resump$p_value[1]),
       x = "Previous night's displacement", y = "% departing >= 30 km the next night") +
  theme_s4 + theme(panel.grid.major.x = element_blank())

# Panel B: 24-hour loop summary — dusk takeoff & evening departure by daytime roost warmth
loop_bar <- loop_df |>
  filter(!is.na(eve_disp_km), !is.na(dT_aft)) |>
  group_by(roost_bin) |>
  summarise(
    n_days     = n(),
    pct_dep30  = mean(eve_depart30) * 100,
    med_dusk_m = safe_med(first_act_h * 60),
    .groups    = "drop"
  )

p9b <- ggplot(dusk_mod_df, aes(dT_aft, first_act_h * 60, colour = eve_depart30)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey45") +
  geom_vline(xintercept = 0, linetype = "dotted", colour = "grey55") +
  geom_point(alpha = 0.8, size = 2.6) +
  geom_smooth(aes(group = 1), method = "lm", se = TRUE, colour = "grey15", fill = "grey80", linewidth = 0.85) +
  scale_colour_manual(values = c("FALSE" = "#64748B", "TRUE" = "#059669"),
                      labels = c("FALSE" = "Local evening (< 30 km)", "TRUE" = "Migratory evening (>= 30 km)"),
                      name = NULL) +
  coord_cartesian(ylim = c(-30, 160)) +
  labs(title    = "B. 24-hour loop: afternoon roost warmth vs. dusk takeoff",
       subtitle = sprintf("Dusk launch: %+.1f min/SD dT (t=%.2f, n=%d) | Eve departure: OR %.2f (p=%.2f)",
                          dm["dT_aft_z", "Estimate"], dm["dT_aft_z", "t value"], nrow(dusk_mod_df),
                          exp(em["dT_aft_z", "Estimate"]), em["dT_aft_z", "Pr(>|z|)"]),
       x = "Daytime afternoon thermal excess (tag - ERA5, °C)",
       y = "First active 36-min window (min after sunset)") +
  theme_s4 + theme(legend.position = "bottom")

# Real 36-minute multi-day case studies
plot_thermal_case <- function(moth_id, d_start, d_end, title_txt, sub_txt) {
  w <- sw_temp |>
    filter(individual_local_identifier == moth_id,
           day_date >= as.Date(d_start), day_date <= as.Date(d_end)) |>
    arrange(win_time)
  # Build night shading rectangles
  days_seq <- seq(as.Date(d_start) - 1, as.Date(d_end), by = "day")
  st_seq <- getSunlightTimes(
    data = tibble(date = days_seq, lat = median(w$lat), lon = median(w$lon)),
    keep = c("sunrise", "sunset"), tz = "UTC"
  )
  nights_rect <- tibble(
    xmin = st_seq$sunset[-nrow(st_seq)],
    xmax = st_seq$sunrise[-1]
  ) |>
    filter(xmax >= min(w$win_time), xmin <= max(w$win_time)) |>
    mutate(xmin = pmax(xmin, min(w$win_time)), xmax = pmin(xmax, max(w$win_time)))

  ggplot(w, aes(win_time)) +
    geom_rect(data = nights_rect, aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
              inherit.aes = FALSE, fill = "#E2E8F0", alpha = 0.55) +
    geom_line(aes(y = era5_t2m_c, colour = "ERA5 2 m air"), linewidth = 0.85, linetype = "dashed") +
    geom_line(aes(y = temp_c, colour = "Moth tag temp"), linewidth = 0.95) +
    geom_point(data = w |> filter(vedba_active == TRUE),
               aes(y = temp_c, shape = "Active flight (VeDBA)"),
               colour = "#DC2626", size = 2.4) +
    scale_colour_manual(values = c("ERA5 2 m air" = "#475569", "Moth tag temp" = "#D97706"), name = NULL) +
    scale_shape_manual(values = c("Active flight (VeDBA)" = 16), name = NULL) +
    scale_x_datetime(date_labels = "%b %d") +
    labs(title = title_txt, subtitle = sub_txt,
         x = "Date (UTC; grey shading = night)", y = "Temperature (°C)") +
    theme_s4 + theme(legend.position = "bottom")
}

# Case C: Outdoor shaded/foliage roosting + active dusk flights (9EBD3A, Sep 4-9, 2025)
p9c <- plot_thermal_case(
  "Ach_atr_2025_9EBD3A", "2025-09-04", "2025-09-09",
  "C. Wild outdoor roosting + flight: 9EBD3A (4-9 Sep 2025)",
  "Tracks daytime air closely (median buf = 1.11) with sharp solar spikes & dusk flight bursts"
)

# Case D: 9EC0D0 flying 234 km then locking onto 33-34 C for 48 hours (possible honeybee hive!)
p9d <- plot_thermal_case(
  "Ach_atr_2025_9EC0D0", "2025-09-05", "2025-09-09",
  "D. 33-34°C thermostatted anomaly: 9EC0D0 (5-9 Sep 2025)",
  "After 234 km flight (Sep 5-6), temp locks at 33-34°C day & night (honeybee brood nest range!)"
)

fig9 <- (p9a | p9b) / (p9c | p9d) +
  plot_annotation(
    title    = "Migratory momentum, the 24-hour energy loop, and 36-minute thermal case studies",
    subtitle = "Consecutive-night resumption across 2024-2026 moths and real 36-min NanoFox thermal-activity traces",
    theme    = theme(plot.title = element_text(face = "bold", size = 14.2),
                     plot.subtitle = element_text(colour = "grey30", size = 10.0),
                     plot.background = element_rect(fill = "white", colour = NA))
  )
save_plot_retry(file.path(out_dir, "fig_09_moth_24h_loop_and_case_studies.png"), fig9,
                width = 13.8, height = 10.8, dpi = 300, bg = "white")

message("\nStep 4 complete!")
message("  Figures -> ", out_dir)
message("  Tables  -> ", tab_dir)
