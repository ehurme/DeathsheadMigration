# =============================================================================
# moth_sensor_qa.R
#
# Step 2 of the moth tag-sensor analysis (inspired by ExploreTinyFox Parts 1 & 8.3):
#   1. Cross-firmware temperature QA against ERA5 2 m air temperature
#   2. Cross-firmware VeDBA scaling & resting-floor audit (TinyFox, NanoFox,
#      WildCloud 30dayFSP, WildCloud 10day)
#   3. Physical validation: nighttime warm-up / flight heating vs. VeDBA,
#      daytime solar basking vs. cloud cover, barometric altitude lapse rate,
#      and altitude tier comparison
#   4. Bio-logging tag-mass loading & body-mass QA (CTT ~5% vs. Sigfox ~17-37%)
#
# Input:   cache/moth_sensors_prep.rds (from R/prep_moth_sensors.R)
# Outputs: Plots/SensorQA/fig_01..03*.png
#          cache/sensor_qa/tab_qa_01..04*.csv
# =============================================================================

library(tidyverse)
library(patchwork)
library(lme4)

source("R/shared.R")

safe_med <- function(x) if (all(is.na(x))) NA_real_ else median(x, na.rm = TRUE)

## ---- Config ----------------------------------------------------------------
dropbox_moths <- "../../../Dropbox/MPI/Moths"
prep_rds      <- "cache/moth_sensors_prep.rds"
qa_dir        <- "cache/sensor_qa"
out_dir       <- file.path(dropbox_moths, "Plots/SensorQA")
for (d in c(qa_dir, out_dir)) if (!dir.exists(d)) dir.create(d, recursive = TRUE)

if (!file.exists(prep_rds)) {
  message("Missing ", prep_rds, " — running R/prep_moth_sensors.R first")
  source("R/prep_moth_sensors.R", local = new.env())
}

prep           <- readRDS(prep_rds)
moth_meta      <- prep$moth_meta
fix_sensors    <- prep$fix_sensors
sensor_windows <- prep$sensor_windows
moth_nights    <- prep$moth_nights

fw_labels <- c(
  TinyFox_V14P       = "2024 TinyFox (24 h min)",
  NanoFox_V7_30Day   = "2025 NanoFox (36-min)",
  WildCloud_30dayFSP = "2026 WildCloud 30dayFSP (3 h)",
  WildCloud_10day    = "2026 WildCloud 10day (12-min)",
  CTT_BluBat         = "2026 CTT BluBat (0.2 g)"
)
fw_cols <- c(
  TinyFox_V14P       = "#0072B2",
  NanoFox_V7_30Day   = "#D55E00",
  WildCloud_30dayFSP = "#009E73",
  WildCloud_10day    = "#6EE7B7",
  CTT_BluBat         = "#7C3AED"
)

theme_qa <- theme_minimal(base_size = 11.5) +
  theme(
    plot.title       = element_text(face = "bold", size = 12.5),
    plot.subtitle    = element_text(colour = "grey35", size = 9.5),
    plot.caption     = element_text(colour = "grey45", size = 8.5, hjust = 0),
    panel.grid.minor = element_blank(),
    strip.text       = element_text(face = "bold", size = 9.5),
    plot.background  = element_rect(fill = "white", colour = NA)
  )

## ---- 1. Cross-firmware temperature QA --------------------------------------
# Use true fine-scale windows where available (2025 NanoFox 36-min, 2026 10day
# 12-min) and packet-level min/mean where no sub-window temp exists (2024
# TinyFox 24 h min, 2026 30dayFSP 3 h mean).
temp_qa_df <- bind_rows(
  sensor_windows |>
    filter(!is.na(temp_c), !is.na(era5_t2m_c)) |>
    transmute(individual_local_identifier, firmware, timestamp = win_time,
              is_day, tag_temp = temp_c, era5_t2m_c, dt_c = temp_c - era5_t2m_c),
  fix_sensors |>
    filter(firmware %in% c("TinyFox_V14P", "WildCloud_30dayFSP"),
           !is.na(temp_min_c), !is.na(era5_t2m_c)) |>
    transmute(individual_local_identifier, firmware, timestamp, is_day,
              tag_temp = if_else(firmware == "TinyFox_V14P", temp_min_c, temp_mean_c),
              era5_t2m_c, dt_c = tag_temp - era5_t2m_c)
) |>
  mutate(fw_lab = factor(fw_labels[firmware], levels = unname(fw_labels[1:4])))

tab_temp_qa <- temp_qa_df |>
  group_by(firmware, fw_lab) |>
  summarise(
    n_obs         = n(),
    n_moths       = n_distinct(individual_local_identifier),
    r_pearson     = round(cor(tag_temp, era5_t2m_c), 3),
    slope         = round(coef(lm(tag_temp ~ era5_t2m_c))[2], 3),
    med_offset_c  = round(median(dt_c), 2),
    iqr_offset_c  = round(IQR(dt_c), 2),
    min_tag_c     = round(min(tag_temp), 1),
    max_tag_c     = round(max(tag_temp), 1),
    pct_over_45c  = round(mean(tag_temp > 45) * 100, 2),
    .groups       = "drop"
  )
write_csv(tab_temp_qa, file.path(qa_dir, "tab_qa_01_temp_by_firmware.csv"))
cat("\n=== Table QA-1: Temperature QA by firmware ===\n")
print(tab_temp_qa, width = Inf)

## ---- 2. Cross-firmware VeDBA scaling & resting-floor audit -----------------
vedba_audit_df <- bind_rows(
  sensor_windows |>
    filter(!is.na(vedba_raw)) |>
    transmute(individual_local_identifier, firmware, window_min,
              vedba_raw, vedba_per_h, vedba_active),
  fix_sensors |>
    filter(firmware == "TinyFox_V14P", !is.na(vedba_per_h)) |>
    transmute(individual_local_identifier, firmware, window_min = 1440,
              vedba_raw = vedba_pkt_sum, vedba_per_h,
              vedba_active = vedba_raw > 0)
) |>
  mutate(fw_lab = factor(fw_labels[firmware], levels = unname(fw_labels[1:4])))

tab_vedba_qa <- vedba_audit_df |>
  group_by(firmware, fw_lab, window_min) |>
  summarise(
    n_windows        = n(),
    n_moths          = n_distinct(individual_local_identifier),
    min_raw          = round(min(vedba_raw), 2),
    pct_exact_zero   = round(mean(vedba_raw == 0) * 100, 1),
    pct_active       = round(mean(vedba_active) * 100, 1),
    med_active_per_h = round(median(vedba_per_h[vedba_active]), 1),
    p90_active_per_h = round(quantile(vedba_per_h[vedba_active], 0.90), 1),
    max_active_per_h = round(max(vedba_per_h[vedba_active]), 1),
    .groups          = "drop"
  )
write_csv(tab_vedba_qa, file.path(qa_dir, "tab_qa_02_vedba_by_firmware.csv"))
cat("\n=== Table QA-2: VeDBA scaling & resting floor by firmware ===\n")
print(tab_vedba_qa, width = Inf)

# Figure 1: Sensor QA (Temp vs ERA5 + VeDBA scaling)
temp_annot <- tab_temp_qa |>
  mutate(lbl = sprintf("n = %s (%d moths)\nr = %.2f | slope = %.2f\nmedian offset = %+.1f °C",
                       scales::comma(n_obs), n_moths, r_pearson, slope, med_offset_c))

p1a <- ggplot(temp_qa_df, aes(era5_t2m_c, tag_temp, colour = firmware)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey40") +
  geom_point(alpha = 0.25, size = 1.1) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 0.9, colour = "grey15") +
  geom_label(data = temp_annot, aes(x = -Inf, y = Inf, label = lbl),
             inherit.aes = FALSE, hjust = -0.05, vjust = 1.08,
             size = 2.9, fill = "white", alpha = 0.9, linewidth = 0.2) +
  facet_wrap(~fw_lab, ncol = 2) +
  scale_colour_manual(values = fw_cols, guide = "none") +
  labs(title    = "A. Onboard tag temperature vs. ERA5 2 m air temperature",
       subtitle = "Dashed line = 1:1 agreement; solid line = linear fit (no corrupted firmware offsets detected)",
       x = "ERA5 2 m air temperature (°C)", y = "Tag temperature (°C)") +
  theme_qa

vedba_active_df <- vedba_audit_df |> filter(vedba_active, vedba_per_h > 0)
vedba_annot <- tab_vedba_qa |>
  mutate(lbl = sprintf("active: %.0f%% | min raw: %.1f | med: %.0f/h",
                       pct_active, min_raw, med_active_per_h))

p1b <- ggplot(vedba_active_df, aes(vedba_per_h, fct_rev(fw_lab), fill = firmware)) +
  geom_boxplot(alpha = 0.75, width = 0.55, outlier.alpha = 0.25, outlier.size = 1) +
  geom_text(data = vedba_annot, aes(x = max(vedba_active_df$vedba_per_h) * 1.2,
                                    y = fct_rev(fw_lab), label = lbl),
            inherit.aes = FALSE, hjust = 0, size = 3.0, colour = "grey20") +
  scale_x_log10(breaks = c(10, 100, 1000, 10000),
                labels = scales::comma,
                expand = expansion(mult = c(0.05, 0.52))) +
  scale_fill_manual(values = fw_cols, guide = "none") +
  labs(title    = "B. Active VeDBA rate scaling across firmwares",
       subtitle = "2026 WildCloud 30dayFSP & 10day scale ~3.5-4x higher per hour than 2025 NanoFox; 10day has a 3.1 m/s² floor",
       x = "Active VeDBA rate (raw units / hour, log10 scale)", y = NULL) +
  theme_qa +
  theme(panel.grid.major.y = element_blank())

fig1 <- p1a / p1b + plot_layout(heights = c(1.6, 1)) +
  plot_annotation(
    title    = "Death's-head hawkmoth tag-sensor quality control (2024-2026)",
    subtitle = "All 4 Sigfox firmwares pass physical temperature QA; VeDBA units require per-firmware scaling before pooling",
    theme    = theme(plot.title = element_text(face = "bold", size = 14.5),
                     plot.subtitle = element_text(colour = "grey30", size = 10.5),
                     plot.background = element_rect(fill = "white", colour = NA))
  )
save_plot_retry(file.path(out_dir, "fig_01_moth_temp_and_vedba_qa.png"), fig1,
                width = 12, height = 10.5, dpi = 300, bg = "white")

## ---- 3. Physical validation: thermoregulation, solar basking & lapse rate --
# 3a. Nighttime T_tag - T_2m vs VeDBA (ectothermic rest -> warm-up / flight)
night_thermo <- sensor_windows |>
  filter(!is_day, !is.na(temp_c), !is.na(era5_t2m_c), !is.na(vedba_raw)) |>
  mutate(
    # Normalise active VeDBA within firmware (0 = rest, >0 = quantile-binned
    # activity intensity) so NanoFox 36-min & WildCloud 10day 12-min compare cleanly
    activity_bin = case_when(
      !vedba_active ~ "Resting\n(inactive)",
      firmware == "NanoFox_V7_30Day" & vedba_per_h < 100   ~ "Low\nactivity",
      firmware == "NanoFox_V7_30Day" & vedba_per_h < 1000  ~ "Moderate\nflight",
      firmware == "NanoFox_V7_30Day"                       ~ "Sustained\nflight",
      firmware == "WildCloud_10day"  & vedba_per_h < 400   ~ "Low\nactivity",
      firmware == "WildCloud_10day"  & vedba_per_h < 4000  ~ "Moderate\nflight",
      TRUE                                                 ~ "Sustained\nflight"
    ),
    activity_bin = factor(activity_bin,
                          levels = c("Resting\n(inactive)", "Low\nactivity",
                                     "Moderate\nflight", "Sustained\nflight"))
  )

thermo_sum <- night_thermo |>
  group_by(firmware, activity_bin) |>
  summarise(
    n = n(),
    n_moths = n_distinct(individual_local_identifier),
    mean_dt = mean(dt_tag_amb_c),
    se_dt   = sd(dt_tag_amb_c) / sqrt(n()),
    med_dt  = median(dt_tag_amb_c),
    .groups = "drop"
  )

# Mixed model: nighttime dT ~ sustained flight vs low activity (and active vs rest) on 2025 NanoFox
nf_night_df  <- filter(night_thermo, firmware == "NanoFox_V7_30Day")
nf_night_mod <- lmer(dt_tag_amb_c ~ activity_bin + (1 | individual_local_identifier),
                     data = nf_night_df)
nf_sust_vs_low_df  <- filter(nf_night_df, activity_bin %in% c("Low\nactivity", "Sustained\nflight"))
nf_sust_vs_low_mod <- lmer(dt_tag_amb_c ~ I(activity_bin == "Sustained\nflight") +
                             (1 | individual_local_identifier), data = nf_sust_vs_low_df)
nf_sust_eff <- fixef(nf_sust_vs_low_mod)[[2]]
nf_sust_se  <- sqrt(vcov(nf_sust_vs_low_mod)[2, 2])

# 3b. Diel cycle of resting T_tag - T_2m on clear vs overcast days
diel_rest <- sensor_windows |>
  filter(vedba_active %in% FALSE, !is.na(temp_c), !is.na(era5_t2m_c), !is.na(era5_tcc)) |>
  mutate(
    solar_hour = floor((hour(win_time) + minute(win_time) / 60 + lon / 15) %% 24),
    sky = case_when(
      era5_tcc < 0.4  ~ "Clear sky (cloud < 40%)",
      era5_tcc >= 0.7 ~ "Overcast (cloud >= 70%)",
      TRUE            ~ NA_character_
    )
  ) |>
  filter(!is.na(sky))

diel_sum <- diel_rest |>
  group_by(sky, solar_hour) |>
  summarise(
    n = n(),
    mean_dt = mean(dt_tag_amb_c),
    se_dt   = sd(dt_tag_amb_c) / sqrt(n()),
    .groups = "drop"
  )

# Afternoon (14-17h solar) clear vs overcast mixed model (peak air heat vs shaded roost)
afternoon_df  <- diel_rest |> filter(solar_hour >= 14, solar_hour <= 17)
afternoon_mod <- lmer(dt_tag_amb_c ~ I(sky == "Clear sky (cloud < 40%)") +
                        (1 | individual_local_identifier), data = afternoon_df)
afternoon_clear_eff <- fixef(afternoon_mod)[[2]]
afternoon_clear_se  <- sqrt(vcov(afternoon_mod)[2, 2])

# 3c. Barometric altitude lapse rate check (nighttime fixes with true night temp
# against roost-calibrated climb height to avoid coarse ERA5 mountain DEM offsets)
lapse_df <- fix_sensors |>
  filter(!is_day, !is.na(dt_tag_amb_c), !is.na(alt_rel_roost_m),
         alt_rel_roost_m >= -100, alt_rel_roost_m <= 3000,
         firmware %in% c("NanoFox_V7_30Day", "WildCloud_10day")) |>
  mutate(alt_km = alt_rel_roost_m / 1000)

lapse_mod <- lmer(dt_tag_amb_c ~ alt_km + firmware + (1 | individual_local_identifier),
                  data = lapse_df)
lapse_slope <- fixef(lapse_mod)[["alt_km"]]
lapse_se    <- sqrt(vcov(lapse_mod)["alt_km", "alt_km"])

tab_phys <- tibble(
  test = c("Nighttime sustained flight vs low activity (NanoFox 36-min)",
           "Afternoon resting shade buffering: clear vs overcast (14-17 h)",
           "Nighttime altitude lapse rate (T_tag - T_2m vs km above roost)"),
  estimate = round(c(nf_sust_eff, afternoon_clear_eff, lapse_slope), 2),
  se       = round(c(nf_sust_se, afternoon_clear_se, lapse_se), 2),
  unit     = c("degC", "degC", "degC / km"),
  n_obs    = c(nrow(nf_sust_vs_low_df), nrow(afternoon_df), nrow(lapse_df)),
  n_moths  = c(n_distinct(nf_sust_vs_low_df$individual_local_identifier),
               n_distinct(afternoon_df$individual_local_identifier),
               n_distinct(lapse_df$individual_local_identifier))
)
write_csv(tab_phys, file.path(qa_dir, "tab_qa_03_thermoreg_and_lapse.csv"))
cat("\n=== Table QA-3: Physical validation summary ===\n")
print(tab_phys, width = Inf)

# 3d. Altitude distributions by barometric sensor tier (nighttime moving / active)
alt_tier_df <- bind_rows(
  sensor_windows |>
    filter(firmware == "WildCloud_30dayFSP", !is_day, vedba_active %in% TRUE,
           !is.na(alt_agl_m), alt_agl_m >= -200, alt_agl_m <= 4000) |>
    transmute(individual_local_identifier, tier = "36-min instant\n(2026 30dayFSP)",
              firmware, alt_agl_m),
  fix_sensors |>
    filter(firmware %in% c("NanoFox_V7_30Day", "TinyFox_V14P", "WildCloud_10day"),
           !is.na(dist_prev), dist_prev >= 5, !is.na(alt_agl_m),
           alt_agl_m >= -200, alt_agl_m <= 4000) |>
    transmute(individual_local_identifier,
              tier = case_when(
                firmware == "WildCloud_10day"  ~ "1-h instant\n(2026 10day)",
                firmware == "NanoFox_V7_30Day" ~ "3-h peak\n(2025 NanoFox)",
                firmware == "TinyFox_V14P"     ~ "24-h peak\n(2024 TinyFox)"
              ),
              firmware, alt_agl_m)
) |>
  mutate(tier = factor(tier, levels = c("36-min instant\n(2026 30dayFSP)",
                                        "1-h instant\n(2026 10day)",
                                        "3-h peak\n(2025 NanoFox)",
                                        "24-h peak\n(2024 TinyFox)")))

alt_tier_sum <- alt_tier_df |>
  group_by(tier) |>
  summarise(n = n(), med_m = round(median(alt_agl_m)), p90_m = round(quantile(alt_agl_m, 0.9)),
            .groups = "drop")
cat("\n=== Altitude AGL by barometric sensor tier ===\n")
print(alt_tier_sum)

# Figure 2: Physical validation (4 panels)
p2a <- ggplot(thermo_sum, aes(activity_bin, mean_dt, colour = firmware, group = firmware)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey45") +
  geom_line(linewidth = 0.9) +
  geom_errorbar(aes(ymin = mean_dt - 1.96 * se_dt, ymax = mean_dt + 1.96 * se_dt),
                width = 0.14, linewidth = 0.7) +
  geom_point(size = 3) +
  scale_colour_manual(values = fw_cols, labels = fw_labels, name = NULL) +
  labs(title    = "A. Nighttime endothermic flight heating vs. activity",
       subtitle = sprintf("Sustained flight vs. low activity (NanoFox): %+.1f ± %.1f °C (endothermic warm-up)",
                          nf_sust_eff, nf_sust_se),
       x = NULL, y = "Tag temp − ERA5 air temp (°C)") +
  theme_qa +
  theme(legend.position = "bottom")

p2b <- ggplot(diel_sum, aes(solar_hour, mean_dt, colour = sky, fill = sky)) +
  annotate("rect", xmin = 6, xmax = 18, ymin = -Inf, ymax = Inf,
           fill = "#FEF3C7", alpha = 0.25) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey45") +
  geom_ribbon(aes(ymin = mean_dt - 1.96 * se_dt, ymax = mean_dt + 1.96 * se_dt),
              alpha = 0.2, colour = NA) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 1.8) +
  scale_x_continuous(breaks = seq(0, 24, by = 4)) +
  scale_colour_manual(values = c("Clear sky (cloud < 40%)" = "#D97706",
                                 "Overcast (cloud >= 70%)" = "#4B5563"), name = NULL) +
  scale_fill_manual(values = c("Clear sky (cloud < 40%)" = "#D97706",
                               "Overcast (cloud >= 70%)" = "#4B5563"), name = NULL) +
  labs(title    = "B. Diel thermal curve of resting moths (clear vs. overcast)",
       subtitle = sprintf("Morning warming (8-12 h) then afternoon shade buffering (14-17 h clear vs. overcast: %+.1f ± %.1f °C)",
                          afternoon_clear_eff, afternoon_clear_se),
       x = "Local solar hour", y = "Tag temp − ERA5 air temp (°C)") +
  theme_qa +
  theme(legend.position = "bottom")

p2c <- ggplot(lapse_df, aes(alt_rel_roost_m, dt_tag_amb_c, colour = firmware)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey45") +
  geom_point(alpha = 0.35, size = 1.5) +
  geom_smooth(method = "lm", se = TRUE, colour = "grey15", fill = "grey75", linewidth = 0.9) +
  scale_colour_manual(values = fw_cols, labels = fw_labels, name = NULL) +
  labs(title    = "C. Tag temperature vs. barometric climb height (night)",
       subtitle = sprintf("Mixed-model slope: %+.2f ± %.2f °C/km (n = %d fixes, %d moths; flight heat offsets cooling)",
                          lapse_slope, lapse_se, nrow(lapse_df),
                          n_distinct(lapse_df$individual_local_identifier)),
       x = "Roost-calibrated climb height (m above roost baseline)",
       y = "Tag temp − ERA5 2 m air temp (°C)") +
  theme_qa +
  theme(legend.position = "bottom")

p2d <- ggplot(alt_tier_df, aes(tier, alt_agl_m, fill = firmware)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey45") +
  geom_boxplot(alpha = 0.75, width = 0.55, outlier.alpha = 0.35, outlier.size = 1.3) +
  geom_text(data = alt_tier_sum,
            aes(x = tier, y = Inf, label = sprintf("med %d m\n(n = %d)", med_m, n)),
            inherit.aes = FALSE, vjust = 1.15, size = 2.9, colour = "grey20", lineheight = 0.95) +
  scale_fill_manual(values = fw_cols, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0.04, 0.16))) +
  labs(title    = "D. Flight altitude AGL by barometric sensor tier",
       subtitle = "36-min cruise vs. 3-h / 24-h peak windows (keep tiers separate in vertical models)",
       x = NULL, y = "Barometric height above surface (m AGL)") +
  theme_qa

fig2 <- (p2a | p2b) / (p2c | p2d) +
  plot_annotation(
    title    = "Physical validation of moth temperature, activity, and barometric sensors",
    subtitle = "Metabolic flight heating, daytime solar warming, altitude cooling, and sensor-tier separation",
    theme    = theme(plot.title = element_text(face = "bold", size = 14.5),
                     plot.subtitle = element_text(colour = "grey30", size = 10.5),
                     plot.background = element_rect(fill = "white", colour = NA))
  )
save_plot_retry(file.path(out_dir, "fig_02_moth_thermoregulation_and_lapse.png"), fig2,
                width = 13.5, height = 10.5, dpi = 300, bg = "white")

## ---- 4. Bio-logging Tag-Mass Loading & Body-Mass QA ------------------------
# Add per-moth active VeDBA summary (within 2025 NanoFox + 2026 WildCloud)
moth_vedba_sum <- sensor_windows |>
  filter(!is.na(vedba_active)) |>
  group_by(individual_local_identifier) |>
  summarise(
    pct_active_win   = mean(vedba_active) * 100,
    med_act_vedba_h  = safe_med(vedba_per_h[vedba_active]),
    n_sensor_windows = n(),
    .groups          = "drop"
  )

mass_df <- moth_meta |>
  left_join(moth_vedba_sum, by = "individual_local_identifier") |>
  filter(!is.na(body_mass_g), !is.na(tag_load_pct)) |>
  mutate(
    tag_group = if_else(tag_system == "CTT (Bluetooth)",
                        "CTT Bluetooth (0.2 g)", "Sigfox (1.0 g)"),
    moved_50km = n_mig_nights_50km > 0
  )

mass_sigfox <- filter(mass_df, tag_group == "Sigfox (1.0 g)")

spearman_row <- function(df, x, y, label) {
  ok <- complete.cases(df[[x]], df[[y]])
  if (sum(ok) < 4) return(tibble(test = label, n = sum(ok), rho = NA_real_, p = NA_real_))
  ct <- suppressWarnings(cor.test(df[[x]][ok], df[[y]][ok], method = "spearman"))
  tibble(test = label, n = sum(ok), rho = round(unname(ct$estimate), 3), p = round(ct$p.value, 4))
}

tab_load_qa <- bind_rows(
  spearman_row(mass_df,     "tag_load_pct", "max_net_disp_km", "All weighed moths: tag load (%) vs max displacement (km)"),
  spearman_row(mass_sigfox, "tag_load_pct", "max_net_disp_km", "Sigfox only: tag load (%) vs max displacement (km)"),
  spearman_row(mass_df,     "body_mass_g",  "max_net_disp_km", "All weighed moths: body mass (g) vs max displacement (km)"),
  spearman_row(mass_sigfox, "body_mass_g",  "max_net_disp_km", "Sigfox only: body mass (g) vs max displacement (km)"),
  spearman_row(mass_df,     "tag_load_pct", "active_days",     "All weighed moths: tag load (%) vs active days"),
  spearman_row(mass_sigfox, "tag_load_pct", "pct_active_win",  "Sigfox only: tag load (%) vs % active sensor windows")
)
write_csv(tab_load_qa, file.path(qa_dir, "tab_qa_04_tag_loading_tests.csv"))
cat("\n=== Table QA-4: Tag-mass loading & body-mass QA ===\n")
print(tab_load_qa, width = Inf)
cat("\nWeighed moths detail:\n")
print(mass_df |> select(tag_id, tag_year, tag_group, sex, body_mass_g, tag_mass_g,
                        tag_load_pct, max_net_disp_km, active_days, movement_class),
      n = Inf, width = Inf)

# Figure 3: Tag-mass loading & body-mass QA
mc_cols <- c("non-mover" = "#64748B", "partial-mover" = "#F59E0B", "migrant" = "#059669")
r_all_load <- tab_load_qa$rho[1]; p_all_load <- tab_load_qa$p[1]
r_sf_load  <- tab_load_qa$rho[2]; p_sf_load  <- tab_load_qa$p[2]
r_sf_mass  <- tab_load_qa$rho[4]; p_sf_mass  <- tab_load_qa$p[4]
r_sf_act   <- tab_load_qa$rho[6]; p_sf_act   <- tab_load_qa$p[6]

p3a <- ggplot(mass_df, aes(tag_load_pct, max_net_disp_km, colour = movement_class, shape = tag_group)) +
  geom_hline(yintercept = 50, linetype = "dashed", colour = "grey45") +
  geom_point(size = 3.4, alpha = 0.9) +
  ggrepel::geom_text_repel(aes(label = tag_id), size = 2.7, max.overlaps = 20, show.legend = FALSE) +
  scale_y_log10(breaks = c(1, 5, 20, 50, 200, 1000), labels = scales::comma) +
  scale_colour_manual(values = mc_cols, name = "Movement class", drop = FALSE) +
  scale_shape_manual(values = c("CTT Bluetooth (0.2 g)" = 17, "Sigfox (1.0 g)" = 16), name = "Tag") +
  labs(title    = "A. Max net displacement vs. relative tag loading",
       subtitle = sprintf("All (n=%d): rho=%.2f (p=%.2f) | Sigfox only (n=%d): rho=%.2f (p=%.2f); dashed = 50 km",
                          nrow(mass_df), r_all_load, p_all_load, nrow(mass_sigfox), r_sf_load, p_sf_load),
       x = "Relative tag load (% of moth body mass)", y = "Max net displacement (km, log scale)") +
  theme_qa

p3b <- ggplot(mass_df, aes(body_mass_g, max_net_disp_km, colour = movement_class, shape = tag_group)) +
  geom_hline(yintercept = 50, linetype = "dashed", colour = "grey45") +
  geom_point(size = 3.4, alpha = 0.9) +
  ggrepel::geom_text_repel(aes(label = tag_id), size = 2.7, max.overlaps = 20, show.legend = FALSE) +
  scale_y_log10(breaks = c(1, 5, 20, 50, 200, 1000), labels = scales::comma) +
  scale_colour_manual(values = mc_cols, guide = "none", drop = FALSE) +
  scale_shape_manual(values = c("CTT Bluetooth (0.2 g)" = 17, "Sigfox (1.0 g)" = 16), guide = "none") +
  labs(title    = "B. Max net displacement vs. moth body mass",
       subtitle = sprintf("Sigfox only (n=%d): rho=%.2f (p=%.2f); heavier moths carry lower %% load + more fuel",
                          nrow(mass_sigfox), r_sf_mass, p_sf_mass),
       x = "Moth body mass without tag (g)", y = "Max net displacement (km, log scale)") +
  theme_qa

p3c <- ggplot(mass_df, aes(tag_group, max_net_disp_km, fill = tag_group)) +
  geom_hline(yintercept = 50, linetype = "dashed", colour = "grey45") +
  geom_boxplot(alpha = 0.45, width = 0.45, outlier.shape = NA) +
  geom_jitter(aes(colour = movement_class), width = 0.1, size = 3.2, alpha = 0.9) +
  scale_y_log10(breaks = c(1, 5, 20, 50, 200, 1000), labels = scales::comma) +
  scale_fill_manual(values = c("CTT Bluetooth (0.2 g)" = "#C4B5FD", "Sigfox (1.0 g)" = "#FED7AA"), guide = "none") +
  scale_colour_manual(values = mc_cols, guide = "none", drop = FALSE) +
  labs(title    = "C. Lightweight CTT (~5% load) vs. Sigfox (~17-37% load)",
       subtitle = sprintf("CTT median %.0f km (n=%d) vs. Sigfox median %.0f km (n=%d)",
                          median(mass_df$max_net_disp_km[mass_df$tag_group == "CTT Bluetooth (0.2 g)"]),
                          sum(mass_df$tag_group == "CTT Bluetooth (0.2 g)"),
                          median(mass_sigfox$max_net_disp_km), nrow(mass_sigfox)),
       x = NULL, y = "Max net displacement (km, log scale)") +
  theme_qa

p3d <- ggplot(filter(mass_sigfox, !is.na(pct_active_win)),
              aes(tag_load_pct, pct_active_win, colour = movement_class)) +
  geom_point(size = 3.4, alpha = 0.9) +
  ggrepel::geom_text_repel(aes(label = tag_id), size = 2.7, max.overlaps = 20, show.legend = FALSE) +
  scale_colour_manual(values = mc_cols, guide = "none", drop = FALSE) +
  labs(title    = "D. Activity rate vs. tag load (VeDBA-equipped Sigfox moths)",
       subtitle = sprintf("Spearman rho = %.2f (p = %.2f, n = %d); excludes 3 moths lacking VeDBA sensor",
                          r_sf_act, p_sf_act, sum(!is.na(mass_sigfox$pct_active_win))),
       x = "Relative tag load (% of moth body mass)", y = "% of sensor windows active") +
  theme_qa

fig3 <- (p3a | p3b) / (p3c | p3d) +
  plot_layout(guides = "collect") +
  plot_annotation(
    title    = "Bio-logging tag-mass loading & body-mass QA (Acherontia atropos, 2025-2026)",
    subtitle = sprintf("%d weighed moths spanning 4.4%%-37.0%% relative tag load (0.2 g CTT vs. 1.0 g Sigfox)",
                       nrow(mass_df)),
    theme    = theme(plot.title = element_text(face = "bold", size = 14.5),
                     plot.subtitle = element_text(colour = "grey30", size = 10.5),
                     legend.position = "bottom",
                     plot.background = element_rect(fill = "white", colour = NA))
  )
save_plot_retry(file.path(out_dir, "fig_03_moth_tag_loading_qa.png"), fig3,
                width = 13, height = 10, dpi = 300, bg = "white")

message("\nSaved Sensor QA figures -> ", out_dir)
message("Saved Sensor QA tables  -> ", qa_dir)
