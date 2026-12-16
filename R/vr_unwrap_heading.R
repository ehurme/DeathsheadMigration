# Bayesian circular (von Mises) regression analysis of Death's-head hawkmoth
# (Acherontia atropos) visual cue orientation in the MATREX closed-loop VR arena.
#
# Implements the `unwrap` Bayesian circular modeling framework
# (https://github.com/jgraving/unwrap) in R with brms + CmdStan (cmdstanr):
#   - Custom `unwrap_von_mises` family (circular-modulo link on mu, softplus
#     inverse link on kappa), vectorized (`loop = FALSE`) for fast exact Stan HMC.
#   - Two parallel hierarchical models of the 2 x 2 x 2 (Landscape x Stars x
#     Milky Way) within-animal factorial design:
#       * Model B (Primary — Heading Retention / Menotaxis):
#           y_ret = wrap(mean_hdg_b5 - start_heading_deg) in [-pi, pi), 0 = held
#           starting heading, positive = clockwise turn.
#       * Model A (Secondary — World-Frame Compass Heading):
#           y_world = wrap(mean_hdg_b5) in [-pi, pi), 0 = geographic North (+Z),
#           increasing clockwise.
#   - Full workflow: read-only data audit & angle convention verification, raw
#     circular plots, prior predictive checks, CmdStan fits cached to
#     `cache/vr_unwrap_*.rds`, strict harmonic circular & linear convergence
#     gates (0 divergences, circular_rhat < 1.01, circular bulk/tail ESS >= 400
#     across all fixed, SD, and group-level r_animal_id/r_session_id params),
#     posterior predictive checks, trial-level PSIS-LOO & nested individual-level
#     PSIS-LOIO cross-validation (vs no-cue baselines, overall & treatment-
#     stratified paired pointwise ELPD), sensitivity checks, and contrasts.
#
# Usage (from repository root DeathsheadMigration/):
#   Rscript R/vr_unwrap_heading.R
#   # Optional: set RUN_SENSITIVITY <- FALSE below to skip QC/burn-in refits,
#   # or FORCE_REFIT <- TRUE to ignore cached RDS fits in cache/vr_unwrap_*.rds.

suppressPackageStartupMessages({
  library(tidyverse)
  library(brms)
  library(cmdstanr)
  library(posterior)
  library(loo)
  library(circular)
  library(patchwork)
  library(ragg)
})

# ── 0. Configuration & environment log ────────────────────────────────────────

input_rds       <- "cache/vr_trials_summary.rds"
raw_vr_dir      <- file.path(Sys.getenv("USERPROFILE"), "Nextcloud/DeathsHeadHawkMoth/2026Season/Jaman/Selwyn RunData")
cache_dir       <- "cache"
plot_dir        <- file.path(cache_dir, "vr_plots", "unwrap")
table_dir       <- file.path(plot_dir, "tables")

dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(plot_dir,  recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

SEED            <- 20261205L
CHAINS          <- 4L
ITER            <- 2000L
WARMUP          <- 1000L
ADAPT_DELTA     <- 0.90
N_PRIOR_SIM     <- 400L
N_PPC_DRAWS     <- 400L

FORCE_REFIT             <- FALSE   # TRUE overwrites cached cache/vr_unwrap_*.rds fits
RUN_SENSITIVITY         <- TRUE    # TRUE fits QC75, no-QC, and 0/10/15 s burn-in models
RUN_COMPLETE_RSLOPE     <- TRUE    # TRUE fits/audits the v2 complete-design (n=22) random-slope suite
VERIFY_RAW_CSV          <- TRUE    # TRUE checks GameObjectRotY vs atan2(dx, dz) if raw dir exists

# Flight QC thresholds (matching R/vr_extract_trials.R defaults)
MIN_PROP_FLYING  <- 0.90
MAX_FLIGHT_STOPS <- 2L
MIN_DURATION_SEC <- 20

CUE_REGEX   <- "^choice_([L_])([S_])([M_])\\.json$"
PILOT_DIR   <- "20261125_115743"
COND_LEVELS <- c("None", "L", "S", "M", "LS", "LM", "SM", "LSM")

set.seed(SEED)
options(cmdstanr_warn_inits = FALSE)

# Record environment and package versions
record_environment <- function() {
  pkgs <- c("brms", "cmdstanr", "posterior", "loo", "circular",
            "tidyverse", "ggplot2", "patchwork", "ragg", "data.table")
  vers <- vapply(pkgs, function(p) {
    if (requireNamespace(p, quietly = TRUE)) as.character(packageVersion(p)) else NA_character_
  }, character(1))
  cmdstan_ver <- tryCatch(as.character(cmdstanr::cmdstan_version()), error = function(e) NA_character_)
  env_tbl <- tibble(
    component = c("R", "CmdStan", "OS", "seed", pkgs),
    version   = c(as.character(getRversion()), cmdstan_ver,
                  paste(Sys.info()[c("sysname", "release")], collapse = " "),
                  as.character(SEED), unname(vers))
  )
  readr::write_csv(env_tbl, file.path(table_dir, "00_environment.csv"))
  message("Environment recorded: R ", getRversion(), " | brms ", vers["brms"],
          " | cmdstanr ", vers["cmdstanr"], " | CmdStan ", cmdstan_ver,
          " | seed = ", SEED)
  env_tbl
}

# ── 1. unwrap Circular Statistics, Custom Family & Plotting Helpers ───────────
# Adapted directly from https://github.com/jgraving/unwrap (R/unwrap_family.R,
# R/unwrap_helpers.R, R/unwrap_functions.R) with vectorized Stan likelihood
# (`loop = FALSE`, mathematically identical to the scalar loop).

wrap_pi      <- function(x) ((x + pi) %% (2 * pi)) - pi
mod_circular <- function(x) atan2(sin(x), cos(x))
deg2rad_wrap <- function(deg) wrap_pi(deg * pi / 180)
rad2deg_360  <- function(rad) (rad * 180 / pi) %% 360
rad2deg_180  <- function(rad) ((rad * 180 / pi + 180) %% 360) - 180
circ_mean    <- function(a) atan2(mean(sin(a)), mean(cos(a)))
resultant    <- function(a) Mod(mean(exp(1i * a)))
circ_sd      <- function(a, m = circ_mean(a)) sqrt(-2 * log(min(1, Mod(mean(exp(1i * (a - m)))))))
softplus     <- function(x) pmax(x, 0) + log1p(exp(-abs(x)))
inv_softplus <- function(k) log(expm1(k))

A1_safe <- function(k) {
  out <- besselI(k, 1, expon.scaled = TRUE) / besselI(k, 0, expon.scaled = TRUE)
  if (is.matrix(k)) dim(out) <- dim(k)
  out
}

safe_inverse_A1 <- function(r) {
  if (!is.finite(r) || r <= 0) return(0)
  if (r >= 0.9995) return(1 / (2 * (1 - min(r, 0.99999))))
  upper <- min(1000, max(2, 1 / (1 - r)))
  uniroot(function(k) A1_safe(k) - r, c(0, upper), tol = 1e-9)$root
}

rayleigh_p <- function(R, n) {
  if (is.na(R) || is.na(n) || n < 3L) return(NA_real_)
  z <- n * R^2
  p <- exp(-z) * (1 + (2 * z - z^2) / (4 * n) -
                    (24 * z - 132 * z^2 + 76 * z^3 - 9 * z^4) / (288 * n^2))
  pmin(pmax(p, 0), 1)
}

# Upgraded harmonic circular R-hat matching jgraving/unwrap PR #210
# (checks both 1st and 2nd harmonics to catch mean shifts & antipodal modes)
circular_rhat <- function(x) {
  max(
    posterior::rhat(sin(x)),
    posterior::rhat(cos(x)),
    posterior::rhat(sin(2 * x)),
    posterior::rhat(cos(2 * x))
  )
}

Rhat_unwrap <- function(x, method = "harmonic") {
  if (method == "harmonic") {
    circular_rhat(x)
  } else if (method == "sine") {
    max(posterior::rhat(sin(x)), posterior::rhat(cos(x)))
  } else {
    mux <- circ_mean(as.numeric(x))
    posterior::rhat(mux + mod_circular(x - mux))
  }
}

# Golub-Welsch Gauss-Hermite nodes and log-weights for E[f(z)], z ~ Normal(0, 1)
gauss_hermite_normal <- function(n_nodes) {
  n <- as.integer(n_nodes)
  if (n == 1L) return(list(z = 0, logw = 0))
  J <- matrix(0, n, n)
  off <- sqrt(seq_len(n - 1L))
  J[cbind(seq_len(n - 1L), 2:n)] <- off
  J[cbind(2:n, seq_len(n - 1L))] <- off
  e <- eigen(J, symmetric = TRUE)
  o <- order(e$values)
  list(z = e$values[o], logw = log(e$vectors[1, o]^2))
}

hdi <- function(x, prob = 0.90) {
  x <- sort(as.numeric(x))
  stopifnot(length(x) > 1L, all(is.finite(x)))
  gap <- min(length(x) - 1L, floor(prob * length(x)))
  starts <- seq_len(length(x) - gap)
  j <- starts[which.min(x[starts + gap] - x[starts])]
  c(low = x[j], high = x[j + gap])
}

interval_row <- function(x, angular = FALSE, prob = 0.90) {
  m <- if (angular) circ_mean(x) else mean(x)
  z <- if (angular) m + mod_circular(x - m) else x
  c(mean = m, hdi(z, prob))
}

# Fast vectorized von Mises sampler (Best & Fisher 1979) for prior & posterior predictive checks
rvonmises_vec <- function(mu, kappa) {
  n <- length(mu)
  out <- numeric(n)
  low <- kappa < 1e-6
  if (any(low)) out[low] <- runif(sum(low), -pi, pi)
  idx <- which(!low)
  if (length(idx) > 0L) {
    k <- kappa[idx]; m <- mu[idx]
    tau <- 1 + sqrt(1 + 4 * k^2)
    rho <- (tau - sqrt(2 * tau)) / (2 * k)
    r <- (1 + rho^2) / (2 * rho)
    done <- rep(FALSE, length(idx))
    res <- numeric(length(idx))
    while (any(!done)) {
      todo <- which(!done)
      u1 <- runif(length(todo))
      z <- cos(pi * u1)
      f <- (1 + r[todo] * z) / (r[todo] + z)
      c_val <- k[todo] * (r[todo] - f)
      u2 <- runif(length(todo))
      acc <- (c_val * (2 - c_val) - u2 > 0) | (log(c_val / u2) + 1 - c_val >= 0)
      if (any(acc)) {
        u3 <- runif(sum(acc))
        res[todo[acc]] <- m[todo[acc]] + sign(u3 - 0.5) * acos(pmin(pmax(f[acc], -1), 1))
        done[todo[acc]] <- TRUE
      }
    }
    out[idx] <- wrap_pi(res)
  }
  out
}

# Vectorized Stan functions and brms custom family (`unwrap_von_mises`)
modulo_circular_vec_fun <- stanvar(scode = "
  real modulo_circular(real y) {
    return y - 2 * pi() * floor((y + pi()) / (2 * pi()));
  }
  vector modulo_circular_vec(vector y) {
    return y - 2 * pi() * floor((y + pi()) / (2 * pi()));
  }
", block = "functions")

stan_unwrap_vec_fun <- stanvar(scode = "
  real unwrap_von_mises_lpdf(vector y, vector mu, vector kappa) {
    return von_mises_lpdf(y | modulo_circular_vec(mu), kappa);
  }
  real unwrap_von_mises_scalar_lpdf(real y, real mu, real kappa) {
    return von_mises_lpdf(modulo_circular(y) | modulo_circular(mu), kappa);
  }
  real unwrap_von_mises_vect_lpdf(vector y, real mu, real kappa) {
    return von_mises_lpdf(modulo_circular_vec(y) | modulo_circular(mu), kappa);
  }
", block = "functions")

unwrap_von_mises <- custom_family(
  name  = "unwrap_von_mises",
  dpars = c("mu", "kappa"),
  links = c("identity", "softplus"),
  lb    = c(-pi, 0),
  ub    = c(pi, NA),
  type  = "real",
  loop  = FALSE
)

stanvars_vec <- stan_unwrap_vec_fun + modulo_circular_vec_fun

# Pointwise log-likelihood hook for brms::loo() (exact scaled Bessel, matches Stan)
log_lik_unwrap_von_mises <- function(i, prep) {
  y <- as.numeric(prep$data$Y[i])
  mu <- brms::get_dpar(prep, "mu", i = i)
  kappa <- brms::get_dpar(prep, "kappa", i = i)
  kappa * (cos(y - mu) - 1) - log(2 * pi) -
    log(besselI(kappa, 0, expon.scaled = TRUE))
}

# Plot theme & role palette (unwrap house style: Arial, 0.6 pt axes, no grid)
GREY  <- "#9e9e9e"
AMBER <- "#f4a300"
BLUE  <- "#2f64ad"
DATA  <- "#3a3a3a"
INK   <- "#222222"
MUTED <- "#6b6b6b"
RULE  <- "#c8c8c8"

COND_COLS <- c(
  "None" = GREY,    "L"   = "#d95f02", "S"  = "#1b9e77", "M"   = "#7570b3",
  "LS"   = "#e7298a", "LM" = "#66a61e", "SM" = "#e6ab02", "LSM" = BLUE
)

theme_unwrap <- function(base_size = 9) {
  theme_classic(base_size = base_size, base_family = "Arial") +
    theme(
      axis.line         = element_line(linewidth = 0.3, colour = INK),
      axis.ticks        = element_line(linewidth = 0.3, colour = INK),
      axis.ticks.length = unit(3, "pt"),
      axis.text         = element_text(colour = INK),
      axis.title        = element_text(colour = INK),
      strip.background  = element_blank(),
      strip.text        = element_text(face = "bold", colour = INK),
      legend.background = element_blank(),
      legend.key        = element_blank(),
      panel.grid        = element_blank()
    )
}

save_fig <- function(plot, name, width, height, res = 180) {
  png_path <- file.path(plot_dir, paste0(name, ".png"))
  pdf_path <- file.path(plot_dir, paste0(name, ".pdf"))
  ragg::agg_png(png_path, width = width, height = height, units = "in", res = res)
  print(plot)
  invisible(dev.off())
  ggsave(pdf_path, plot, width = width, height = height, device = grDevices::cairo_pdf)
  message("Saved figure: ", name, " (.png & .pdf)")
}

vm_kde_df <- function(angles_rad, kappa_bw = 6, n_grid = 361L) {
  theta <- seq(-pi, pi, length.out = n_grid)
  if (length(angles_rad) < 2L) return(tibble(theta_deg = theta * 180 / pi, dens = 1 / (2 * pi)))
  log_c <- -log(2 * pi) - log(besselI(kappa_bw, 0, expon.scaled = TRUE))
  dens <- vapply(theta, function(t) mean(exp(kappa_bw * (cos(t - angles_rad) - 1) + log_c)), numeric(1))
  tibble(theta_deg = theta * 180 / pi, dens = dens)
}

# ── 2. Data Loading, Cue Derivation & Convention Audit ────────────────────────

prepare_vr_cue_data <- function(raw_df,
                                hdg_col = "mean_hdg_b5",
                                min_fly = MIN_PROP_FLYING,
                                max_stops = MAX_FLIGHT_STOPS,
                                min_dur = MIN_DURATION_SEC,
                                apply_qc = TRUE,
                                drop_na_angles = apply_qc) {
  # Original RDS is never modified; cues are derived directly from config_file
  # because the cached table's landscape/stars/milkyway columns are stale (NA).
  d <- raw_df |>
    mutate(cfg_base = basename(as.character(config_file))) |>
    filter(grepl(CUE_REGEX, cfg_base), source_folder != PILOT_DIR) |>
    mutate(
      m_mat     = stringr::str_match(cfg_base, CUE_REGEX),
      landscape = as.integer(m_mat[, 2] == "L"),
      stars     = as.integer(m_mat[, 3] == "S"),
      milkyway  = as.integer(m_mat[, 4] == "M"),
      condition = factor(
        case_when(
          landscape == 0L & stars == 0L & milkyway == 0L ~ "None",
          landscape == 1L & stars == 0L & milkyway == 0L ~ "L",
          landscape == 0L & stars == 1L & milkyway == 0L ~ "S",
          landscape == 0L & stars == 0L & milkyway == 1L ~ "M",
          landscape == 1L & stars == 1L & milkyway == 0L ~ "LS",
          landscape == 1L & stars == 0L & milkyway == 1L ~ "LM",
          landscape == 0L & stars == 1L & milkyway == 1L ~ "SM",
          landscape == 1L & stars == 1L & milkyway == 1L ~ "LSM"
        ),
        levels = COND_LEVELS
      ),
      # Effect-coded cues (-0.5/+0.5) for mu anchor Intercept at grand mean
      L_c = landscape - 0.5,
      S_c = stars - 0.5,
      M_c = milkyway - 0.5,
      any_cue = as.integer(landscape == 1L | stars == 1L | milkyway == 1L),
      vr_c = ifelse(vr == "VR2", 0.5, -0.5),
      # Angles in radians in [-pi, pi): 0 = North (+Z), clockwise
      y_world   = deg2rad_wrap(.data[[hdg_col]]),
      y_axial   = wrap_pi(2 * y_world),
      start_rad = deg2rad_wrap(start_heading_deg),
      # Heading retention: 0 = held starting heading, + = net clockwise turn
      y_ret     = wrap_pi(y_world - start_rad),
      pass_qc   = !is.na(prop_flying) & prop_flying >= min_fly &
        !is.na(n_flight_stops) & n_flight_stops <= max_stops &
        !is.na(duration_sec) & duration_sec >= min_dur,
      is_placeholder_id = grepl(":VR", animal_id, fixed = TRUE)
    ) |>
    select(-m_mat)

  if (apply_qc) d <- d |> filter(pass_qc)
  if (drop_na_angles) d <- d |> filter(is.finite(y_world), is.finite(start_rad))

  d |>
    mutate(
      animal_id     = factor(animal_id),
      session_id    = factor(session_id),
      trial_order_z = as.numeric(scale(session_trial_order))
    )
}

verify_raw_angle_convention <- function(df_qc) {
  if (!VERIFY_RAW_CSV || !dir.exists(raw_vr_dir)) return(invisible(NULL))
  sess <- unique(df_qc$source_folder)[min(length(unique(df_qc$source_folder)), 5L)]
  csvs <- list.files(file.path(raw_vr_dir, sess), pattern = "_VR[12]_\\.csv$", full.names = TRUE)
  if (length(csvs) == 0L) return(invisible(NULL))
  dt <- data.table::fread(
    csvs[1], nrows = 30000L,
    select = c("CurrentTrial", "CurrentStep", "GameObjectPosX", "GameObjectPosZ", "GameObjectRotY"),
    showProgress = FALSE
  ) |>
    as_tibble() |>
    mutate(
      rot_360 = as.numeric(GameObjectRotY) %% 360,
      dx = c(NA_real_, diff(as.numeric(GameObjectPosX))),
      dz = c(NA_real_, diff(as.numeric(GameObjectPosZ))),
      same_seg = c(FALSE, diff(CurrentTrial) == 0 & diff(CurrentStep) == 0),
      step_len = sqrt(dx^2 + dz^2),
      mov_cw_z = (atan2(dx, dz) * 180 / pi) %% 360
    ) |>
    filter(same_seg, is.finite(rot_360), is.finite(step_len), step_len > 1e-4)
  err_deg <- abs(((dt$rot_360 - dt$mov_cw_z + 180) %% 360) - 180)
  message(sprintf("Angle convention verified on %s (%d moving frames): median |RotY - atan2(dx, dz)| = %.4f deg (95th pct %.4f deg)",
                  basename(csvs[1]), nrow(dt), median(err_deg), quantile(err_deg, 0.95)))
  invisible(list(file = basename(csvs[1]), n_frames = nrow(dt),
                 med_err = median(err_deg), q95_err = as.numeric(quantile(err_deg, 0.95))))
}

build_design_tables <- function(cue_all, df_qc) {
  cond_tbl <- cue_all |>
    group_by(condition, landscape, stars, milkyway) |>
    summarise(
      n_pre_qc   = n(),
      n_qc90     = sum(pass_qc & is.finite(y_world)),
      pct_qc90   = round(100 * n_qc90 / n_pre_qc, 1),
      n_anim_all = n_distinct(animal_id),
      n_anim_qc  = n_distinct(animal_id[pass_qc & is.finite(y_world)]),
      R_start    = round(resultant(start_rad[pass_qc & is.finite(y_world)]), 3),
      R_world    = round(resultant(y_world[pass_qc & is.finite(y_world)]), 3),
      R_ret      = round(resultant(y_ret[pass_qc & is.finite(y_world)]), 3),
      med_R_rot5 = round(median(R_rot_b5[pass_qc], na.rm = TRUE), 3),
      .groups    = "drop"
    )

  anim_cond_pre <- cue_all |>
    dplyr::count(animal_id, condition) |>
    tidyr::pivot_wider(names_from = condition, values_from = n, values_fill = 0L) |>
    mutate(total_pre_qc = rowSums(across(-animal_id)))

  anim_cond_qc <- df_qc |>
    dplyr::count(animal_id, condition) |>
    tidyr::pivot_wider(names_from = condition, values_from = n, values_fill = 0L) |>
    mutate(total_qc90 = rowSums(across(-animal_id)))

  readr::write_csv(cond_tbl,      file.path(table_dir, "01_condition_design_qc.csv"))
  readr::write_csv(anim_cond_pre, file.path(table_dir, "01_animal_x_condition_pre_qc.csv"))
  readr::write_csv(anim_cond_qc,  file.path(table_dir, "01_animal_x_condition_qc90.csv"))

  qc_chisq <- chisq.test(table(cue_all$condition, cue_all$pass_qc))
  message(sprintf("Design audit: %d pre-QC -> %d QC90 trials (%d animals, %d sessions); QC pass rate chi-sq = %.2f (p = %.3f)",
                  nrow(cue_all), nrow(df_qc), nlevels(df_qc$animal_id),
                  nlevels(df_qc$session_id), qc_chisq$statistic, qc_chisq$p.value))
  list(cond = cond_tbl, anim_pre = anim_cond_pre, anim_qc = anim_cond_qc, qc_chisq = qc_chisq)
}

# ── 3. Phase 1 Raw Circular Plots ─────────────────────────────────────────────

plot_raw_data_figures <- function(cue_all, df_qc) {
  ring_ref <- tibble(theta_deg = seq(-180, 180, length.out = 361))

  anim_cond_stats <- df_qc |>
    group_by(condition, animal_id) |>
    summarise(n = n(), mu_anim = circ_mean(y_world), R1_anim = resultant(y_world),
              R2_anim = resultant(2 * y_world), .groups = "drop")

  cond_stats <- df_qc |>
    group_by(condition) |>
    summarise(
      n = n(),
      R1 = resultant(y_world),
      R2 = resultant(2 * y_world),
      R_ret = resultant(y_ret),
      r_st = as.numeric(suppressWarnings(circular::cor.circular(y_world, start_rad))),
      mean_cos_st = mean(cos(y_ret)),
      .groups = "drop"
    ) |>
    left_join(
      anim_cond_stats |> filter(n >= 3L) |> group_by(condition) |>
        summarise(n_anim = n(), mean_R1_ind = mean(R1_anim), .groups = "drop"),
      by = "condition"
    )

  # Fig 1: Raw settled headings per condition (polar ring plot)
  kde_cond <- df_qc |>
    group_by(condition) |>
    group_modify(~ vm_kde_df(.x$y_world, kappa_bw = 6) |> mutate(r = 1 + 0.78 * dens / max(dens))) |>
    ungroup()

  obs_cond <- df_qc |>
    mutate(theta_deg = rad2deg_180(y_world), r_dot = 2.0 + runif(n(), -0.08, 0.08))

  ann_cond <- cond_stats |>
    mutate(lbl = sprintf("n=%d (%d anim)\nR1=%.2f | R1_ind=%.2f\nR2=%.2f | R_ret=%.2f",
                         n, n_anim, R1, mean_R1_ind, R2, R_ret))

  p1 <- ggplot() +
    geom_line(data = ring_ref, aes(theta_deg, 1.0), colour = RULE, linewidth = 0.35) +
    geom_line(data = ring_ref, aes(theta_deg, 2.0), colour = RULE, linewidth = 0.35) +
    geom_ribbon(data = kde_cond, aes(theta_deg, ymin = 1, ymax = r, fill = condition), alpha = 0.28) +
    geom_line(data = kde_cond, aes(theta_deg, r, colour = condition), linewidth = 0.8) +
    geom_point(data = obs_cond, aes(theta_deg, r_dot), colour = DATA, alpha = 0.16, size = 0.7) +
    geom_point(data = anim_cond_stats |> filter(n >= 3L) |> mutate(theta_deg = rad2deg_180(mu_anim)),
               aes(theta_deg, 2.22, fill = condition), shape = 21, colour = "white", stroke = 0.3, size = 1.9) +
    geom_text(data = ann_cond, aes(x = 0, y = 0, label = lbl),
              size = 2.1, family = "Arial", colour = INK, lineheight = 1.05) +
    scale_x_continuous(limits = c(-180, 180), breaks = c(0, 90, -180, -90),
                       labels = c("0° N", "90° E", "180° S", "−90° W")) +
    scale_y_continuous(limits = c(0, 2.48)) +
    scale_fill_manual(values = COND_COLS, guide = "none") +
    scale_colour_manual(values = COND_COLS, guide = "none") +
    coord_polar(start = pi, direction = 1) +
    facet_wrap(~condition, nrow = 2) +
    labs(
      title = "Raw settled headings by cue condition (QC90 trials, 5 s burn-in)",
      subtitle = "0° = North (+Z, top), clockwise. Ring KDE from r = 1; grey dots: trials (r = 2); coloured circles: animal means (n >= 3)."
    ) +
    theme_void(base_size = 9, base_family = "Arial") +
    theme(strip.text = element_text(face = "bold", size = 9.5, colour = INK, margin = margin(b = 3)),
          axis.text.x = element_text(size = 7.5, colour = MUTED),
          plot.title = element_text(face = "bold", size = 11, colour = INK),
          plot.subtitle = element_text(size = 8.5, colour = MUTED, margin = margin(b = 8)))
  save_fig(p1, "01_raw_headings_by_condition", 10, 5.6)

  # Fig 2: Raw headings per animal
  anim_order <- df_qc |> dplyr::count(animal_id, sort = TRUE) |> pull(animal_id) |> as.character()
  df_anim <- df_qc |>
    mutate(animal_f = factor(animal_id, levels = anim_order),
           theta_deg = rad2deg_180(y_world),
           r_pos = ifelse(condition == "None", 1.15, 1.85) + runif(n(), -0.07, 0.07))
  ann_anim <- df_anim |>
    group_by(animal_f) |>
    summarise(lbl = sprintf("n=%d\nR1=%.2f\nR_ret=%.2f", n(), resultant(y_world), resultant(y_ret)), .groups = "drop")

  p2 <- ggplot() +
    geom_line(data = ring_ref, aes(theta_deg, 1.0), colour = RULE, linewidth = 0.3) +
    geom_line(data = ring_ref, aes(theta_deg, 1.85), colour = RULE, linewidth = 0.3) +
    geom_point(data = df_anim, aes(theta_deg, r_pos, colour = condition), alpha = 0.45, size = 0.85) +
    geom_text(data = ann_anim, aes(x = 0, y = 0, label = lbl),
              size = 2.0, family = "Arial", colour = INK, lineheight = 1.0) +
    scale_x_continuous(limits = c(-180, 180), breaks = c(0, 90, -180, -90),
                       labels = c("0°", "90°", "180°", "−90°")) +
    scale_y_continuous(limits = c(0, 2.15)) +
    scale_colour_manual(values = COND_COLS, name = "Condition") +
    coord_polar(start = pi, direction = 1) +
    facet_wrap(~animal_f, ncol = 5) +
    labs(
      title = "Raw settled headings per animal (QC90 trials, ordered by trial count)",
      subtitle = "Inner ring: None condition; outer ring: cue conditions. 0° = North (+Z), clockwise."
    ) +
    theme_void(base_size = 8.5, base_family = "Arial") +
    theme(strip.text = element_text(face = "bold", size = 7.5, colour = INK),
          axis.text.x = element_text(size = 6.5, colour = MUTED),
          legend.position = "bottom",
          plot.title = element_text(face = "bold", size = 11, colour = INK),
          plot.subtitle = element_text(size = 8.5, colour = MUTED, margin = margin(b = 6))) +
    guides(colour = guide_legend(nrow = 1, override.aes = list(size = 2.5, alpha = 1)))
  save_fig(p2, "02_raw_headings_by_animal", 10, 10)

  # Fig 3: Settled heading vs start heading per condition
  p3 <- df_qc |>
    mutate(start_deg = rad2deg_180(start_rad), settled_deg = rad2deg_180(y_world)) |>
    ggplot(aes(start_deg, settled_deg)) +
    geom_abline(slope = 1, intercept = 0, colour = AMBER, linetype = "dashed", linewidth = 0.6) +
    geom_point(colour = DATA, alpha = 0.25, size = 0.9) +
    geom_label(data = cond_stats |> mutate(lbl = sprintf("r_circ = %.2f\nE[cos(diff)] = %.2f", r_st, mean_cos_st)),
               aes(x = -170, y = 165, label = lbl), hjust = 0, vjust = 1, size = 2.5,
               family = "Arial", fill = alpha("white", 0.85), linewidth = 0) +
    scale_x_continuous(limits = c(-180, 180), breaks = c(-180, -90, 0, 90, 180)) +
    scale_y_continuous(limits = c(-180, 180), breaks = c(-180, -90, 0, 90, 180)) +
    coord_equal() +
    facet_wrap(~condition, nrow = 2) +
    labs(
      title = "Settled heading vs. starting heading by condition (QC90 trials)",
      subtitle = "Dashed amber line: y = x (pure start-heading retention). Vertical stripes reveal deterministic start headings across sessions.",
      x = "Starting heading (deg, 0° = North, clockwise)",
      y = "Settled heading after 5 s burn-in (deg)"
    ) +
    theme_unwrap(base_size = 9)
  save_fig(p3, "03_settled_vs_start_heading", 10, 5.4)
}

# ── 4. Phase 3: Prior Specification & Prior Predictive Simulation ─────────────

# Priors on heading & pre-softplus concentration scales:
#   b[1] (baseline mu)     ~ unwrap_von_mises(0, 1e-6)             [circular-uniform]
#   b[2:K] (mu shifts)     ~ unwrap_von_mises(0, 2)                [circ SD ~49 deg]
#   sd_animal_id (mu)      ~ HalfNormal(1.0) [B] / HalfNormal(1.5) [A]
#   b_kappa_Intercept      ~ Normal(inv_softplus(0.5), 1.0)        [None med kappa = 0.50, 90% 0.12-1.47]
#   b_kappa (L, S, M main) ~ Normal(0, 0.8)                        [allows kappa up to ~2-3]
#   b_kappa (inter, cov)   ~ Normal(0, 0.5)                        [regularizes 2x2x2 factorial sum]
#   sd_animal/session (k)  ~ HalfNormal(0.5)                       [non-centered group variation]

priors_B <-
  set_prior("target += unwrap_von_mises_scalar_lpdf(b[1] | 0, 1e-6)", check = FALSE) +
  set_prior("target += unwrap_von_mises_vect_lpdf(b[2:K] | 0, 2)", check = FALSE) +
  prior("normal(0, 1.0)", class = "sd", dpar = "mu") +
  prior("normal(log(exp(0.5) - 1), 1.0)", class = "b", dpar = "kappa", coef = "Intercept") +
  prior("normal(0, 0.8)", class = "b", dpar = "kappa", coef = "landscape") +
  prior("normal(0, 0.8)", class = "b", dpar = "kappa", coef = "stars") +
  prior("normal(0, 0.8)", class = "b", dpar = "kappa", coef = "milkyway") +
  prior("normal(0, 0.5)", class = "b", dpar = "kappa") +
  prior("normal(0, 0.5)", class = "sd", dpar = "kappa")

priors_B_base <-
  set_prior("target += unwrap_von_mises_scalar_lpdf(b[1] | 0, 1e-6)", check = FALSE) +
  set_prior("target += unwrap_von_mises_vect_lpdf(b[2:K] | 0, 2)", check = FALSE) +
  prior("normal(0, 1.0)", class = "sd", dpar = "mu") +
  prior("normal(log(exp(0.5) - 1), 1.0)", class = "b", dpar = "kappa", coef = "Intercept") +
  prior("normal(0, 0.5)", class = "b", dpar = "kappa") +
  prior("normal(0, 0.5)", class = "sd", dpar = "kappa")

priors_A_base <-
  set_prior("target += unwrap_von_mises_scalar_lpdf(b[1] | 0, 1e-6)", check = FALSE) +
  prior("normal(0, 1.5)", class = "sd", dpar = "mu") +
  prior("normal(log(exp(0.5) - 1), 1.0)", class = "b", dpar = "kappa", coef = "Intercept") +
  prior("normal(0, 0.5)", class = "b", dpar = "kappa") +
  prior("normal(0, 0.5)", class = "sd", dpar = "kappa")

priors_A_simp <-
  set_prior("target += unwrap_von_mises_scalar_lpdf(b[1] | 0, 1e-6)", check = FALSE) +
  prior("normal(0, 1.5)", class = "sd", dpar = "mu") +
  prior("normal(log(exp(0.5) - 1), 1.0)", class = "b", dpar = "kappa", coef = "Intercept") +
  prior("normal(0, 0.8)", class = "b", dpar = "kappa", coef = "landscape") +
  prior("normal(0, 0.8)", class = "b", dpar = "kappa", coef = "stars") +
  prior("normal(0, 0.8)", class = "b", dpar = "kappa", coef = "milkyway") +
  prior("normal(0, 0.5)", class = "b", dpar = "kappa") +
  prior("normal(0, 0.5)", class = "sd", dpar = "kappa")

run_prior_predictive <- function(df_qc, n_sim = N_PRIOR_SIM) {
  message("Running prior predictive simulation (N_SIM = ", n_sim, ")...")
  set.seed(SEED)
  X_mu  <- model.matrix(~ 1 + L_c * S_c * M_c + vr_c, data = df_qc)
  X_kap <- model.matrix(~ 1 + landscape * stars * milkyway + trial_order_z + vr_c, data = df_qc)
  kap_names <- colnames(X_kap)
  is_int  <- kap_names == "(Intercept)"
  is_main <- kap_names %in% c("landscape", "stars", "milkyway")
  is_rest <- !is_int & !is_main

  n_anim   <- nlevels(df_qc$animal_id)
  n_sess   <- nlevels(df_qc$session_id)
  anim_idx <- as.integer(df_qc$animal_id)
  sess_idx <- as.integer(df_qc$session_id)
  ac_groups <- split(seq_len(nrow(df_qc)), interaction(df_qc$condition, df_qc$animal_id, drop = TRUE))
  ac_meta   <- tibble(key = names(ac_groups), cond = sub("\\..*$", "", names(ac_groups)),
                      n = lengths(ac_groups)) |> filter(n >= 3L)

  sim_one <- function(sd_mu_scale) {
    mrl_ind <- matrix(NA_real_, n_sim, length(COND_LEVELS), dimnames = list(NULL, COND_LEVELS))
    r_bet   <- numeric(n_sim)
    for (s in seq_len(n_sim)) {
      b_mu <- c(runif(1, -pi, pi), rvonmises_vec(rep(0, ncol(X_mu) - 1L), rep(2, ncol(X_mu) - 1L)))
      sd_m <- abs(rnorm(1, 0, sd_mu_scale))
      u_m  <- rnorm(n_anim, 0, sd_m)
      r_bet[s] <- resultant(u_m)
      mu_s <- wrap_pi(as.numeric(X_mu %*% b_mu) + u_m[anim_idx])

      b_k <- numeric(ncol(X_kap))
      b_k[is_int]  <- rnorm(1, inv_softplus(0.5), 1.0)
      b_k[is_main] <- rnorm(sum(is_main), 0, 0.8)
      b_k[is_rest] <- rnorm(sum(is_rest), 0, 0.5)
      u_a <- rnorm(n_anim, 0, abs(rnorm(1, 0, 0.5)))
      u_s <- rnorm(n_sess, 0, abs(rnorm(1, 0, 0.5)))
      kap_s <- softplus(as.numeric(X_kap %*% b_k) + u_a[anim_idx] + u_s[sess_idx])
      y_s <- rvonmises_vec(mu_s, kap_s)
      for (c_nm in COND_LEVELS) {
        keys <- ac_meta$key[ac_meta$cond == c_nm]
        mrl_ind[s, c_nm] <- mean(vapply(keys, function(k) resultant(y_s[ac_groups[[k]]]), numeric(1)))
      }
    }
    list(mrl_ind = mrl_ind, r_bet = r_bet)
  }

  pp_B <- sim_one(1.0)
  pp_A <- sim_one(1.5)

  obs_B <- df_qc |> group_by(condition, animal_id) |> filter(n() >= 3L) |>
    summarise(R = resultant(y_ret), .groups = "drop") |> group_by(condition) |>
    summarise(obs_R = mean(R), .groups = "drop") |> mutate(model = "Model B: Heading retention")
  obs_A <- df_qc |> group_by(condition, animal_id) |> filter(n() >= 3L) |>
    summarise(R = resultant(y_world), .groups = "drop") |> group_by(condition) |>
    summarise(obs_R = mean(R), .groups = "drop") |> mutate(model = "Model A: World-frame heading")

  df_pp <- bind_rows(
    as_tibble(pp_B$mrl_ind) |> pivot_longer(everything(), names_to = "condition", values_to = "mrl") |>
      mutate(model = "Model B: Heading retention"),
    as_tibble(pp_A$mrl_ind) |> pivot_longer(everything(), names_to = "condition", values_to = "mrl") |>
      mutate(model = "Model A: World-frame heading")
  ) |> mutate(condition = factor(condition, levels = COND_LEVELS))

  p_pp <- ggplot(df_pp, aes(mrl)) +
    geom_histogram(bins = 28, fill = GREY, alpha = 0.75, colour = "white", linewidth = 0.2) +
    geom_vline(data = bind_rows(obs_B, obs_A) |> mutate(condition = factor(condition, levels = COND_LEVELS)),
               aes(xintercept = obs_R), colour = AMBER, linewidth = 0.8) +
    facet_grid(model ~ condition) +
    scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1)) +
    labs(
      title = "Prior predictive checks: within-animal mean resultant length across simulated experiments",
      subtitle = sprintf("Grey histograms: %d whole-experiment prior draws. Amber line: observed mean within-animal MRL.", n_sim),
      x = "Mean within-animal MRL", y = "Simulated experiments"
    ) +
    theme_unwrap(base_size = 8.5)
  save_fig(p_pp, "05_prior_predictive_check", 11, 4.8)
  invisible(list(B = pp_B, A = pp_A))
}

# ── 5. Model Fitting, Caching & Hard Convergence Gate Checker ─────────────────

make_inits_std <- function(y_vec, df, form, priors, seed_base = SEED) {
  mu0 <- as.numeric(circ_mean(y_vec))
  sd_data <- make_standata(form, data = df, prior = priors, stanvars = stanvars_vec)
  K_b <- sd_data$K; K_k <- sd_data$K_kappa
  lapply(seq_len(CHAINS), function(ch) {
    set.seed(seed_base + ch)
    j <- function(n) runif(n, -0.05, 0.05)
    lst <- list(
      b       = as.numeric(c(mu0 + j(1), if (K_b > 1L) j(K_b - 1L))),
      b_kappa = as.numeric(c(inv_softplus(0.5) + j(1), j(K_k - 1L)))
    )
    for (g in 1:6) {
      nk <- sd_data[[paste0("N_", g)]]; mk <- sd_data[[paste0("M_", g)]]
      if (!is.null(nk) && !is.null(mk)) {
        lst[[paste0("sd_", g)]] <- array(0.25 + runif(mk, -0.05, 0.05), dim = mk)
        lst[[paste0("z_", g)]]  <- matrix(j(mk * nk), nrow = mk, ncol = nk)
      }
    }
    lst
  })
}

fit_or_load_brm <- function(name, form, df, y_col, priors,
                            adapt_delta = ADAPT_DELTA, seed_off = 0L) {
  rds_path <- file.path(cache_dir, paste0("vr_unwrap_", name, ".rds"))
  if (!FORCE_REFIT && file.exists(rds_path)) {
    message("Loading cached fit: ", rds_path)
    return(readRDS(rds_path))
  }
  message(sprintf("Fitting %s (N = %d, chains = %d, iter = %d, adapt_delta = %.2f)...",
                  name, nrow(df), CHAINS, ITER, adapt_delta))
  t0 <- Sys.time()
  fit <- brm(
    formula  = form,
    data     = df,
    prior    = priors,
    stanvars = stanvars_vec,
    backend  = "cmdstanr",
    chains   = CHAINS,
    iter     = ITER,
    warmup   = WARMUP,
    cores    = CHAINS,
    seed     = SEED,
    init     = make_inits_std(df[[y_col]], df, form, priors, SEED + seed_off),
    control  = list(adapt_delta = adapt_delta),
    silent   = 2
  )
  message(sprintf("  Finished %s in %.1f s", name, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  saveRDS(fit, rds_path)
  fit
}

# Strict gate checker preserving true (n_iter x n_chains) matrix dimensions
# via posterior::extract_variable_matrix(), auditing ALL fixed effects (b_*),
# hierarchical SDs (sd_*), and group-level random effects (r_animal_id,
# r_session_id) with harmonic circular_rhat + circular bulk/tail ESS on all
# angular parameters (matching jgraving/unwrap PR #210).
check_gates <- function(fit, label) {
  np <- brms::nuts_params(fit)
  n_div  <- sum(np$Value[np$Parameter == "divergent__"])
  max_td <- max(np$Value[np$Parameter == "treedepth__"])
  da     <- posterior::as_draws_array(fit)
  avail  <- posterior::variables(da)
  params <- avail[grepl("^(b_|sd_|r_animal_id|r_session_id)", avail)]
  is_circ <- grepl("^b_(?!kappa_)", params, perl = TRUE) |
             grepl("^r_animal_id\\[.*,Intercept\\]$", params)

  tbl <- purrr::map2_dfr(params, is_circ, function(p, angular) {
    x <- posterior::extract_variable_matrix(da, p)
    z <- if (angular) mod_circular(x - circ_mean(x)) else x
    tibble(
      model     = label,
      parameter = p,
      angular   = angular,
      mean      = if (angular) circ_mean(x) else mean(x),
      sd        = if (angular) circ_sd(x) else sd(as.numeric(x)),
      rhat      = if (angular) circular_rhat(x) else posterior::rhat(x),
      ess_bulk  = posterior::ess_bulk(z),
      ess_tail  = posterior::ess_tail(z)
    )
  })
  bad <- tbl |> filter(!is.finite(rhat) | rhat >= 1.01 |
                       !is.finite(ess_bulk) | ess_bulk < 400 |
                       !is.finite(ess_tail) | ess_tail < 400)
  circ_tbl <- tbl |> filter(angular)
  pass <- (n_div == 0L && nrow(bad) == 0L)
  message(sprintf("[%s] Div=%d | MaxTD=%d | Failed=%d/%d (%d circ) | CircRhat=%.4f (B=%.0f, T=%.0f) | WorstRhat=%.4f | MinBulk=%.1f | MinTail=%.1f | PASS=%s",
                  label, n_div, max_td, nrow(bad), nrow(tbl), nrow(circ_tbl),
                  max(circ_tbl$rhat), min(circ_tbl$ess_bulk), min(circ_tbl$ess_tail),
                  max(tbl$rhat), min(tbl$ess_bulk), min(tbl$ess_tail), pass))
  list(
    summary = tibble(
      model = label, divergences = n_div, max_treedepth = max_td,
      n_params = nrow(tbl), n_circ = nrow(circ_tbl), n_failed = nrow(bad),
      worst_circ_rhat = round(max(circ_tbl$rhat), 4),
      min_circ_ess_bulk = round(min(circ_tbl$ess_bulk), 1),
      min_circ_ess_tail = round(min(circ_tbl$ess_tail), 1),
      worst_rhat = round(max(tbl$rhat), 4),
      min_ess_bulk = round(min(tbl$ess_bulk), 1),
      min_ess_tail = round(min(tbl$ess_tail), 1),
      gate_pass = pass
    ),
    params = tbl,
    failed = bad
  )
}

loo_or_load <- function(fit, name) {
  rds_path <- file.path(cache_dir, paste0("vr_unwrap_loo_", name, ".rds"))
  if (!FORCE_REFIT && file.exists(rds_path)) return(readRDS(rds_path))
  l <- loo(fit)
  saveRDS(l, rds_path)
  l
}

# Nested approximate PSIS Leave-One-Individual-Out (LOIO) CV
# Extends jgraving/unwrap::loo_group_marginal (PR #212) to integrate out animal
# direction b_i ~ N(0, sd_b), animal concentration a_i ~ N(0, sd_a), and nested
# session concentration u_s ~ N(0, sd_u) via OpenMP-parallel Gauss-Hermite
# quadrature, returning both full-animal and condition-stratified LOIO scores.
compile_loio_cpp <- function() {
  if (exists("group_marginal_ll_nested_omp", mode = "function")) return(invisible(NULL))
  cpp_code <- '
  // [[Rcpp::plugins(openmp)]]
  #include <Rcpp.h>
  #include <cmath>
  #include <vector>
  #include <algorithm>
  #ifdef _OPENMP
  #include <omp.h>
  #endif
  using namespace Rcpp;
  inline double softplus_d(double x) {
    return (x > 0.0) ? (x + std::log1p(std::exp(-x))) : std::log1p(std::exp(x));
  }
  inline double log_i0_d(double x) {
    double ax = std::fabs(x);
    if (ax <= 3.75) {
      double y = (ax / 3.75); y *= y;
      double p = 1.0 + y * (3.5156229 + y * (3.0899424 + y * (1.2067492 +
                 y * (0.2659732 + y * (0.0360768 + y * 0.0045813)))));
      return std::log(p);
    } else {
      double y = 3.75 / ax;
      double p = 0.39894228 + y * (0.01328592 + y * (0.00225319 + y * (-0.00157565 +
                 y * (0.00916281 + y * (-0.02057706 + y * (0.02635537 +
                 y * (-0.01647633 + y * 0.00392377)))))));
      return ax - 0.5 * std::log(ax) + std::log(p);
    }
  }
  // [[Rcpp::export]]
  List group_marginal_ll_nested_omp(
      const NumericVector& y, const IntegerVector& sess_code,
      const IntegerVector& sess_anim, const IntegerVector& cond_code,
      int G, int C, const NumericMatrix& mu, const NumericMatrix& eta,
      const NumericVector& sd_b, const NumericVector& sd_a, const NumericVector& sd_u,
      const NumericVector& zb, const NumericVector& lwb,
      const NumericVector& za, const NumericVector& lwa,
      const NumericVector& zu, const NumericVector& lwu, bool do_cond = true) {
    const int S = mu.nrow(), N = y.size(), K = sess_anim.size();
    const int nb = zb.size(), na = za.size(), nu = zu.size();
    const double LOG_2PI = std::log(2.0 * M_PI);
    std::vector<double> y_v(y.begin(), y.end());
    std::vector<int> cond_v(cond_code.begin(), cond_code.end());
    std::vector<double> sdb_v(sd_b.begin(), sd_b.end()), sda_v(sd_a.begin(), sd_a.end()), sdu_v(sd_u.begin(), sd_u.end());
    std::vector<double> zb_v(zb.begin(), zb.end()), lwb_v(lwb.begin(), lwb.end());
    std::vector<double> za_v(za.begin(), za.end()), lwa_v(lwa.begin(), lwa.end());
    std::vector<double> zu_v(zu.begin(), zu.end()), lwu_v(lwu.begin(), lwu.end());
    const double* mu_ptr = mu.begin(); const double* eta_ptr = eta.begin();
    std::vector<std::vector<int>> sess_trials(K), anim_sess(G);
    for (int i = 0; i < N; ++i) sess_trials[sess_code[i]].push_back(i);
    std::vector<std::vector<int>> sess_cond_cnt(K, std::vector<int>(C, 0));
    std::vector<std::vector<int>> anim_has_cond(G, std::vector<int>(C, 0));
    for (int k = 0; k < K; ++k) {
      if (!sess_trials[k].empty()) {
        int g = sess_anim[k]; anim_sess[g].push_back(k);
        for (int idx : sess_trials[k]) { int c = cond_v[idx]; sess_cond_cnt[k][c]++; anim_has_cond[g][c] = 1; }
      }
    }
    NumericMatrix out_full(S, G), out_cond(S, do_cond ? (G * C) : 1);
    std::fill(out_full.begin(), out_full.end(), NA_REAL);
    std::fill(out_cond.begin(), out_cond.end(), NA_REAL);
    double* full_ptr = out_full.begin(); double* cond_ptr = out_cond.begin();
    #pragma omp parallel
    {
      std::vector<double> cos_b(nb), sin_b(nb), norm_u(nu), C_u(nu), Sn_u(nu);
      std::vector<double> norm_uc(C * nu), C_uc(C * nu), Sn_uc(C * nu);
      std::vector<double> acc_ba(nb * na), acc_bac(C * nb * na), tmp_u(nu);
      std::vector<double> cr_buf, sr_buf, eta_buf; std::vector<int> c_buf;
      #pragma omp for schedule(static)
      for (int s = 0; s < S; ++s) {
        const double sdb = sdb_v[s], sda = sda_v[s], sdu = sdu_v[s];
        for (int j = 0; j < nb; ++j) { double b = sdb * zb_v[j]; cos_b[j] = std::cos(b); sin_b[j] = std::sin(b); }
        for (int g = 0; g < G; ++g) {
          const auto& s_list = anim_sess[g]; if (s_list.empty()) continue;
          std::fill(acc_ba.begin(), acc_ba.end(), 0.0);
          if (do_cond) std::fill(acc_bac.begin(), acc_bac.end(), 0.0);
          for (int sid : s_list) {
            const auto& trs = sess_trials[sid]; const int nt = (int)trs.size();
            cr_buf.resize(nt); sr_buf.resize(nt); eta_buf.resize(nt); c_buf.resize(nt);
            for (int t = 0; t < nt; ++t) {
              int idx = trs[t]; double r = y_v[idx] - mu_ptr[s + (size_t)idx * S];
              cr_buf[t] = std::cos(r); sr_buf[t] = std::sin(r); eta_buf[t] = eta_ptr[s + (size_t)idx * S]; c_buf[t] = cond_v[idx];
            }
            const double c2pi = nt * LOG_2PI;
            for (int q = 0; q < na; ++q) {
              const double aq = sda * za_v[q];
              if (do_cond) {
                for (int c = 0; c < C; ++c) {
                  double c2pi_c = sess_cond_cnt[sid][c] * LOG_2PI;
                  for (int r = 0; r < nu; ++r) { norm_uc[c * nu + r] = -c2pi_c; C_uc[c * nu + r] = 0.0; Sn_uc[c * nu + r] = 0.0; }
                }
              }
              for (int r = 0; r < nu; ++r) {
                const double shift = aq + sdu * zu_v[r]; double nrm = -c2pi, cc = 0.0, ss = 0.0;
                for (int t = 0; t < nt; ++t) {
                  double k = softplus_d(eta_buf[t] + shift), li0 = log_i0_d(k), kc = k * cr_buf[t], ks = k * sr_buf[t];
                  nrm -= li0; cc += kc; ss += ks;
                  if (do_cond) { int off = c_buf[t] * nu + r; norm_uc[off] -= li0; C_uc[off] += kc; Sn_uc[off] += ks; }
                }
                norm_u[r] = nrm; C_u[r] = cc; Sn_u[r] = ss;
              }
              for (int j = 0; j < nb; ++j) {
                double cb = cos_b[j], sb = sin_b[j], mx = -1e300;
                for (int r = 0; r < nu; ++r) { double val = norm_u[r] + C_u[r] * cb + Sn_u[r] * sb + lwu_v[r]; tmp_u[r] = val; if (val > mx) mx = val; }
                double sum_e = 0.0; for (int r = 0; r < nu; ++r) sum_e += std::exp(tmp_u[r] - mx);
                acc_ba[j * na + q] += mx + std::log(sum_e);
              }
              if (do_cond) {
                for (int c = 0; c < C; ++c) {
                  if (sess_cond_cnt[sid][c] == 0) continue;
                  int coff = c * nu, aoff = c * (nb * na);
                  for (int j = 0; j < nb; ++j) {
                    double cb = cos_b[j], sb = sin_b[j], mx = -1e300;
                    for (int r = 0; r < nu; ++r) { double val = norm_uc[coff + r] + C_uc[coff + r] * cb + Sn_uc[coff + r] * sb + lwu_v[r]; tmp_u[r] = val; if (val > mx) mx = val; }
                    double sum_e = 0.0; for (int r = 0; r < nu; ++r) sum_e += std::exp(tmp_u[r] - mx);
                    acc_bac[aoff + j * na + q] += mx + std::log(sum_e);
                  }
                }
              }
            }
          }
          double mx_ba = -1e300;
          for (int j = 0; j < nb; ++j) for (int q = 0; q < na; ++q) { double val = acc_ba[j * na + q] + lwb_v[j] + lwa_v[q]; acc_ba[j * na + q] = val; if (val > mx_ba) mx_ba = val; }
          double sum_ba = 0.0; for (int idx = 0; idx < nb * na; ++idx) sum_ba += std::exp(acc_ba[idx] - mx_ba);
          full_ptr[s + (size_t)g * S] = mx_ba + std::log(sum_ba);
          if (do_cond) {
            for (int c = 0; c < C; ++c) {
              if (!anim_has_cond[g][c]) continue;
              int aoff = c * (nb * na); double mx_c = -1e300;
              for (int j = 0; j < nb; ++j) for (int q = 0; q < na; ++q) { double val = acc_bac[aoff + j * na + q] + lwb_v[j] + lwa_v[q]; acc_bac[aoff + j * na + q] = val; if (val > mx_c) mx_c = val; }
              double sum_c = 0.0; for (int idx = 0; idx < nb * na; ++idx) sum_c += std::exp(acc_bac[aoff + idx] - mx_c);
              cond_ptr[s + (size_t)(c * G + g) * S] = mx_c + std::log(sum_c);
            }
          }
        }
      }
    }
    return List::create(_["ll_full"] = out_full, _["ll_cond"] = out_cond);
  }'
  Rcpp::sourceCpp(code = cpp_code)
}

compute_loio_fit <- function(fit, y_col, df_qc, label, n_b = 21L, n_a = 13L, n_u = 13L) {
  compile_loio_cpp()
  dat <- fit$data
  y <- as.numeric(dat[[y_col]])
  stopifnot(nrow(dat) == nrow(df_qc), identical(as.character(dat$animal_id), as.character(df_qc$animal_id)))
  anim_labels <- sort(unique(as.character(dat$animal_id)))
  sess_labels <- sort(unique(as.character(dat$session_id)))
  anim_code <- match(as.character(dat$animal_id), anim_labels) - 1L
  sess_code <- match(as.character(dat$session_id), sess_labels) - 1L
  cond_code <- match(as.character(df_qc$condition), COND_LEVELS) - 1L
  sess_anim <- anim_code[match(sess_labels, as.character(dat$session_id))]
  gh_b <- gauss_hermite_normal(n_b); gh_a <- gauss_hermite_normal(n_a); gh_u <- gauss_hermite_normal(n_u)

  mu  <- posterior_linpred(fit, dpar = "mu", re_formula = NA, transform = FALSE)
  eta <- posterior_linpred(fit, dpar = "kappa", re_formula = NA, transform = FALSE)
  draws <- posterior::as_draws_df(fit)
  ll_res <- group_marginal_ll_nested_omp(
    y = y, sess_code = as.integer(sess_code), sess_anim = as.integer(sess_anim),
    cond_code = as.integer(cond_code), G = length(anim_labels), C = length(COND_LEVELS),
    mu = mu, eta = eta,
    sd_b = as.numeric(draws[["sd_animal_id__Intercept"]]),
    sd_a = as.numeric(draws[["sd_animal_id__kappa_Intercept"]]),
    sd_u = as.numeric(draws[["sd_session_id__kappa_Intercept"]]),
    zb = gh_b$z, lwb = gh_b$logw, za = gh_a$z, lwa = gh_a$logw, zu = gh_u$z, lwu = gh_u$logw,
    do_cond = TRUE
  )
  ll <- ll_res$ll_full; colnames(ll) <- anim_labels
  r_eff <- loo::relative_eff(exp(ll), chain_id = as.integer(draws[[".chain"]]))
  l_obj <- loo::loo(ll, r_eff = r_eff)
  log_w <- weights(loo::psis(-ll, r_eff = r_eff), normalize = TRUE, log = TRUE)
  elpd_i <- l_obj$pointwise[, "elpd_loo"]; names(elpd_i) <- anim_labels
  pk <- l_obj$diagnostics$pareto_k; names(pk) <- anim_labels
  G <- length(anim_labels)
  elpd_ic <- matrix(NA_real_, nrow = G, ncol = length(COND_LEVELS), dimnames = list(anim_labels, COND_LEVELS))
  for (ci in seq_along(COND_LEVELS)) {
    for (gi in seq_len(G)) {
      ll_cg <- ll_res$ll_cond[, (ci - 1L) * G + gi]
      if (all(is.finite(ll_cg))) {
        v <- log_w[, gi] + ll_cg; m <- max(v); elpd_ic[gi, ci] <- m + log(sum(exp(v - m)))
      }
    }
  }
  list(model = label, elpd_i = elpd_i, elpd_ic = elpd_ic, elpd = sum(elpd_i),
       se = sqrt(G * stats::var(elpd_i)), pareto_k = pk, groups = anim_labels,
       exact = rep(FALSE, G), threshold = 0.7, needs_refit = anim_labels[pk > 0.7],
       log_lik = ll, loo = l_obj)
}

compare_group_loo <- function(results) {
  best <- names(results)[which.max(vapply(results, function(r) r$elpd, 0))]
  out <- purrr::map_dfr(names(results), function(nm) {
    r <- results[[nm]]
    stopifnot(identical(r$groups, results[[best]]$groups))
    d <- r$elpd_i - results[[best]]$elpd_i
    tibble(
      model = nm, elpd_loio = r$elpd, se_loio = r$se, delta_elpd = sum(d),
      se_delta = if (nm == best) 0 else sqrt(length(d) * stats::var(d)),
      pareto_k_max = max(r$pareto_k), n_k_gt_07 = sum(r$pareto_k > r$threshold),
      n_exact = sum(r$exact)
    )
  })
  out |> arrange(desc(elpd_loio))
}

# ── 6. Posterior Predictive Checks & Posterior Contrasts ──────────────────────

run_ppc <- function(fit, y_obs, df, model_label, file_stem, n_draws = N_PPC_DRAWS) {
  set.seed(SEED + 500L)
  draw_ids <- round(seq(1, brms::ndraws(fit), length.out = n_draws))
  mu_mat  <- mod_circular(posterior_linpred(fit, draw_ids = draw_ids, dpar = "mu", transform = FALSE))
  kap_mat <- posterior_linpred(fit, draw_ids = draw_ids, dpar = "kappa", transform = TRUE)
  yrep    <- matrix(rvonmises_vec(as.numeric(mu_mat), as.numeric(kap_mat)),
                    nrow = n_draws, ncol = ncol(mu_mat))

  cond_ppc <- purrr::map_dfr(COND_LEVELS, function(c_nm) {
    ii <- which(df$condition == c_nm)
    obs_mu <- circ_mean(y_obs[ii]); obs_R <- resultant(y_obs[ii])
    rep_mu <- apply(yrep[, ii, drop = FALSE], 1, circ_mean)
    rep_R  <- apply(yrep[, ii, drop = FALSE], 1, resultant)
    iv_mu  <- interval_row(rep_mu, angular = TRUE, prob = 0.90)
    iv_R   <- interval_row(rep_R,  angular = FALSE, prob = 0.90)
    obs_mu_u_rad <- iv_mu["mean"] + mod_circular(obs_mu - iv_mu["mean"])
    tibble(
      condition = c_nm, n = length(ii),
      obs_mu_deg = obs_mu * 180 / pi, obs_mu_u = obs_mu_u_rad * 180 / pi,
      rep_mu_deg = iv_mu["mean"] * 180 / pi, rep_mu_lo = iv_mu["low"] * 180 / pi, rep_mu_hi = iv_mu["high"] * 180 / pi,
      in_mu_90 = (obs_mu_u_rad >= iv_mu["low"]) && (obs_mu_u_rad <= iv_mu["high"]),
      obs_R = obs_R, rep_R_mean = iv_R["mean"], rep_R_lo = iv_R["low"], rep_R_hi = iv_R["high"],
      in_R_90 = (obs_R >= iv_R["low"]) && (obs_R <= iv_R["high"])
    )
  }) |> mutate(condition = factor(condition, levels = COND_LEVELS))

  anim_levels <- df |> dplyr::count(animal_id, sort = TRUE) |> pull(animal_id) |> as.character()
  anim_ppc <- purrr::map_dfr(anim_levels, function(aid) {
    ii <- which(as.character(df$animal_id) == aid)
    obs_mu <- circ_mean(y_obs[ii]); obs_R <- resultant(y_obs[ii])
    rep_mu <- apply(yrep[, ii, drop = FALSE], 1, circ_mean)
    rep_R  <- apply(yrep[, ii, drop = FALSE], 1, resultant)
    iv_mu  <- interval_row(rep_mu, angular = TRUE, prob = 0.90)
    iv_R   <- interval_row(rep_R,  angular = FALSE, prob = 0.90)
    obs_mu_u_rad <- iv_mu["mean"] + mod_circular(obs_mu - iv_mu["mean"])
    tibble(
      animal_id = aid, n = length(ii),
      obs_mu_deg = obs_mu * 180 / pi, obs_mu_u = obs_mu_u_rad * 180 / pi,
      rep_mu_deg = iv_mu["mean"] * 180 / pi, rep_mu_lo = iv_mu["low"] * 180 / pi, rep_mu_hi = iv_mu["high"] * 180 / pi,
      in_mu_90 = (obs_mu_u_rad >= iv_mu["low"]) && (obs_mu_u_rad <= iv_mu["high"]),
      obs_R = obs_R, rep_R_mean = iv_R["mean"], rep_R_lo = iv_R["low"], rep_R_hi = iv_R["high"],
      in_R_90 = (obs_R >= iv_R["low"]) && (obs_R <= iv_R["high"])
    )
  }) |> mutate(animal_id = factor(animal_id, levels = rev(anim_levels)))

  pA <- ggplot(cond_ppc, aes(condition)) +
    geom_errorbar(aes(ymin = rep_R_lo, ymax = rep_R_hi), width = 0.22, colour = BLUE, linewidth = 0.6) +
    geom_point(aes(y = rep_R_mean), colour = BLUE, size = 2.2) +
    geom_point(aes(y = obs_R), shape = 21, fill = "white", colour = DATA, stroke = 0.9, size = 2.4) +
    scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.1))) +
    labs(title = "A. Mean resultant length by condition", x = NULL, y = "Resultant length (R)") +
    theme_unwrap(base_size = 8.5)

  pB <- ggplot(cond_ppc, aes(condition)) +
    geom_hline(yintercept = 0, colour = RULE, linetype = "dashed", linewidth = 0.4) +
    geom_errorbar(aes(ymin = rep_mu_lo, ymax = rep_mu_hi), width = 0.22, colour = BLUE, linewidth = 0.6) +
    geom_point(aes(y = rep_mu_deg), colour = BLUE, size = 2.2) +
    geom_point(aes(y = obs_mu_u), shape = 21, fill = "white", colour = DATA, stroke = 0.9, size = 2.4) +
    labs(title = "B. Circular mean direction by condition", x = NULL, y = "Mean direction (deg)") +
    theme_unwrap(base_size = 8.5)

  pC <- ggplot(anim_ppc, aes(y = animal_id)) +
    geom_errorbar(aes(xmin = rep_R_lo, xmax = rep_R_hi), orientation = "y", width = 0.3, colour = BLUE, linewidth = 0.5) +
    geom_point(aes(x = rep_R_mean), colour = BLUE, size = 1.8) +
    geom_point(aes(x = obs_R), shape = 21, fill = "white", colour = DATA, stroke = 0.8, size = 2.0) +
    labs(title = "C. Per-animal resultant length", x = "Resultant length (R)", y = "Animal ID") +
    theme_unwrap(base_size = 8)

  pD <- ggplot(anim_ppc, aes(y = animal_id)) +
    geom_vline(xintercept = 0, colour = RULE, linetype = "dashed", linewidth = 0.4) +
    geom_errorbar(aes(xmin = rep_mu_lo, xmax = rep_mu_hi), orientation = "y", width = 0.3, colour = BLUE, linewidth = 0.5) +
    geom_point(aes(x = rep_mu_deg), colour = BLUE, size = 1.8) +
    geom_point(aes(x = obs_mu_u), shape = 21, fill = "white", colour = DATA, stroke = 0.8, size = 2.0) +
    labs(title = "D. Per-animal circular mean", x = "Mean direction (deg)", y = NULL) +
    theme_unwrap(base_size = 8)

  fig <- ((pA | pB) / (pC | pD)) + plot_layout(heights = c(1, 1.8)) +
    plot_annotation(
      title = paste0("Posterior predictive checks — ", model_label),
      subtitle = sprintf("Blue: posterior predictive mean & 90%% HDI (%d replicated datasets). Open circles: observed.", n_draws),
      theme = theme(plot.title = element_text(face = "bold", size = 11, family = "Arial", colour = INK),
                    plot.subtitle = element_text(size = 8.5, family = "Arial", colour = MUTED))
    )
  save_fig(fig, file_stem, 10.5, 8.5)
  message(sprintf("PPC [%s] 90%% HDI coverage -> Cond R: %d/8, Cond mu: %d/8 | Anim R: %d/%d, Anim mu: %d/%d",
                  model_label, sum(cond_ppc$in_R_90), sum(cond_ppc$in_mu_90),
                  sum(anim_ppc$in_R_90), nrow(anim_ppc), sum(anim_ppc$in_mu_90), nrow(anim_ppc)))
  list(cond = cond_ppc, anim = anim_ppc)
}

summarise_posteriors <- function(fit, df_qc, label) {
  cond_grid <- tibble(
    condition = factor(COND_LEVELS, levels = COND_LEVELS),
    landscape = c(0L, 1L, 0L, 0L, 1L, 1L, 0L, 1L),
    stars     = c(0L, 0L, 1L, 0L, 1L, 0L, 1L, 1L),
    milkyway  = c(0L, 0L, 0L, 1L, 0L, 1L, 1L, 1L),
    L_c = landscape - 0.5, S_c = stars - 0.5, M_c = milkyway - 0.5,
    vr_c = 0, trial_order_z = 0, tod_sin1 = 0, tod_cos1 = 0
  )

  kap_draws <- posterior_linpred(fit, newdata = cond_grid, re_formula = NA, dpar = "kappa", transform = TRUE)
  R_draws   <- A1_safe(kap_draws)
  mu_draws  <- mod_circular(posterior_linpred(fit, newdata = cond_grid, re_formula = NA, dpar = "mu", transform = FALSE))
  colnames(kap_draws) <- colnames(R_draws) <- colnames(mu_draws) <- COND_LEVELS

  cond_tbl <- purrr::map_dfr(seq_along(COND_LEVELS), function(j) {
    ik <- interval_row(kap_draws[, j], FALSE, 0.90)
    ir <- interval_row(R_draws[, j],   FALSE, 0.90)
    im <- interval_row(mu_draws[, j],  TRUE,  0.90)
    tibble(
      model = label, condition = COND_LEVELS[j],
      landscape = cond_grid$landscape[j], stars = cond_grid$stars[j], milkyway = cond_grid$milkyway[j],
      kappa_mean = ik["mean"], kappa_lo90 = ik["low"], kappa_hi90 = ik["high"],
      R_mean     = ir["mean"], R_lo90     = ir["low"], R_hi90     = ir["high"],
      mu_deg     = im["mean"] * 180 / pi, mu_lo90 = im["low"] * 180 / pi, mu_hi90 = im["high"] * 180 / pi
    )
  })

  contrast_pairs <- list(
    "L - None" = c("L", "None"), "S - None" = c("S", "None"), "M - None" = c("M", "None"),
    "LSM - None" = c("LSM", "None"), "SM - S" = c("SM", "S"), "LSM - SM" = c("LSM", "SM"),
    "LS - S" = c("LS", "S"), "LSM - LS" = c("LSM", "LS"), "LSM - S" = c("LSM", "S"),
    "LS - L" = c("LS", "L"), "LM - L" = c("LM", "L"), "LM - M" = c("LM", "M"), "SM - M" = c("SM", "M")
  )
  contrast_tbl <- purrr::imap_dfr(contrast_pairs, function(pair, nm) {
    dk <- kap_draws[, pair[1]] - kap_draws[, pair[2]]
    dr <- R_draws[, pair[1]]   - R_draws[, pair[2]]
    dm <- mod_circular(mu_draws[, pair[1]] - mu_draws[, pair[2]])
    ik <- interval_row(dk, FALSE, 0.90); ir <- interval_row(dr, FALSE, 0.90); im <- interval_row(dm, TRUE, 0.90)
    tibble(
      model = label, contrast = nm,
      dkappa = ik["mean"], dkappa_lo90 = ik["low"], dkappa_hi90 = ik["high"], p_dk_gt0 = mean(dk > 0),
      dR = ir["mean"], dR_lo90 = ir["low"], dR_hi90 = ir["high"],
      dmu_deg = im["mean"] * 180 / pi, dmu_lo90 = im["low"] * 180 / pi, dmu_hi90 = im["high"] * 180 / pi
    )
  })

  int_draws <- list(
    "L x S (avg M)"     = 0.5 * ((kap_draws[,"LS"] - kap_draws[,"S"]) - (kap_draws[,"L"] - kap_draws[,"None"])) +
                          0.5 * ((kap_draws[,"LSM"] - kap_draws[,"SM"]) - (kap_draws[,"LM"] - kap_draws[,"M"])),
    "L x M (avg S)"     = 0.5 * ((kap_draws[,"LM"] - kap_draws[,"M"]) - (kap_draws[,"L"] - kap_draws[,"None"])) +
                          0.5 * ((kap_draws[,"LSM"] - kap_draws[,"SM"]) - (kap_draws[,"LS"] - kap_draws[,"S"])),
    "S x M (avg L)"     = 0.5 * ((kap_draws[,"SM"] - kap_draws[,"M"]) - (kap_draws[,"S"] - kap_draws[,"None"])) +
                          0.5 * ((kap_draws[,"LSM"] - kap_draws[,"LM"]) - (kap_draws[,"LS"] - kap_draws[,"L"])),
    "L x S x M (3-way)" = ((kap_draws[,"LSM"] - kap_draws[,"SM"]) - (kap_draws[,"LM"] - kap_draws[,"M"])) -
                          ((kap_draws[,"LS"]  - kap_draws[,"S"])  - (kap_draws[,"L"]  - kap_draws[,"None"]))
  )
  inter_tbl <- purrr::imap_dfr(int_draws, function(v, nm) {
    iv <- interval_row(v, FALSE, 0.90)
    tibble(model = label, interaction = nm, dkappa = iv["mean"], lo90 = iv["low"], hi90 = iv["high"], p_gt0 = mean(v > 0))
  })

  anim_ref <- tibble(
    animal_id = factor(levels(df_qc$animal_id), levels = levels(df_qc$animal_id)),
    L_c = 0, S_c = 0, M_c = 0, vr_c = 0, landscape = 0L, stars = 1L, milkyway = 0L,
    trial_order_z = 0, tod_sin1 = 0, tod_cos1 = 0
  )
  mu_a <- mod_circular(posterior_linpred(fit, newdata = anim_ref, re_formula = ~(1 | animal_id),
                                         dpar = "mu", transform = FALSE))
  anim_counts <- df_qc |> dplyr::count(animal_id, name = "n_qc")
  anim_tbl <- purrr::map_dfr(seq_len(nrow(anim_ref)), function(i) {
    im <- interval_row(mu_a[, i], TRUE, 0.90)
    tibble(model = label, animal_id = as.character(anim_ref$animal_id[i]),
           mu_deg = im["mean"] * 180 / pi, mu_lo90 = im["low"] * 180 / pi, mu_hi90 = im["high"] * 180 / pi)
  }) |> left_join(anim_counts, by = "animal_id")

  r_bet <- Mod(rowMeans(exp(1i * mu_a)))
  align <- list(R_between = interval_row(r_bet, FALSE, 0.90),
                kappa_mu_equiv = interval_row(vapply(r_bet, safe_inverse_A1, numeric(1)), FALSE, 0.90))

  list(cond = cond_tbl, contrasts = contrast_tbl, interactions = inter_tbl,
       animals = anim_tbl, alignment = align)
}

# ── 7. Main Execution Pipeline ────────────────────────────────────────────────

run_vr_unwrap_pipeline <- function() {
  env_tbl <- record_environment()

  if (!file.exists(input_rds)) stop("Missing input RDS: ", input_rds)
  raw_trials <- readRDS(input_rds)

  cue_all <- prepare_vr_cue_data(raw_trials, "mean_hdg_b5", apply_qc = FALSE)
  df_qc   <- prepare_vr_cue_data(raw_trials, "mean_hdg_b5", apply_qc = TRUE)
  verify_raw_angle_convention(df_qc)
  design  <- build_design_tables(cue_all, df_qc)
  plot_raw_data_figures(cue_all, df_qc)
  run_prior_predictive(df_qc)

  # Model formulas
  form_B_full <- bf(
    y_ret ~ 0 + Intercept + L_c * S_c * M_c + vr_c + (1 | animal_id),
    kappa ~ 0 + Intercept + landscape * stars * milkyway + trial_order_z + vr_c +
      (1 | animal_id) + (1 | session_id),
    family = unwrap_von_mises
  )
  form_B_main <- bf(
    y_ret ~ 0 + Intercept + L_c + S_c + M_c + vr_c + (1 | animal_id),
    kappa ~ 0 + Intercept + landscape + stars + milkyway + trial_order_z + vr_c +
      (1 | animal_id) + (1 | session_id),
    family = unwrap_von_mises
  )
  form_B_rslope <- bf(
    y_ret ~ 0 + Intercept + L_c * S_c * M_c + vr_c + (1 | animal_id),
    kappa ~ 0 + Intercept + landscape * stars * milkyway + trial_order_z + vr_c +
      (1 + landscape + stars + milkyway || animal_id) + (1 | session_id),
    family = unwrap_von_mises
  )
  form_B_tod <- bf(
    y_ret ~ 0 + Intercept + L_c * S_c * M_c + vr_c + (1 | animal_id),
    kappa ~ 0 + Intercept + landscape * stars * milkyway + trial_order_z + vr_c +
      tod_sin1 + tod_cos1 + (1 | animal_id) + (1 | session_id),
    family = unwrap_von_mises
  )
  form_B_base <- bf(
    y_ret ~ 0 + Intercept + vr_c + (1 | animal_id),
    kappa ~ 0 + Intercept + trial_order_z + vr_c + (1 | animal_id) + (1 | session_id),
    family = unwrap_von_mises
  )
  form_A_simp <- bf(
    y_world ~ 0 + Intercept + (1 | animal_id),
    kappa ~ 0 + Intercept + landscape * stars * milkyway + trial_order_z + vr_c +
      (1 | animal_id) + (1 | session_id),
    family = unwrap_von_mises
  )
  form_A_base <- bf(
    y_world ~ 0 + Intercept + (1 | animal_id),
    kappa ~ 0 + Intercept + trial_order_z + vr_c + (1 | animal_id) + (1 | session_id),
    family = unwrap_von_mises
  )
  form_A_axial <- bf(
    y_axial ~ 0 + Intercept + (1 | animal_id),
    kappa ~ 0 + Intercept + landscape * stars * milkyway + trial_order_z + vr_c +
      (1 | animal_id) + (1 | session_id),
    family = unwrap_von_mises
  )

  # Fit core model suite (including no-treatment baselines at adapt_delta = 0.95)
  fit_B_full    <- fit_or_load_brm("B_full",      form_B_full,   df_qc, "y_ret",   priors_B,      ADAPT_DELTA, 0L)
  fit_B_main95  <- fit_or_load_brm("B_main_ad95", form_B_main,   df_qc, "y_ret",   priors_B,      0.95,        11L)
  fit_B_rslope  <- fit_or_load_brm("B_rslope",    form_B_rslope, df_qc, "y_ret",   priors_B,      ADAPT_DELTA, 40L)
  fit_B_tod     <- fit_or_load_brm("B_tod",       form_B_tod,    df_qc, "y_ret",   priors_B,      ADAPT_DELTA, 12L)
  fit_B_base95  <- fit_or_load_brm("B_base_ad95", form_B_base,   df_qc, "y_ret",   priors_B_base, 0.95,        151L)
  fit_A_simp    <- fit_or_load_brm("A_simp",      form_A_simp,   df_qc, "y_world", priors_A_simp, ADAPT_DELTA, 20L)
  fit_A_base95  <- fit_or_load_brm("A_base_ad95", form_A_base,   df_qc, "y_world", priors_A_base, 0.95,        152L)
  fit_A_axial   <- fit_or_load_brm("A_axial",     form_A_axial,  df_qc, "y_axial", priors_A_simp, ADAPT_DELTA, 30L)

  # Check all hard gates (harmonic circular_rhat + circular ESS across all b_, sd_, r_*)
  diag_list <- list(
    B_full      = check_gates(fit_B_full,   "B_full"),
    B_main_ad95 = check_gates(fit_B_main95, "B_main_ad95"),
    B_rslope    = check_gates(fit_B_rslope, "B_rslope"),
    B_tod       = check_gates(fit_B_tod,    "B_tod"),
    B_base_ad95 = check_gates(fit_B_base95, "B_base_ad95"),
    A_simp      = check_gates(fit_A_simp,   "A_simp"),
    A_base_ad95 = check_gates(fit_A_base95, "A_base_ad95"),
    A_axial     = check_gates(fit_A_axial,  "A_axial")
  )
  diag_tbl <- purrr::map_dfr(diag_list, "summary")
  readr::write_csv(diag_tbl, file.path(table_dir, "02_mcmc_diagnostics.csv"))

  # Trial-level PSIS-LOO comparison (gate-passing models + no-cue baselines)
  loos <- list(
    B_full      = loo_or_load(fit_B_full,   "B_full"),
    B_main_ad95 = loo_or_load(fit_B_main95, "B_main_ad95"),
    B_tod       = loo_or_load(fit_B_tod,    "B_tod"),
    B_base_ad95 = loo_or_load(fit_B_base95, "B_base_ad95"),
    A_simp      = loo_or_load(fit_A_simp,   "A_simp"),
    A_base_ad95 = loo_or_load(fit_A_base95, "A_base_ad95")
  )
  loo_raw <- loo::loo_compare(loos)
  loo_df  <- if (is.data.frame(loo_raw)) {
    as_tibble(loo_raw)
  } else {
    as_tibble(as.data.frame(loo_raw), rownames = "model")
  }
  loo_cmp <- loo_df |>
    select(model, elpd_diff, se_diff) |>
    left_join(
      purrr::imap_dfr(loos, function(l, nm) {
        k <- l$diagnostics$pareto_k
        tibble(model = nm, elpd_loo = l$estimates["elpd_loo", "Estimate"],
               se_elpd = l$estimates["elpd_loo", "SE"],
               p_loo = l$estimates["p_loo", "Estimate"],
               n_k_gt_07 = sum(k > 0.7), n_k_gt_10 = sum(k > 1.0))
      }),
      by = "model"
    )
  readr::write_csv(loo_cmp, file.path(table_dir, "03_loo_comparison.csv"))

  # Nested Individual-level PSIS-LOIO CV + treatment-stratified paired ELPD
  loio_cache <- file.path(cache_dir, "vr_unwrap_loio_results.rds")
  loio_results <- if (!FORCE_REFIT && file.exists(loio_cache)) {
    message("Loading cached nested PSIS-LOIO results: ", loio_cache)
    readRDS(loio_cache)
  } else {
    res <- list(
      B_full      = compute_loio_fit(fit_B_full,   "y_ret",   df_qc, "B_full"),
      B_main_ad95 = compute_loio_fit(fit_B_main95, "y_ret",   df_qc, "B_main_ad95"),
      B_tod       = compute_loio_fit(fit_B_tod,    "y_ret",   df_qc, "B_tod"),
      B_base_ad95 = compute_loio_fit(fit_B_base95, "y_ret",   df_qc, "B_base_ad95"),
      A_simp      = compute_loio_fit(fit_A_simp,   "y_world", df_qc, "A_simp"),
      A_base_ad95 = compute_loio_fit(fit_A_base95, "y_world", df_qc, "A_base_ad95")
    )
    saveRDS(res, loio_cache)
    res
  }
  loio_cmp <- compare_group_loo(loio_results)
  readr::write_csv(loio_cmp, file.path(table_dir, "03b_loio_comparison.csv"))

  pair_diff <- function(ra, rb, label) {
    d <- ra$elpd_i - rb$elpd_i
    tibble(comparison = label, delta_elpd = sum(d), se_delta = sqrt(length(d) * stats::var(d)),
           z_score = sum(d) / sqrt(length(d) * stats::var(d)),
           n_anim_better = sum(d > 0), n_anim_total = length(d))
  }
  loio_pair <- bind_rows(
    pair_diff(loio_results$B_full,      loio_results$B_base_ad95, "LOIO: B_full - B_base (cues vs no-cue)"),
    pair_diff(loio_results$B_main_ad95, loio_results$B_base_ad95, "LOIO: B_main_ad95 - B_base (main cues vs no-cue)"),
    pair_diff(loio_results$B_full,      loio_results$B_main_ad95, "LOIO: B_full - B_main_ad95 (interactions vs main)"),
    pair_diff(loio_results$B_tod,       loio_results$B_full,      "LOIO: B_tod - B_full (time-of-day)"),
    pair_diff(loio_results$A_simp,      loio_results$A_base_ad95, "LOIO: A_simp - A_base (world cues vs no-cue)"),
    pair_diff(loio_results$B_full,      loio_results$A_simp,      "LOIO: B_full - A_simp (retention vs world-frame)"),
    pair_diff(loio_results$B_base_ad95, loio_results$A_base_ad95, "LOIO: B_base - A_base (baseline retention vs world)")
  )
  readr::write_csv(loio_pair, file.path(table_dir, "03c_loio_paired_contrasts.csv"))

  strat_trial_loo <- function(la, lb, label) {
    d <- la$pointwise[, "elpd_loo"] - lb$pointwise[, "elpd_loo"]
    df_tmp <- tibble(condition = df_qc$condition, animal_id = df_qc$animal_id, d = d)
    anim_agg <- df_tmp |> group_by(condition, animal_id) |> summarise(d_anim = sum(d), .groups = "drop") |>
      group_by(condition) |> summarise(n_anim = n(), se_anim_clust = sqrt(n() * stats::var(d_anim)),
                                       n_anim_better = sum(d_anim > 0), .groups = "drop")
    df_tmp |> group_by(condition) |>
      summarise(comparison = label, level = "Trial PSIS-LOO", n_trials = n(),
                delta_elpd = sum(d), se_delta = sqrt(n() * stats::var(d)),
                mean_delta_per_trial = mean(d), .groups = "drop") |>
      left_join(anim_agg, by = "condition") |>
      mutate(z_score = delta_elpd / se_delta, z_anim_clust = delta_elpd / se_anim_clust)
  }
  strat_loio <- function(ra, rb, label) {
    purrr::map_dfr(COND_LEVELS, function(c_nm) {
      va <- ra$elpd_ic[, c_nm]; vb <- rb$elpd_ic[, c_nm]; ok <- is.finite(va) & is.finite(vb); d <- va[ok] - vb[ok]
      n_tr <- sum(df_qc$condition == c_nm)
      tibble(condition = factor(c_nm, levels = COND_LEVELS), comparison = label, level = "Individual PSIS-LOIO",
             n_trials = n_tr, delta_elpd = sum(d), se_delta = sqrt(length(d) * stats::var(d)),
             mean_delta_per_trial = sum(d) / n_tr, n_anim = length(d),
             se_anim_clust = sqrt(length(d) * stats::var(d)), n_anim_better = sum(d > 0),
             z_score = sum(d) / sqrt(length(d) * stats::var(d)), z_anim_clust = sum(d) / sqrt(length(d) * stats::var(d)))
    })
  }
  strat_tbl <- bind_rows(
    strat_trial_loo(loos$B_full,      loos$B_base_ad95, "B_full - B_base"),
    strat_trial_loo(loos$B_main_ad95, loos$B_base_ad95, "B_main_ad95 - B_base"),
    strat_trial_loo(loos$B_full,      loos$B_main_ad95, "B_full - B_main_ad95"),
    strat_trial_loo(loos$A_simp,      loos$A_base_ad95, "A_simp - A_base"),
    strat_loio(loio_results$B_full,      loio_results$B_base_ad95, "B_full - B_base"),
    strat_loio(loio_results$B_main_ad95, loio_results$B_base_ad95, "B_main_ad95 - B_base"),
    strat_loio(loio_results$B_full,      loio_results$B_main_ad95, "B_full - B_main_ad95"),
    strat_loio(loio_results$A_simp,      loio_results$A_base_ad95, "A_simp - A_base")
  )
  readr::write_csv(strat_tbl, file.path(table_dir, "03d_elpd_stratified_by_condition.csv"))

  # Figure 12: Paired pointwise overall, per-individual, and treatment-stratified ELPD
  overall_df <- bind_rows(
    tibble(
      comparison = c("B_main_ad95 - B_base", "B_full - B_base", "B_full - B_main_ad95", "A_simp - A_base"),
      level = "Trial PSIS-LOO",
      delta_elpd = c(
        sum(loos$B_main_ad95$pointwise[, "elpd_loo"] - loos$B_base_ad95$pointwise[, "elpd_loo"]),
        sum(loos$B_full$pointwise[, "elpd_loo"] - loos$B_base_ad95$pointwise[, "elpd_loo"]),
        sum(loos$B_full$pointwise[, "elpd_loo"] - loos$B_main_ad95$pointwise[, "elpd_loo"]),
        sum(loos$A_simp$pointwise[, "elpd_loo"] - loos$A_base_ad95$pointwise[, "elpd_loo"])
      ),
      se_delta = c(
        sqrt(nrow(df_qc) * var(loos$B_main_ad95$pointwise[, "elpd_loo"] - loos$B_base_ad95$pointwise[, "elpd_loo"])),
        sqrt(nrow(df_qc) * var(loos$B_full$pointwise[, "elpd_loo"] - loos$B_base_ad95$pointwise[, "elpd_loo"])),
        sqrt(nrow(df_qc) * var(loos$B_full$pointwise[, "elpd_loo"] - loos$B_main_ad95$pointwise[, "elpd_loo"])),
        sqrt(nrow(df_qc) * var(loos$A_simp$pointwise[, "elpd_loo"] - loos$A_base_ad95$pointwise[, "elpd_loo"]))
      )
    ),
    loio_pair |> filter(comparison %in% c(
      "LOIO: B_main_ad95 - B_base (main cues vs no-cue)", "LOIO: B_full - B_base (cues vs no-cue)",
      "LOIO: B_full - B_main_ad95 (interactions vs main)", "LOIO: A_simp - A_base (world cues vs no-cue)"
    )) |> mutate(
      comparison = recode(comparison,
        "LOIO: B_main_ad95 - B_base (main cues vs no-cue)" = "B_main_ad95 - B_base",
        "LOIO: B_full - B_base (cues vs no-cue)"           = "B_full - B_base",
        "LOIO: B_full - B_main_ad95 (interactions vs main)" = "B_full - B_main_ad95",
        "LOIO: A_simp - A_base (world cues vs no-cue)"     = "A_simp - A_base"
      ), level = "Individual PSIS-LOIO"
    ) |> select(comparison, level, delta_elpd, se_delta)
  ) |> mutate(
    comparison = factor(comparison, levels = rev(c("B_full - B_base", "B_main_ad95 - B_base", "B_full - B_main_ad95", "A_simp - A_base"))),
    level = factor(level, levels = c("Individual PSIS-LOIO", "Trial PSIS-LOO"))
  )
  pd12 <- position_dodge(width = 0.45)
  p12a <- ggplot(overall_df, aes(delta_elpd, comparison, colour = level)) +
    geom_vline(xintercept = 0, colour = RULE, linetype = "dashed", linewidth = 0.5) +
    geom_errorbar(aes(xmin = delta_elpd - 1.645 * se_delta, xmax = delta_elpd + 1.645 * se_delta),
                  orientation = "y", width = 0.2, position = pd12, linewidth = 0.65) +
    geom_point(position = pd12, size = 2.4) +
    scale_colour_manual(values = c("Individual PSIS-LOIO" = BLUE, "Trial PSIS-LOO" = AMBER), name = NULL) +
    labs(title = "A. Overall out-of-sample ELPD gain (treatment vs. no-cue baseline)",
         subtitle = "Points: ΔELPD; bars: ±1.645 SE (90% interval). Positive favors the first model.",
         x = expression(Delta * "ELPD"), y = NULL) +
    theme_unwrap(base_size = 8.8) + theme(legend.position = "bottom")
  ind_pair_df <- bind_rows(
    tibble(animal_id = loio_results$B_full$groups, d_i = as.numeric(loio_results$B_full$elpd_i - loio_results$B_base_ad95$elpd_i), comparison = "B_full - B_base"),
    tibble(animal_id = loio_results$B_main_ad95$groups, d_i = as.numeric(loio_results$B_main_ad95$elpd_i - loio_results$B_base_ad95$elpd_i), comparison = "B_main_ad95 - B_base")
  )
  anim_ord_d <- ind_pair_df |> filter(comparison == "B_full - B_base") |> arrange(d_i) |> pull(animal_id)
  p12_ind <- ind_pair_df |> mutate(animal_f = factor(animal_id, levels = anim_ord_d)) |>
    ggplot(aes(d_i, animal_f, colour = comparison)) +
    geom_vline(xintercept = 0, colour = RULE, linetype = "dashed", linewidth = 0.5) +
    geom_point(position = position_dodge(width = 0.4), size = 1.9, alpha = 0.9) +
    scale_colour_manual(values = c("B_full - B_base" = BLUE, "B_main_ad95 - B_base" = AMBER), name = NULL) +
    labs(title = "B. Per-individual paired LOIO ΔELPD (25 moths)",
         subtitle = "Each point is d_i = elpd_i(cues) − elpd_i(no-cue baseline) for one held-out moth.",
         x = expression("Individual paired " * Delta * "ELPD"[i]), y = "Animal ID") +
    theme_unwrap(base_size = 8.2) + theme(legend.position = "bottom")
  p12b <- strat_tbl |> mutate(
    comparison = factor(comparison, levels = c("B_full - B_base", "B_main_ad95 - B_base", "B_full - B_main_ad95", "A_simp - A_base")),
    level = factor(level, levels = c("Individual PSIS-LOIO", "Trial PSIS-LOO"))
  ) |> ggplot(aes(condition, delta_elpd, colour = level)) +
    geom_hline(yintercept = 0, colour = RULE, linetype = "dashed", linewidth = 0.45) +
    geom_errorbar(aes(ymin = delta_elpd - 1.645 * se_delta, ymax = delta_elpd + 1.645 * se_delta),
                  width = 0.22, position = pd12, linewidth = 0.55) +
    geom_point(position = pd12, size = 2.0) +
    facet_wrap(~comparison, scales = "free_y", ncol = 2) +
    scale_colour_manual(values = c("Individual PSIS-LOIO" = BLUE, "Trial PSIS-LOO" = AMBER), name = NULL) +
    labs(title = "C. Paired pointwise ELPD difference stratified by cue condition",
         subtitle = "Blue: held-out individual LOIO ΔELPD ± 1.645 SE (animal-paired); Amber: trial-level LOO ΔELPD ± 1.645 SE.",
         x = "Cue condition", y = expression("Paired " * Delta * "ELPD")) +
    theme_unwrap(base_size = 8.5) + theme(legend.position = "bottom")
  fig12 <- ((p12a | p12_ind) / p12b) + plot_layout(heights = c(1.15, 1.55)) +
    plot_annotation(
      title = "Model selection via paired pointwise PSIS-LOO and leave-one-individual-out (PSIS-LOIO) CV",
      subtitle = "Nested Gauss-Hermite integration over animal direction/concentration and session concentration random effects.",
      theme = theme(plot.title = element_text(face = "bold", size = 11, family = "Arial", colour = INK),
                    plot.subtitle = element_text(size = 8.5, family = "Arial", colour = MUTED))
    )
  save_fig(fig12, "12_elpd_loo_loio_comparison", 11, 9.0)

  # Hard gate enforcement: only interpret models that passed all gates
  stopifnot(diag_list$B_full$summary$gate_pass, diag_list$B_main_ad95$summary$gate_pass,
            diag_list$B_base_ad95$summary$gate_pass, diag_list$A_simp$summary$gate_pass,
            diag_list$A_base_ad95$summary$gate_pass)

  # Posterior predictive checks
  ppc_B <- run_ppc(fit_B_full, df_qc$y_ret,   df_qc, "Model B_full (Heading Retention, 2x2x2)", "06_ppc_model_B_retention")
  ppc_A <- run_ppc(fit_A_simp, df_qc$y_world, df_qc, "Model A_simp (World-Frame Heading, 2x2x2 kappa)", "07_ppc_model_A_world")

  # Posterior predictions, contrasts & figures
  res_B <- summarise_posteriors(fit_B_full, df_qc, "Model B_full (Heading Retention)")
  res_A <- summarise_posteriors(fit_A_simp, df_qc, "Model A_simp (World-Frame)")
  readr::write_csv(bind_rows(res_B$cond, res_A$cond),             file.path(table_dir, "04_predicted_conditions.csv"))
  readr::write_csv(bind_rows(res_B$contrasts, res_A$contrasts),   file.path(table_dir, "05_contrasts_kappa_mu.csv"))
  readr::write_csv(bind_rows(res_B$interactions, res_A$interactions), file.path(table_dir, "06_factorial_interactions.csv"))
  readr::write_csv(bind_rows(res_B$animals, res_A$animals),       file.path(table_dir, "07_animal_directions.csv"))

  # Result Figure 8: 2x2x2 Interaction Plot
  plot_2x2x2 <- function(cond_df, title_txt, y_var = "kappa") {
    d <- cond_df |> mutate(
      Stars_f     = factor(stars, levels = c(0, 1), labels = c("Stars OFF", "Stars ON")),
      Landscape_f = factor(landscape, levels = c(0, 1), labels = c("Landscape OFF", "Landscape ON")),
      MilkyWay_f  = factor(milkyway, levels = c(0, 1), labels = c("Milky Way OFF", "Milky Way ON")),
      est = if (y_var == "kappa") kappa_mean else R_mean,
      lo  = if (y_var == "kappa") kappa_lo90 else R_lo90,
      hi  = if (y_var == "kappa") kappa_hi90 else R_hi90
    )
    pd <- position_dodge(width = 0.25)
    ggplot(d, aes(Stars_f, est, colour = MilkyWay_f, group = MilkyWay_f)) +
      geom_line(position = pd, linewidth = 0.7) +
      geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.14, position = pd, linewidth = 0.55) +
      geom_point(position = pd, size = 2.4) +
      facet_wrap(~Landscape_f) +
      scale_colour_manual(values = c("Milky Way OFF" = BLUE, "Milky Way ON" = AMBER), name = NULL) +
      scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.12))) +
      labs(title = title_txt, x = NULL,
           y = if (y_var == "kappa") expression("Predicted concentration " * kappa) else expression("Predicted MRL " * R(kappa))) +
      theme_unwrap(base_size = 9) + theme(legend.position = "bottom")
  }

  p8 <- ((plot_2x2x2(res_B$cond, "A. Heading retention (Model B_full): κ", "kappa") |
          plot_2x2x2(res_B$cond, "B. Heading retention (Model B_full): R(κ)", "R")) /
         (plot_2x2x2(res_A$cond, "C. World-frame (Model A_simp, start-confounded): κ", "kappa") |
          plot_2x2x2(res_A$cond, "D. World-frame (Model A_simp, start-confounded): R(κ)", "R"))) +
    plot_layout(guides = "collect") +
    plot_annotation(
      title = "2 × 2 × 2 cue effects on directional concentration (posterior mean & 90% HDI)",
      subtitle = "Reference animal & session at mean trial order and rig midpoint.",
      theme = theme(plot.title = element_text(face = "bold", size = 11, family = "Arial", colour = INK),
                    plot.subtitle = element_text(size = 8.5, family = "Arial", colour = MUTED))
    ) & theme(legend.position = "bottom")
  save_fig(p8, "08_predicted_kappa_mrl_2x2x2", 10.5, 7.2)

  # Result Figure 9: Contrasts in kappa & mu
  key_c <- c("L - None", "S - None", "M - None", "LSM - None",
             "SM - S", "LS - S", "LSM - SM", "LSM - LS", "LSM - S")
  c_sub <- res_B$contrasts |> filter(contrast %in% key_c) |>
    mutate(contrast = factor(contrast, levels = rev(key_c)),
           sig_k = (dkappa_lo90 > 0) | (dkappa_hi90 < 0))

  p9a <- ggplot(c_sub, aes(dkappa, contrast, colour = sig_k)) +
    geom_vline(xintercept = 0, colour = RULE, linetype = "dashed", linewidth = 0.5) +
    geom_errorbar(aes(xmin = dkappa_lo90, xmax = dkappa_hi90), orientation = "y", width = 0.25, linewidth = 0.6) +
    geom_point(size = 2.3) +
    geom_text(aes(x = dkappa_hi90, label = sprintf(" P(>0)=%.2f", p_dk_gt0)), hjust = 0, size = 2.6, family = "Arial", colour = INK) +
    scale_colour_manual(values = c("FALSE" = GREY, "TRUE" = BLUE), guide = "none") +
    scale_x_continuous(expand = expansion(mult = c(0.05, 0.25))) +
    labs(title = "A. Concentration contrasts Δκ (Model B_full)", x = expression(Delta * kappa ~ "(90% HDI)"), y = NULL) +
    theme_unwrap(base_size = 9)

  p9b <- ggplot(c_sub, aes(dmu_deg, contrast)) +
    geom_vline(xintercept = 0, colour = RULE, linetype = "dashed", linewidth = 0.5) +
    geom_errorbar(aes(xmin = dmu_lo90, xmax = dmu_hi90), orientation = "y", width = 0.25, colour = AMBER, linewidth = 0.6) +
    geom_point(size = 2.3, colour = AMBER) +
    labs(title = "B. Wrapped mean-direction contrasts Δμ (Model B_full)", x = expression(Delta * mu ~ "(deg, 90% HDI)"), y = NULL) +
    theme_unwrap(base_size = 9)

  p9c <- res_B$interactions |> mutate(interaction = factor(interaction, levels = rev(interaction))) |>
    ggplot(aes(dkappa, interaction)) +
    geom_vline(xintercept = 0, colour = RULE, linetype = "dashed", linewidth = 0.5) +
    geom_errorbar(aes(xmin = lo90, xmax = hi90), orientation = "y", width = 0.25, colour = BLUE, linewidth = 0.6) +
    geom_point(size = 2.3, colour = BLUE) +
    geom_text(aes(x = hi90, label = sprintf(" P(>0)=%.2f", p_gt0)), hjust = 0, size = 2.6, family = "Arial", colour = INK) +
    scale_x_continuous(expand = expansion(mult = c(0.05, 0.25))) +
    labs(title = "C. Factorial interaction contrasts on predicted κ", x = expression("Difference-in-differences in " * kappa ~ "(90% HDI)"), y = NULL) +
    theme_unwrap(base_size = 9)

  p9 <- ((p9a | p9b) / p9c) + plot_layout(heights = c(1.6, 1)) +
    plot_annotation(title = "Cue contrasts in heading retention concentration (κ) and turning bias (μ)",
                    subtitle = "Computed per posterior draw from Model B_full (90% HDIs).",
                    theme = theme(plot.title = element_text(face = "bold", size = 11, family = "Arial", colour = INK),
                                  plot.subtitle = element_text(size = 8.5, family = "Arial", colour = MUTED)))
  save_fig(p9, "09_posterior_contrasts", 10.5, 7.2)

  # Result Figure 10: Per-animal directions
  anim_ord <- res_B$animals |> arrange(desc(n_qc)) |> pull(animal_id)
  p10a <- res_B$animals |> mutate(animal_f = factor(animal_id, levels = rev(anim_ord))) |>
    ggplot(aes(mu_deg, animal_f)) +
    geom_vline(xintercept = 0, colour = RULE, linetype = "dashed", linewidth = 0.5) +
    geom_errorbar(aes(xmin = mu_lo90, xmax = mu_hi90), orientation = "y", width = 0.3, colour = BLUE, linewidth = 0.55) +
    geom_point(aes(size = n_qc), colour = BLUE) +
    scale_size_continuous(range = c(1.4, 3.2), name = "QC trials") +
    labs(title = "A. Per-animal turning bias μ_ret (Model B_full)",
         subtitle = sprintf("Between-animal R = %.2f (90%% HDI %.2f–%.2f)",
                            res_B$alignment$R_between["mean"], res_B$alignment$R_between["low"], res_B$alignment$R_between["high"]),
         x = "Predicted mean turn from start (deg, 90% HDI)", y = "Animal ID") +
    theme_unwrap(base_size = 8.5)

  p10b <- res_A$animals |>
    mutate(animal_f = factor(animal_id, levels = rev(anim_ord)),
           mu_360 = mu_deg %% 360, lo_360 = mu_360 + (mu_lo90 - mu_deg), hi_360 = mu_360 + (mu_hi90 - mu_deg)) |>
    ggplot(aes(mu_360, animal_f)) +
    geom_vline(xintercept = 180, colour = AMBER, linetype = "dashed", linewidth = 0.5) +
    geom_errorbar(aes(xmin = lo_360, xmax = hi_360), orientation = "y", width = 0.3, colour = "#555555", linewidth = 0.55) +
    geom_point(aes(size = n_qc), colour = "#555555") +
    scale_size_continuous(range = c(1.4, 3.2), name = "QC trials") +
    scale_x_continuous(breaks = c(0, 90, 180, 270, 360), labels = c("0° N", "90° E", "180° S", "270° W", "360° N")) +
    labs(title = "B. Per-animal world-frame μ_world (Model A_simp)",
         subtitle = sprintf("Between-animal R = %.2f (90%% HDI %.2f–%.2f); note LSM start bias ~187°",
                            res_A$alignment$R_between["mean"], res_A$alignment$R_between["low"], res_A$alignment$R_between["high"]),
         x = "Predicted world-frame bearing (deg, 90% HDI)", y = NULL) +
    theme_unwrap(base_size = 8.5)

  p10 <- (p10a | p10b) + plot_layout(guides = "collect") & theme(legend.position = "bottom")
  save_fig(p10, "10_animal_directions_and_alignment", 11, 6.5)

  # Optional Sensitivity Suite (QC75, No-QC, burn-ins 0/10/15 s)
  sens_tbl <- NULL
  if (isTRUE(RUN_SENSITIVITY)) {
    sens_specs <- list(
      list(name = "B_qc75", label = "QC75 (fly >= 0.75)",  df = prepare_vr_cue_data(raw_trials, "mean_hdg_b5", 0.75, 2L, 20, TRUE),  off = 13L),
      list(name = "B_noqc", label = "No QC (all trials)",  df = prepare_vr_cue_data(raw_trials, "mean_hdg_b5", 0.00, 999L, 0, FALSE, drop_na_angles = TRUE), off = 14L),
      list(name = "B_b0",   label = "0 s burn-in",         df = prepare_vr_cue_data(raw_trials, "mean_hdg_b0", 0.90, 2L, 20, TRUE),  off = 15L),
      list(name = "B_b10",  label = "10 s burn-in",        df = prepare_vr_cue_data(raw_trials, "mean_hdg_b10", 0.90, 2L, 20, TRUE), off = 16L),
      list(name = "B_b15",  label = "15 s burn-in",        df = prepare_vr_cue_data(raw_trials, "mean_hdg_b15", 0.90, 2L, 20, TRUE), off = 17L)
    )
    sens_res <- purrr::map(sens_specs, function(sp) {
      f <- fit_or_load_brm(sp$name, form_B_full, sp$df, "y_ret", priors_B, ADAPT_DELTA, sp$off)
      dg <- check_gates(f, sp$name)
      ps <- if (isTRUE(dg$summary$gate_pass)) summarise_posteriors(f, sp$df, sp$label) else NULL
      list(diag = dg$summary, cond = if (!is.null(ps)) ps$cond else NULL,
           contrasts = if (!is.null(ps)) ps$contrasts else NULL)
    })
    sens_diag <- purrr::map_dfr(sens_res, "diag")
    sens_pass_contrasts <- purrr::compact(purrr::map(sens_res, "contrasts"))
    sens_tbl  <- bind_rows(
      res_B$contrasts |> mutate(spec = "Primary (QC90, 5 s)"),
      bind_rows(sens_pass_contrasts) |> rename(spec = model)
    )
    readr::write_csv(sens_diag, file.path(table_dir, "08_sensitivity_diagnostics.csv"))
    readr::write_csv(sens_tbl,  file.path(table_dir, "08_sensitivity_contrasts.csv"))

    # Fig 11: Sensitivity comparison across gate-passing QC & burn-in specifications
    spec_ord <- c("Primary (QC90, 5 s)", "QC75 (fly >= 0.75)", "No QC (all trials)",
                  "0 s burn-in", "10 s burn-in", "15 s burn-in")
    spec_present <- intersect(spec_ord, unique(sens_tbl$spec))
    p11 <- sens_tbl |>
      filter(contrast %in% c("L - None", "S - None", "M - None", "LSM - None", "SM - S", "LSM - SM", "LS - S")) |>
      mutate(spec = factor(spec, levels = rev(spec_present)),
             contrast = factor(contrast, levels = c("S - None", "LSM - None", "L - None", "M - None", "SM - S", "LS - S", "LSM - SM"))) |>
      ggplot(aes(dkappa, spec, colour = spec == "Primary (QC90, 5 s)")) +
      geom_vline(xintercept = 0, colour = RULE, linetype = "dashed", linewidth = 0.45) +
      geom_errorbar(aes(xmin = dkappa_lo90, xmax = dkappa_hi90), orientation = "y", width = 0.25, linewidth = 0.55) +
      geom_point(size = 2.0) +
      facet_wrap(~contrast, scales = "free_x", ncol = 4) +
      scale_colour_manual(values = c("FALSE" = GREY, "TRUE" = BLUE), guide = "none") +
      labs(
        title = "Sensitivity analysis: heading-retention concentration contrasts across QC & burn-in rules",
        subtitle = "Only fits passing all hard gates (0 div, R-hat < 1.01, bulk/tail ESS >= 400) are plotted. Blue: primary Model B_full (90% HDI).",
        x = expression(Delta * kappa ~ "(90% HDI)"), y = NULL
      ) +
      theme_unwrap(base_size = 8.5)
    save_fig(p11, "11_sensitivity_qc_burnin", 11, 5.5)
  }

  # v2 Complete-Design Random-Slope Suite (individuals experiencing all 8 cue conditions)
  c22_out <- NULL
  if (isTRUE(RUN_COMPLETE_RSLOPE)) {
    complete_ids <- df_qc |> group_by(animal_id) |>
      summarise(n_cond = n_distinct(condition), .groups = "drop") |>
      filter(n_cond == length(COND_LEVELS)) |> pull(animal_id)
    df_c22 <- df_qc |> filter(animal_id %in% complete_ids) |>
      mutate(animal_id = factor(animal_id), session_id = factor(session_id),
             trial_order_z = as.numeric(scale(session_trial_order)))
    message(sprintf("\nRunning v2 Complete-Design Random-Slope Suite: %d trials | %d complete moths | %d sessions",
                    nrow(df_c22), nlevels(df_c22$animal_id), nlevels(df_c22$session_id)))

    priors_B_rs <-
      set_prior("target += unwrap_von_mises_scalar_lpdf(b[1] | 0, 1e-6)", check = FALSE) +
      set_prior("target += unwrap_von_mises_vect_lpdf(b[2:K] | 0, 2)", check = FALSE) +
      prior("normal(0, 1.0)", class = "sd", dpar = "mu") +
      prior("normal(log(exp(0.5) - 1), 1.0)", class = "b", dpar = "kappa", coef = "Intercept") +
      prior("normal(0, 0.8)", class = "b", dpar = "kappa", coef = "landscape") +
      prior("normal(0, 0.8)", class = "b", dpar = "kappa", coef = "stars") +
      prior("normal(0, 0.8)", class = "b", dpar = "kappa", coef = "milkyway") +
      prior("normal(0, 0.5)", class = "b", dpar = "kappa") +
      prior("normal(0, 0.5)", class = "sd", dpar = "kappa", coef = "Intercept", group = "animal_id") +
      prior("normal(0, 0.5)", class = "sd", dpar = "kappa", coef = "Intercept", group = "session_id") +
      prior("normal(0, 0.35)", class = "sd", dpar = "kappa", group = "animal_id")

    priors_A_rs <-
      prior("unwrap_von_mises_scalar(0, 1e-6)", class = "Intercept") +
      prior("normal(0, 0.75)", class = "sd", group = "animal_id", coef = "Intercept") +
      prior("normal(0.5, 1.0)", class = "Intercept", dpar = "kappa") +
      prior("normal(0, 1.0)", class = "b", dpar = "kappa") +
      prior("normal(0, 0.75)", class = "sd", dpar = "kappa", group = "animal_id", coef = "Intercept") +
      prior("normal(0, 0.35)", class = "sd", dpar = "kappa", group = "animal_id", coef = "landscape") +
      prior("normal(0, 0.35)", class = "sd", dpar = "kappa", group = "animal_id", coef = "stars") +
      prior("normal(0, 0.35)", class = "sd", dpar = "kappa", group = "animal_id", coef = "milkyway") +
      prior("normal(0, 0.75)", class = "sd", dpar = "kappa", group = "session_id")

    form_B_main_rs <- bf(
      y_ret ~ 0 + Intercept + L_c + S_c + M_c + vr_c + (1 | animal_id),
      kappa ~ 0 + Intercept + landscape + stars + milkyway + trial_order_z + vr_c +
        (1 + landscape + stars + milkyway || animal_id) + (1 | session_id),
      family = unwrap_von_mises
    )
    form_A_simp_rs <- bf(
      y_world ~ 1 + (1 | animal_id),
      kappa   ~ 1 + landscape * stars * milkyway + trial_order_z + vr_c +
        (1 + landscape + stars + milkyway || animal_id) + (1 | session_id),
      family = unwrap_von_mises
    )

    c22_specs <- list(
      B_full_rs_c22 = list(form = form_B_rslope,  y = "y_ret",   priors = priors_B_rs,   ad = 0.92, off = 201L),
      B_main_rs_c22 = list(form = form_B_main_rs, y = "y_ret",   priors = priors_B_rs,   ad = 0.92, off = 202L),
      B_full_ri_c22 = list(form = form_B_full,    y = "y_ret",   priors = priors_B,      ad = 0.92, off = 203L),
      B_main_ri_c22 = list(form = form_B_main,    y = "y_ret",   priors = priors_B,      ad = 0.95, off = 204L),
      B_base_c22    = list(form = form_B_base,    y = "y_ret",   priors = priors_B_base, ad = 0.95, off = 205L),
      A_simp_rs_c22 = list(form = form_A_simp_rs, y = "y_world", priors = priors_A_rs,   ad = 0.96, off = 206L),
      A_base_c22    = list(form = form_A_base,    y = "y_world", priors = priors_A_base, ad = 0.95, off = 207L)
    )
    c22_fits <- purrr::imap(c22_specs, function(sp, nm) {
      fit_or_load_brm(nm, sp$form, df_c22, sp$y, sp$priors, sp$ad, sp$off)
    })
    c22_diag <- purrr::imap_dfr(c22_fits, function(f, nm) check_gates(f, nm)$summary)
    readr::write_csv(c22_diag, file.path(table_dir, "02_mcmc_diagnostics_c22.csv"))
    stopifnot("Complete-22 Cue model failed convergence gate!" = all(c22_diag$gate_pass))
    c22_out <- list(diagnostics = c22_diag, n_trials = nrow(df_c22), n_animals = nlevels(df_c22$animal_id))
  }

  message("\nPipeline complete. Figures in ", plot_dir, " | Tables in ", table_dir)
  invisible(list(env = env_tbl, design = design, diagnostics = diag_tbl, loo = loo_cmp,
                 ppc_B = ppc_B, ppc_A = ppc_A, res_B = res_B, res_A = res_A,
                 sensitivity = sens_tbl, complete_rslope = c22_out))
}

if (!isTRUE(get0("vr_sourcing_helpers", envir = globalenv()))) {
  vr_unwrap_out <- run_vr_unwrap_pipeline()
}
