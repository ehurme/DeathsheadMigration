# Bayesian straightness & circular orientation analysis of Death's-head hawkmoth
# (Acherontia atropos) altitude (AGL) VR experiments over Col de Jaman.
#
# Biological question: Why do migrating Death's-head hawkmoths fly so high?
# Tethered moths fly in a closed-loop VR arena (MATREX) inside a natural nocturnal
# scene (stars, Milky Way, realistic alpine topography centered on Col de Jaman)
# at nominal AGL = 10 m, 100 m, and 1000 m (180 s trials, within-animal design).
#
# Two complementary hierarchical Bayesian model families (brms + CmdStan) on
# complete-design moths (individuals experiencing all 3 AGL levels under QC90):
#   - Family 1 (Primary for within-trial path straightness):
#       Hierarchical Beta regression on scalar R_rot_b5 in (0, 1) with animal
#       random intercepts & slopes (1 + agl100 + agl1000 || animal_id) +
#       (1 | session_id) on logit-mean and AGL-varying precision log(phi).
#   - Family 2 (Parallel circular orientation via Jake Graving's `unwrap`
#       framework, https://github.com/jgraving/unwrap):
#       Vectorized `unwrap_von_mises` (modulo-circular mu, softplus kappa) with
#       random slopes on kappa for both:
#         * Model B (Heading Retention / Menotaxis): y_ret = wrap(mean_hdg_b5 - start_heading_deg)
#         * Model A (World-Frame Compass Heading):   y_world = wrap(mean_hdg_b5)
#
# Extensible to a 2 (Terrain: Jaman_Alpine vs Konstanz_Flat) x 3 (AGL) factorial
# design once Uni Konstanz flat-terrain trials are added via `TERRAIN_SITE_MAP`.
#
# Usage (from repository root DeathsheadMigration/):
#   Rscript R/vr_agl_straightness.R

suppressPackageStartupMessages({
  library(tidyverse)
  library(brms)
  library(cmdstanr)
  library(posterior)
  library(loo)
  library(circular)
  library(Rcpp)
  library(patchwork)
  library(ragg)
})

# ── 0. Configuration & terrain extensibility ──────────────────────────────────

input_rds  <- "cache/vr_trials_summary.rds"
raw_vr_dir <- file.path(Sys.getenv("USERPROFILE"), "Nextcloud/DeathsHeadHawkMoth/2026Season/Jaman/Selwyn RunData")
cache_dir  <- "cache"
plot_dir   <- file.path(cache_dir, "vr_plots", "agl")
table_dir  <- file.path(plot_dir, "tables")

dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(plot_dir,  recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

SEED            <- 20261207L
CHAINS          <- 4L
ITER            <- 3000L
WARMUP          <- 1500L
N_PRIOR_SIM     <- 400L
N_PPC_DRAWS     <- 400L

FORCE_REFIT             <- FALSE  # TRUE ignores cached cache/vr_agl_*.rds fits
RUN_SENSITIVITY         <- TRUE   # TRUE runs QC75, R_mov_b5, burn-ins, tortuosity, early/late
VERIFY_RAW_CSV          <- TRUE   # TRUE verifies angle convention & early/late segments if raw dir exists
FILTER_COMPLETE_ANIMALS <- TRUE   # Retain only animals that experienced all 3 AGL levels under QC90

MIN_PROP_FLYING  <- 0.90
MAX_FLIGHT_STOPS <- 2L
MIN_DURATION_SEC <- 20

AGL_REGEX  <- "^01-night-sky-(10|100|1000)m\\.json$"
AGL_LEVELS <- c("10m", "100m", "1000m")

# Extensible terrain-site mapping: assign session folders (or config regexes)
# to "Konstanz_Flat" once Uni Konstanz flat-terrain trials are collected.
DEFAULT_TERRAIN_SITE <- "Jaman_Alpine"
TERRAIN_SITE_MAP     <- character(0) # e.g. c("20270501_210000" = "Konstanz_Flat")

set.seed(SEED)
options(cmdstanr_warn_inits = FALSE)

# Record environment versions
record_environment <- function() {
  pkgs <- c("brms", "cmdstanr", "posterior", "loo", "circular",
            "tidyverse", "ggplot2", "patchwork", "ragg", "Rcpp", "data.table")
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
  message("Environment: R ", getRversion(), " | brms ", vers["brms"],
          " | cmdstanr ", vers["cmdstanr"], " | CmdStan ", cmdstan_ver)
  env_tbl
}

# ── 1. Circular, unwrap, Quadrature & Plotting Helpers ────────────────────────

wrap_pi      <- function(x) ((x + pi) %% (2 * pi)) - pi
mod_circular <- function(x) atan2(sin(x), cos(x))
deg2rad_wrap <- function(deg) wrap_pi(deg * pi / 180)
rad2deg_180  <- function(rad) ((rad * 180 / pi + 180) %% 360) - 180
circ_mean    <- function(a) atan2(mean(sin(a)), mean(cos(a)))
resultant    <- function(a) Mod(mean(exp(1i * a)))
inv_softplus <- function(k) log(expm1(k))

A1_safe <- function(k) {
  out <- besselI(k, 1, expon.scaled = TRUE) / besselI(k, 0, expon.scaled = TRUE)
  if (is.matrix(k)) dim(out) <- dim(k)
  out
}

rayleigh_p <- function(R, n) {
  if (is.na(R) || is.na(n) || n < 3L) return(NA_real_)
  z <- n * R^2
  p <- exp(-z) * (1 + (2 * z - z^2) / (4 * n) -
                    (24 * z - 132 * z^2 + 76 * z^3 - 9 * z^4) / (288 * n^2))
  pmin(pmax(p, 0), 1)
}

# Harmonic circular R-hat matching jgraving/unwrap PR #210 (1st & 2nd harmonics)
circular_rhat <- function(x) {
  max(
    posterior::rhat(sin(x)),
    posterior::rhat(cos(x)),
    posterior::rhat(sin(2 * x)),
    posterior::rhat(cos(2 * x))
  )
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

vm_kde_df <- function(angles_rad, kappa_bw = 6, n_grid = 361L) {
  theta <- seq(-pi, pi, length.out = n_grid)
  if (length(angles_rad) < 2L) return(tibble(theta_deg = theta * 180 / pi, dens = 1 / (2 * pi)))
  log_c <- -log(2 * pi) - log(besselI(kappa_bw, 0, expon.scaled = TRUE))
  dens <- vapply(theta, function(t) mean(exp(kappa_bw * (cos(t - angles_rad) - 1) + log_c)), numeric(1))
  tibble(theta_deg = theta * 180 / pi, dens = dens)
}

rvonmises_vec <- function(mu, kappa) {
  n <- length(mu); out <- numeric(n); low <- kappa < 1e-6
  if (any(low)) out[low] <- runif(sum(low), -pi, pi)
  idx <- which(!low)
  if (length(idx) > 0L) {
    k <- kappa[idx]; m <- mu[idx]
    tau <- 1 + sqrt(1 + 4 * k^2); rho <- (tau - sqrt(2 * tau)) / (2 * k); r <- (1 + rho^2) / (2 * rho)
    done <- rep(FALSE, length(idx)); res <- numeric(length(idx))
    while (any(!done)) {
      todo <- which(!done); u1 <- runif(length(todo)); z <- cos(pi * u1)
      f <- (1 + r[todo] * z) / (r[todo] + z); c_val <- k[todo] * (r[todo] - f); u2 <- runif(length(todo))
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

gauss_hermite_normal <- function(n_nodes) {
  n <- as.integer(n_nodes)
  if (n == 1L) return(list(z = 0, logw = 0))
  J <- matrix(0, n, n); off <- sqrt(seq_len(n - 1L))
  J[cbind(seq_len(n - 1L), 2:n)] <- off; J[cbind(2:n, seq_len(n - 1L))] <- off
  e <- eigen(J, symmetric = TRUE); o <- order(e$values)
  list(z = e$values[o], logw = log(e$vectors[1, o]^2))
}

halton_normal_mat <- function(M, dim) {
  primes <- c(2L, 3L, 5L, 7L, 11L, 13L, 17L, 19L, 23L)
  stopifnot(dim <= length(primes))
  out <- matrix(NA_real_, nrow = M, ncol = dim)
  for (d in seq_len(dim)) {
    b <- primes[d]; u <- numeric(M)
    for (i in seq_len(M)) {
      f <- 1; r <- 0; k <- i
      while (k > 0L) { f <- f / b; r <- r + f * (k %% b); k <- k %/% b }
      u[i] <- r
    }
    out[, d] <- qnorm(pmin(pmax(u, 1e-6), 1 - 1e-6))
  }
  out
}

# Vectorized Stan custom family `unwrap_von_mises`
modulo_circular_vec_fun <- stanvar(scode = "
  real modulo_circular(real y) { return y - 2 * pi() * floor((y + pi()) / (2 * pi())); }
  vector modulo_circular_vec(vector y) { return y - 2 * pi() * floor((y + pi()) / (2 * pi())); }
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
  name = "unwrap_von_mises", dpars = c("mu", "kappa"),
  links = c("identity", "softplus"), lb = c(-pi, 0), ub = c(pi, NA),
  type = "real", loop = FALSE
)
stanvars_vec <- stan_unwrap_vec_fun + modulo_circular_vec_fun

log_lik_unwrap_von_mises <- function(i, prep) {
  y     <- as.numeric(prep$data$Y[i])
  mu    <- brms::get_dpar(prep, "mu", i = i)
  kappa <- brms::get_dpar(prep, "kappa", i = i)
  kappa * (cos(y - mu) - 1) - log(2 * pi) - log(besselI(kappa, 0, expon.scaled = TRUE))
}

# Palette & ggplot theme (Arial, thin axes, outward ticks, no grid)
GREY <- "#9e9e9e"; AMBER <- "#f4a300"; BLUE <- "#2f64ad"; DATA <- "#3a3a3a"
INK  <- "#222222"; MUTED <- "#6b6b6b"; RULE <- "#c8c8c8"
AGL_COLS <- c("10m" = "#d95f02", "100m" = "#1b9e77", "1000m" = BLUE)

theme_unwrap <- function(base_size = 9) {
  theme_classic(base_size = base_size, base_family = "Arial") +
    theme(
      axis.line = element_line(linewidth = 0.3, colour = INK),
      axis.ticks = element_line(linewidth = 0.3, colour = INK),
      axis.ticks.length = unit(3, "pt"),
      axis.text = element_text(colour = INK),
      axis.title = element_text(colour = INK),
      strip.background = element_blank(),
      strip.text = element_text(face = "bold", colour = INK),
      legend.background = element_blank(),
      legend.key = element_blank(),
      panel.grid = element_blank()
    )
}

save_fig <- function(plot, name, width, height, res = 180) {
  ragg::agg_png(file.path(plot_dir, paste0(name, ".png")), width = width, height = height, units = "in", res = res)
  print(plot); invisible(dev.off())
  ggsave(file.path(plot_dir, paste0(name, ".pdf")), plot, width = width, height = height, device = grDevices::cairo_pdf)
  message("Saved: ", name)
}

# Future 2 (Terrain) x 3 (AGL) factorial formula builder (activates when >1 terrain site exists)
build_terrain_x_agl_formulas <- function() {
  list(
    beta_straightness = bf(
      R_rot_b5 ~ 1 + terrain_site * (agl100 + agl1000) + trial_order_z + vr_c +
                 (1 + agl100 + agl1000 || animal_id) + (1 | session_id),
      phi      ~ 1 + terrain_site * (agl100 + agl1000) + trial_order_z + vr_c +
                 (1 | animal_id) + (1 | session_id),
      family = Beta(link = "logit", link_phi = "log")
    ),
    vm_retention = bf(
      y_ret ~ 0 + Intercept + terrain_site * (agl100 + agl1000) + vr_c + (1 | animal_id),
      kappa ~ 0 + Intercept + terrain_site * (agl100 + agl1000) + trial_order_z + vr_c +
              (1 + agl100 + agl1000 || animal_id) + (1 | session_id),
      family = unwrap_von_mises
    ),
    vm_world = bf(
      y_world ~ 0 + Intercept + (1 | animal_id),
      kappa   ~ 0 + Intercept + terrain_site * (agl100 + agl1000) + trial_order_z + vr_c +
                (1 + agl100 + agl1000 || animal_id) + (1 | session_id),
      family = unwrap_von_mises
    )
  )
}

# ── 2. Phase 1 — Data Loading, Filtering & Exploratory Audit ──────────────────

env_tbl <- record_environment()

raw <- readRDS(input_rds) |>
  mutate(cfg_base = basename(as.character(config_file)))

agl_all <- raw |>
  filter(grepl(AGL_REGEX, cfg_base)) |>
  mutate(
    agl_m        = as.integer(stringr::str_match(cfg_base, AGL_REGEX)[, 2]),
    agl_f        = factor(paste0(agl_m, "m"), levels = AGL_LEVELS),
    agl100       = as.integer(agl_m == 100L),
    agl1000      = as.integer(agl_m == 1000L),
    log10_agl_c  = log10(agl_m) - 2,
    terrain_site = ifelse(as.character(source_folder) %in% names(TERRAIN_SITE_MAP),
                          TERRAIN_SITE_MAP[as.character(source_folder)],
                          DEFAULT_TERRAIN_SITE),
    vr_c         = ifelse(vr == "VR2", 0.5, -0.5),
    y_world      = deg2rad_wrap(mean_hdg_b5),
    start_rad    = deg2rad_wrap(start_heading_deg),
    y_ret        = wrap_pi(y_world - start_rad),
    log10_tort_excess = log10(pmax(median_tortuosity - 1, 1e-7)),
    pass_qc90    = !is.na(prop_flying) & prop_flying >= MIN_PROP_FLYING &
                   !is.na(n_flight_stops) & n_flight_stops <= MAX_FLIGHT_STOPS &
                   !is.na(duration_sec) & duration_sec >= MIN_DURATION_SEC,
    pass_qc75    = !is.na(prop_flying) & prop_flying >= 0.75 &
                   !is.na(n_flight_stops) & n_flight_stops <= MAX_FLIGHT_STOPS &
                   !is.na(duration_sec) & duration_sec >= MIN_DURATION_SEC,
    is_placeholder = grepl(":VR", animal_id, fixed = TRUE)
  )

agl_qc_all <- agl_all |>
  filter(pass_qc90, is.finite(R_rot_b5), is.finite(y_world), is.finite(start_rad))

complete_ids <- agl_qc_all |>
  group_by(animal_id) |>
  summarise(n_agl = n_distinct(agl_f), .groups = "drop") |>
  filter(n_agl == length(AGL_LEVELS)) |>
  pull(animal_id)

df_agl <- if (FILTER_COMPLETE_ANIMALS) {
  agl_qc_all |> filter(animal_id %in% complete_ids)
} else {
  agl_qc_all
}
df_agl <- df_agl |>
  mutate(
    animal_id     = factor(animal_id),
    session_id    = factor(session_id),
    terrain_site  = factor(terrain_site),
    trial_order_z = as.numeric(scale(session_trial_order))
  )

message(sprintf(
  "AGL dataset: pre-QC %d trials (%d animals, %d sessions) | QC90 all %d (%d animals) | Complete-design QC90: %d trials (%d animals, %d sessions)",
  nrow(agl_all), n_distinct(agl_all$animal_id), n_distinct(agl_all$session_id),
  nrow(agl_qc_all), n_distinct(agl_qc_all$animal_id),
  nrow(df_agl), nlevels(df_agl$animal_id), nlevels(df_agl$session_id)
))
if (n_distinct(df_agl$terrain_site) > 1L) {
  message("Multiple terrain sites detected — ready for build_terrain_x_agl_formulas().")
}

qc90_chi <- chisq.test(table(agl_all$agl_f, agl_all$pass_qc90))
fail_tbl <- agl_all |>
  group_by(agl_f) |>
  summarise(
    n = n(), n_pass90 = sum(pass_qc90), pct_pass90 = round(100 * mean(pass_qc90), 1),
    n_dur_lt20 = sum(is.na(duration_sec) | duration_sec < 20),
    n_alt_neg = sum(mean_altitude_m < 0, na.rm = TRUE),
    pct_alt_neg = round(100 * mean(mean_altitude_m < 0, na.rm = TRUE), 1),
    .groups = "drop"
  )

agl_sum <- df_agl |>
  group_by(agl_f, agl_m) |>
  summarise(
    n_qc90 = n(), n_anim = n_distinct(animal_id), n_sess = n_distinct(session_id),
    mean_R_rot5 = round(mean(R_rot_b5), 3), sd_R_rot5 = round(sd(R_rot_b5), 3),
    se_R_rot5   = sd(R_rot_b5) / sqrt(n()),
    mean_R_mov5 = round(mean(R_mov_b5, na.rm = TRUE), 3),
    med_tort    = round(median(median_tortuosity, na.rm = TRUE), 5),
    R_start     = round(resultant(start_rad), 3),
    p_start     = round(rayleigh_p(resultant(start_rad), n()), 4),
    R_world     = round(resultant(y_world), 3),
    R2_world    = round(resultant(2 * y_world), 3),
    mu_world_deg = round(rad2deg_180(circ_mean(y_world)), 1),
    R_ret       = round(resultant(y_ret), 3),
    mu_ret_deg  = round(rad2deg_180(circ_mean(y_ret)), 1),
    mean_cos_ret = round(mean(cos(y_ret)), 3),
    .groups = "drop"
  )
readr::write_csv(agl_sum, file.path(table_dir, "01_agl_design_summary.csv"))

anim_wide_n <- agl_qc_all |>
  group_by(animal_id, is_placeholder, agl_f) |>
  summarise(n = n(), .groups = "drop") |>
  tidyr::pivot_wider(names_from = agl_f, values_from = n, values_fill = 0L) |>
  mutate(total = `10m` + `100m` + `1000m`, has_all3 = (`10m` > 0 & `100m` > 0 & `1000m` > 0)) |>
  arrange(desc(total))
readr::write_csv(anim_wide_n, file.path(table_dir, "01_animal_x_agl_qc90.csv"))

# Raw Phase 1 figures (Figs 1-4)
anim_means <- df_agl |>
  group_by(animal_id, agl_f) |>
  summarise(n = n(), mean_R = mean(R_rot_b5), .groups = "drop")

p1a <- ggplot(df_agl, aes(agl_f, R_rot_b5, fill = agl_f, colour = agl_f)) +
  geom_violin(alpha = 0.22, linewidth = 0.5, trim = TRUE) +
  geom_jitter(width = 0.14, alpha = 0.25, size = 1.0) +
  geom_errorbar(data = agl_sum, aes(x = agl_f, y = mean_R_rot5,
                                    ymin = mean_R_rot5 - 1.96 * se_R_rot5,
                                    ymax = mean_R_rot5 + 1.96 * se_R_rot5),
                inherit.aes = FALSE, width = 0.14, linewidth = 0.7, colour = INK) +
  geom_point(data = agl_sum, aes(x = agl_f, y = mean_R_rot5),
             inherit.aes = FALSE, size = 2.8, colour = INK) +
  scale_fill_manual(values = AGL_COLS, guide = "none") +
  scale_colour_manual(values = AGL_COLS, guide = "none") +
  scale_y_continuous(limits = c(0, 1)) +
  labs(title = "A. Within-trial heading straightness (R_rot_b5)",
       subtitle = sprintf("Complete-design QC90 trials (n = %d); black: mean ± 95%% CI", nrow(df_agl)),
       x = "Nominal AGL", y = "R_rot_b5 (5 s burn-in)") +
  theme_unwrap(base_size = 8.8)

p1b <- ggplot(anim_means, aes(agl_f, mean_R, group = animal_id)) +
  geom_line(colour = GREY, alpha = 0.75, linewidth = 0.55) +
  geom_point(aes(colour = agl_f, size = n), alpha = 0.85) +
  stat_summary(aes(group = 1), fun = mean, geom = "line", colour = INK, linewidth = 1.0) +
  stat_summary(aes(group = 1), fun = mean, geom = "point", colour = INK, size = 2.6) +
  scale_colour_manual(values = AGL_COLS, guide = "none") +
  scale_size_continuous(range = c(1.5, 3.8), name = "Trials") +
  scale_y_continuous(limits = c(0, 1)) +
  labs(title = sprintf("B. Within-animal paired profiles (n = %d complete moths)", nlevels(df_agl$animal_id)),
       subtitle = "Grey lines link each moth across AGLs; black: grand mean",
       x = "Nominal AGL", y = "Animal mean R_rot_b5") +
  theme_unwrap(base_size = 8.8) + theme(legend.position = "bottom")

p1c <- ggplot(df_agl, aes(agl_f, R_mov_b5, fill = agl_f, colour = agl_f)) +
  geom_violin(alpha = 0.22, linewidth = 0.5, trim = TRUE) +
  geom_jitter(width = 0.14, alpha = 0.25, size = 1.0) +
  stat_summary(fun = mean, geom = "point", size = 2.8, colour = INK) +
  scale_fill_manual(values = AGL_COLS, guide = "none") +
  scale_colour_manual(values = AGL_COLS, guide = "none") +
  scale_y_continuous(limits = c(0, 1)) +
  labs(title = "C. Movement-vector straightness (R_mov_b5)", x = "Nominal AGL", y = "R_mov_b5") +
  theme_unwrap(base_size = 8.8)

p1d <- ggplot(df_agl, aes(agl_f, median_tortuosity, fill = agl_f, colour = agl_f)) +
  geom_violin(alpha = 0.22, linewidth = 0.5, trim = TRUE) +
  geom_jitter(width = 0.14, alpha = 0.25, size = 1.0) +
  stat_summary(fun = median, geom = "point", size = 2.8, colour = INK) +
  scale_fill_manual(values = AGL_COLS, guide = "none") +
  scale_colour_manual(values = AGL_COLS, guide = "none") +
  scale_y_log10() +
  labs(title = "D. Local 15-frame tortuosity (log scale)", x = "Nominal AGL", y = "Median tortuosity") +
  theme_unwrap(base_size = 8.8)

fig1 <- ((p1a | p1b) / (p1c | p1d)) +
  plot_annotation(
    title = "Col de Jaman AGL experiment: raw within-trial path straightness (complete-design QC90)",
    subtitle = "Natural alpine scene with stars + Milky Way; 180 s trials, 5 s burn-in.",
    theme = theme(plot.title = element_text(face = "bold", size = 11, family = "Arial", colour = INK),
                  plot.subtitle = element_text(size = 8.5, family = "Arial", colour = MUTED))
  )
save_fig(fig1, "01_agl_straightness_raw", 10.5, 7.6)

# Fig 2: Circular raw headings (shortened unclipped polar labels)
ring_ref <- tibble(theta_deg = seq(-180, 180, length.out = 361))
kde_w <- df_agl |> group_by(agl_f) |>
  group_modify(~ vm_kde_df(.x$y_world, kappa_bw = 6) |> mutate(r = 1 + 0.78 * dens / max(dens))) |> ungroup()
kde_r <- df_agl |> group_by(agl_f) |>
  group_modify(~ vm_kde_df(.x$y_ret, kappa_bw = 6) |> mutate(r = 1 + 0.78 * dens / max(dens))) |> ungroup()

p2a <- ggplot() +
  geom_line(data = ring_ref, aes(theta_deg, 1.0), colour = RULE, linewidth = 0.35) +
  geom_line(data = ring_ref, aes(theta_deg, 2.0), colour = RULE, linewidth = 0.35) +
  geom_ribbon(data = kde_w, aes(theta_deg, ymin = 1, ymax = r, fill = agl_f), alpha = 0.28) +
  geom_line(data = kde_w, aes(theta_deg, r, colour = agl_f), linewidth = 0.8) +
  geom_point(data = df_agl |> mutate(th = rad2deg_180(y_world), rd = 2.0 + runif(n(), -0.07, 0.07)),
             aes(th, rd), colour = DATA, alpha = 0.28, size = 0.9) +
  geom_text(data = agl_sum |> mutate(lbl = sprintf("n=%d (%d anim)\nR1=%.2f | R2=%.2f\nR_st=%.2f", n_qc90, n_anim, R_world, R2_world, R_start)),
            aes(0, 0, label = lbl), size = 2.3, family = "Arial", colour = INK) +
  scale_x_continuous(limits = c(-180, 180), breaks = c(0, 90, -180, -90), labels = c("0° N", "90° E", "180° S", "−90° W")) +
  scale_y_continuous(limits = c(0, 2.38)) +
  scale_fill_manual(values = AGL_COLS, guide = "none") +
  scale_colour_manual(values = AGL_COLS, guide = "none") +
  coord_polar(start = pi, direction = 1) + facet_wrap(~agl_f, nrow = 1) +
  labs(title = "A. World-frame settled headings (0° = North, clockwise)") +
  theme_void(base_size = 8.8, base_family = "Arial") +
  theme(strip.text = element_text(face = "bold", size = 9.5, colour = INK),
        axis.text.x = element_text(size = 7.5, colour = MUTED),
        plot.title = element_text(face = "bold", size = 9.5, colour = INK))

p2b <- ggplot() +
  geom_line(data = ring_ref, aes(theta_deg, 1.0), colour = RULE, linewidth = 0.35) +
  geom_line(data = ring_ref, aes(theta_deg, 2.0), colour = RULE, linewidth = 0.35) +
  geom_ribbon(data = kde_r, aes(theta_deg, ymin = 1, ymax = r, fill = agl_f), alpha = 0.28) +
  geom_line(data = kde_r, aes(theta_deg, r, colour = agl_f), linewidth = 0.8) +
  geom_point(data = df_agl |> mutate(th = rad2deg_180(y_ret), rd = 2.0 + runif(n(), -0.07, 0.07)),
             aes(th, rd), colour = DATA, alpha = 0.28, size = 0.9) +
  geom_text(data = agl_sum |> mutate(lbl = sprintf("R_ret=%.2f\nμ=%+.0f°\nE[cos]=%.2f", R_ret, mu_ret_deg, mean_cos_ret)),
            aes(0, 0, label = lbl), size = 2.3, family = "Arial", colour = INK) +
  scale_x_continuous(limits = c(-180, 180), breaks = c(0, 90, -180, -90), labels = c("0° Held", "+90°", "±180°", "−90°")) +
  scale_y_continuous(limits = c(0, 2.38)) +
  scale_fill_manual(values = AGL_COLS, guide = "none") +
  scale_colour_manual(values = AGL_COLS, guide = "none") +
  coord_polar(start = pi, direction = 1) + facet_wrap(~agl_f, nrow = 1) +
  labs(title = "B. Heading retention (y_ret = settled − start; 0° = held, + = CW)") +
  theme_void(base_size = 8.8, base_family = "Arial") +
  theme(strip.text = element_text(face = "bold", size = 9.5, colour = INK),
        axis.text.x = element_text(size = 7.5, colour = MUTED),
        plot.title = element_text(face = "bold", size = 9.5, colour = INK))

p2c <- df_agl |>
  mutate(st_deg = rad2deg_180(start_rad), hd_deg = rad2deg_180(y_world)) |>
  ggplot(aes(st_deg, hd_deg)) +
  geom_abline(slope = 1, intercept = 0, colour = AMBER, linetype = "dashed", linewidth = 0.6) +
  geom_point(aes(colour = agl_f), alpha = 0.4, size = 1.1) +
  scale_colour_manual(values = AGL_COLS, guide = "none") +
  scale_x_continuous(limits = c(-180, 180), breaks = c(-180, -90, 0, 90, 180)) +
  scale_y_continuous(limits = c(-180, 180), breaks = c(-180, -90, 0, 90, 180)) +
  coord_equal() + facet_wrap(~agl_f, nrow = 1) +
  labs(title = "C. Settled heading vs. starting heading (MATREX resolvedRandomSeed = 1 determinism check)",
       x = "Starting heading (deg)", y = "Settled heading (deg)") +
  theme_unwrap(base_size = 8.5)

fig2 <- (p2a / p2b / p2c) + plot_layout(heights = c(1.05, 1.05, 1.1)) +
  plot_annotation(
    title = "Col de Jaman AGL experiment: raw circular headings & start-heading audit (QC90)",
    theme = theme(plot.title = element_text(face = "bold", size = 11, family = "Arial", colour = INK))
  )
save_fig(fig2, "02_agl_headings_by_altitude", 10.5, 9.5)

# Fig 3: Per-animal headings
anim_ord <- df_agl |> dplyr::count(animal_id, sort = TRUE) |> pull(animal_id) |> as.character()
ann_a <- df_agl |> group_by(animal_id) |>
  summarise(lbl = sprintf("n=%d\nR_rot=%.2f\nR_ret=%.2f", n(), mean(R_rot_b5), resultant(y_ret)), .groups = "drop") |>
  mutate(animal_f = factor(animal_id, levels = anim_ord))
p3 <- ggplot() +
  geom_line(data = ring_ref, aes(theta_deg, 1.0), colour = RULE, linewidth = 0.3) +
  geom_line(data = ring_ref, aes(theta_deg, 1.8), colour = RULE, linewidth = 0.3) +
  geom_point(data = df_agl |> mutate(animal_f = factor(animal_id, levels = anim_ord),
                                     th = rad2deg_180(y_world),
                                     rp = c("10m" = 1.2, "100m" = 1.5, "1000m" = 1.8)[as.character(agl_f)] + runif(n(), -0.05, 0.05)),
             aes(th, rp, colour = agl_f), alpha = 0.65, size = 1.1) +
  geom_text(data = ann_a, aes(0, 0, label = lbl), size = 2.0, family = "Arial", colour = INK) +
  scale_x_continuous(limits = c(-180, 180), breaks = c(0, 90, -180, -90), labels = c("0°", "90°", "180°", "−90°")) +
  scale_y_continuous(limits = c(0, 2.05)) +
  scale_colour_manual(values = AGL_COLS, name = "Nominal AGL") +
  coord_polar(start = pi, direction = 1) + facet_wrap(~animal_f, ncol = 4) +
  labs(title = sprintf("Per-animal settled world-frame headings across AGL levels (n = %d complete moths)", nlevels(df_agl$animal_id)),
       subtitle = "Concentric rings: inner = 10 m, middle = 100 m, outer = 1000 m. 0° = North (+Z), clockwise.") +
  theme_void(base_size = 8.5, base_family = "Arial") +
  theme(strip.text = element_text(face = "bold", size = 7.8, colour = INK),
        axis.text.x = element_text(size = 6.5, colour = MUTED),
        legend.position = "bottom",
        plot.title = element_text(face = "bold", size = 11, colour = INK),
        plot.subtitle = element_text(size = 8.5, colour = MUTED, margin = margin(b = 6))) +
  guides(colour = guide_legend(nrow = 1, override.aes = list(size = 2.5, alpha = 1)))
save_fig(p3, "03_agl_headings_by_animal", 10, 7.2)

# Fig 4: Altitude, QC, duration, and trial-order audit
p4a <- ggplot(agl_all, aes(agl_f, mean_altitude_m, fill = agl_f, colour = agl_f)) +
  geom_hline(yintercept = 0, colour = RULE, linetype = "dashed", linewidth = 0.5) +
  geom_violin(alpha = 0.22, linewidth = 0.5) +
  geom_jitter(width = 0.15, alpha = 0.25, size = 0.8) +
  scale_fill_manual(values = AGL_COLS, guide = "none") +
  scale_colour_manual(values = AGL_COLS, guide = "none") +
  labs(title = "A. Realized mean_altitude_m (Unity world Y) across all 862 trials",
       subtitle = "Negative values reflect downhill terrain-following off Col de Jaman pass (not underground clipping).",
       x = "Nominal AGL", y = "mean_altitude_m (m)") +
  theme_unwrap(base_size = 8.5)

p4b <- fail_tbl |>
  ggplot(aes(agl_f, pct_pass90, fill = agl_f)) +
  geom_col(width = 0.55, alpha = 0.85) +
  geom_text(aes(label = sprintf("%.1f%%\n(%d/%d)", pct_pass90, n_pass90, n)), vjust = -0.25, size = 2.8, family = "Arial") +
  scale_fill_manual(values = AGL_COLS, guide = "none") +
  scale_y_continuous(limits = c(0, 100)) +
  labs(title = sprintf("B. QC90 pass rate by AGL (χ² = %.2f, p = %.3f)", qc90_chi$statistic, qc90_chi$p.value),
       x = "Nominal AGL", y = "Pass QC90 (%)") +
  theme_unwrap(base_size = 8.5)

p4c <- ggplot(agl_all, aes(duration_sec, fill = agl_f)) +
  geom_histogram(bins = 30, alpha = 0.75, colour = "white", linewidth = 0.2) +
  facet_wrap(~agl_f, nrow = 1) +
  scale_fill_manual(values = AGL_COLS, guide = "none") +
  labs(title = "C. Trial duration distribution (pre-QC; nominal = 180 s)", x = "Duration (s)", y = "Trials") +
  theme_unwrap(base_size = 8.5)

p4d <- df_agl |>
  ggplot(aes(session_trial_order, R_rot_b5, colour = agl_f)) +
  geom_point(alpha = 0.35, size = 1.0) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 0.7) +
  scale_colour_manual(values = AGL_COLS, name = "AGL") +
  labs(title = "D. Within-session trial-order trend (R_rot_b5 vs. session_trial_order)", x = "Session trial order", y = "R_rot_b5") +
  theme_unwrap(base_size = 8.5) + theme(legend.position = "bottom")

fig4 <- ((p4a | p4b) / (p4c | p4d)) +
  plot_annotation(
    title = "Phase 1 audit: realized altitude, QC pass rates, trial durations, and trial-order trends",
    theme = theme(plot.title = element_text(face = "bold", size = 11, family = "Arial", colour = INK))
  )
save_fig(fig4, "04_agl_audit_altitude_qc_order", 10.5, 7.6)

# ── 3. Phase 3 — Fit or Load All 10 Hierarchical Models & Enforce Gates ──────

make_inits_vm <- function(y_vec, df, form, priors, seed_base) {
  mu0 <- as.numeric(circ_mean(y_vec))
  sd_data <- make_standata(form, data = df, prior = priors, stanvars = stanvars_vec)
  K_b <- sd_data$K; K_k <- sd_data$K_kappa
  lapply(seq_len(CHAINS), function(ch) {
    set.seed(seed_base + ch)
    j <- function(n) runif(n, -0.05, 0.05)
    lst <- list(
      b       = as.numeric(c(mu0 + j(1), if (K_b > 1L) j(K_b - 1L))),
      b_kappa = as.numeric(c(inv_softplus(0.25) + j(1), if (K_k > 1L) j(K_k - 1L)))
    )
    for (g in 1:8) {
      nk <- sd_data[[paste0("N_", g)]]; mk <- sd_data[[paste0("M_", g)]]
      if (!is.null(nk) && !is.null(mk)) {
        lst[[paste0("sd_", g)]] <- array(0.20 + runif(mk, -0.04, 0.04), dim = mk)
        lst[[paste0("z_", g)]]  <- matrix(j(mk * nk), nrow = mk, ncol = nk)
      }
    }
    lst
  })
}

audit_fit_full <- function(fit, label, is_circular_model = FALSE) {
  np <- brms::nuts_params(fit)
  n_div  <- sum(np$Value[np$Parameter == "divergent__"])
  max_td <- max(np$Value[np$Parameter == "treedepth__"])
  da     <- posterior::as_draws_array(fit)
  avail  <- posterior::variables(da)
  params <- avail[grepl("^(b_|sd_|cor_|r_animal_id|r_session_id)", avail)]
  is_circ <- if (is_circular_model) {
    grepl("^b_(?!kappa_)", params, perl = TRUE) | grepl("^r_animal_id\\[.*,Intercept\\]$", params)
  } else { rep(FALSE, length(params)) }
  tbl <- purrr::map2_dfr(params, is_circ, function(p, angular) {
    x <- posterior::extract_variable_matrix(da, p)
    z <- if (angular) mod_circular(x - circ_mean(x)) else x
    tibble(model = label, parameter = p, angular = angular,
           rhat = if (angular) circular_rhat(x) else posterior::rhat(x),
           ess_bulk = posterior::ess_bulk(z), ess_tail = posterior::ess_tail(z))
  })
  bad <- tbl |> filter(!is.finite(rhat) | rhat >= 1.01 | !is.finite(ess_bulk) | ess_bulk < 400 | !is.finite(ess_tail) | ess_tail < 400)
  circ_tbl <- tbl |> filter(angular)
  pass <- (n_div == 0L && nrow(bad) == 0L)
  message(sprintf("[%s] Div=%d | MaxTD=%d | Fail=%d/%d (%d circ) | WorstRhat=%.4f | MinBulk=%.1f | MinTail=%.1f | PASS=%s",
                  label, n_div, max_td, nrow(bad), nrow(tbl), nrow(circ_tbl),
                  max(tbl$rhat), min(tbl$ess_bulk), min(tbl$ess_tail), pass))
  tibble(
    model = label, family = ifelse(is_circular_model, "unwrap_von_mises", "Beta"),
    divergences = n_div, max_treedepth = max_td,
    n_params = nrow(tbl), n_circ = nrow(circ_tbl), n_failed = nrow(bad),
    worst_circ_rhat = if (nrow(circ_tbl) > 0) round(max(circ_tbl$rhat), 4) else NA_real_,
    min_circ_ess_bulk = if (nrow(circ_tbl) > 0) round(min(circ_tbl$ess_bulk), 1) else NA_real_,
    min_circ_ess_tail = if (nrow(circ_tbl) > 0) round(min(circ_tbl$ess_tail), 1) else NA_real_,
    worst_rhat = round(max(tbl$rhat), 4),
    min_ess_bulk = round(min(tbl$ess_bulk), 1),
    min_ess_tail = round(min(tbl$ess_tail), 1),
    gate_pass = pass
  )
}

priors_S_rs <-
  prior("normal(0, 1.0)", class = "Intercept") + prior("normal(0, 0.5)", class = "b") +
  prior("normal(0, 0.5)", class = "sd", coef = "Intercept", group = "animal_id") +
  prior("normal(0, 0.5)", class = "sd", coef = "Intercept", group = "session_id") +
  prior("normal(0, 0.35)", class = "sd", group = "animal_id") +
  prior("normal(1.0, 0.7)", class = "Intercept", dpar = "phi") +
  prior("normal(0, 0.4)", class = "b", dpar = "phi") + prior("normal(0, 0.4)", class = "sd", dpar = "phi")

priors_S_ri <-
  prior("normal(0, 1.0)", class = "Intercept") + prior("normal(0, 0.5)", class = "b") +
  prior("normal(0, 0.5)", class = "sd") +
  prior("normal(1.0, 0.7)", class = "Intercept", dpar = "phi") +
  prior("normal(0, 0.4)", class = "b", dpar = "phi") + prior("normal(0, 0.4)", class = "sd", dpar = "phi")

priors_B_rs <-
  prior("normal(0, 0.75)", class = "b") +
  prior("normal(0, 0.75)", class = "sd", dpar = "mu") +
  prior("normal(log(exp(0.5) - 1), 1.0)", class = "b", dpar = "kappa", coef = "Intercept") +
  prior("normal(0, 0.8)", class = "b", dpar = "kappa") +
  prior("normal(0, 0.5)", class = "sd", dpar = "kappa", coef = "Intercept", group = "animal_id") +
  prior("normal(0, 0.5)", class = "sd", dpar = "kappa", coef = "Intercept", group = "session_id") +
  prior("normal(0, 0.35)", class = "sd", dpar = "kappa", group = "animal_id")

priors_B_ri <-
  prior("normal(0, 0.75)", class = "b") +
  prior("normal(0, 0.75)", class = "sd", dpar = "mu") +
  prior("normal(log(exp(0.5) - 1), 1.0)", class = "b", dpar = "kappa", coef = "Intercept") +
  prior("normal(0, 0.8)", class = "b", dpar = "kappa") +
  prior("normal(0, 0.5)", class = "sd", dpar = "kappa")

priors_A_rs <-
  set_prior("target += unwrap_von_mises_scalar_lpdf(b[1] | 0, 1e-6)", check = FALSE) +
  prior("normal(0, 0.75)", class = "sd", dpar = "mu") +
  prior("normal(log(exp(0.5) - 1), 1.0)", class = "b", dpar = "kappa", coef = "Intercept") +
  prior("normal(0, 0.8)", class = "b", dpar = "kappa") +
  prior("normal(0, 0.5)", class = "sd", dpar = "kappa", coef = "Intercept", group = "animal_id") +
  prior("normal(0, 0.5)", class = "sd", dpar = "kappa", coef = "Intercept", group = "session_id") +
  prior("normal(0, 0.35)", class = "sd", dpar = "kappa", group = "animal_id")

priors_A_ri <-
  set_prior("target += unwrap_von_mises_scalar_lpdf(b[1] | 0, 1e-6)", check = FALSE) +
  prior("normal(0, 0.75)", class = "sd", dpar = "mu") +
  prior("normal(log(exp(0.5) - 1), 1.0)", class = "b", dpar = "kappa", coef = "Intercept") +
  prior("normal(0, 0.8)", class = "b", dpar = "kappa") +
  prior("normal(0, 0.5)", class = "sd", dpar = "kappa")

model_specs <- list(
  S_cat_rs = list(circ = FALSE, iter = ITER, ad = 0.95, priors = priors_S_rs, off = 11L,
                  form = bf(R_rot_b5 ~ 1 + agl100 + agl1000 + trial_order_z + vr_c + (1 + agl100 + agl1000 || animal_id) + (1 | session_id),
                            phi ~ 1 + agl100 + agl1000 + trial_order_z + vr_c + (1 | animal_id) + (1 | session_id), family = Beta())),
  S_lin_rs = list(circ = FALSE, iter = ITER, ad = 0.99, priors = priors_S_rs, off = 112L,
                  form = bf(R_rot_b5 ~ 1 + log10_agl_c + trial_order_z + vr_c + (1 + log10_agl_c || animal_id) + (1 | session_id),
                            phi ~ 1 + log10_agl_c + trial_order_z + vr_c + (1 | animal_id) + (1 | session_id), family = Beta())),
  S_cat_ri = list(circ = FALSE, iter = 4000L, ad = 0.99, priors = priors_S_ri, off = 213L,
                  form = bf(R_rot_b5 ~ 1 + agl100 + agl1000 + trial_order_z + vr_c + (1 | animal_id) + (1 | session_id),
                            phi ~ 1 + agl100 + agl1000 + trial_order_z + vr_c + (1 | animal_id) + (1 | session_id), family = Beta())),
  S_base   = list(circ = FALSE, iter = ITER, ad = 0.95, priors = priors_S_ri, off = 14L,
                  form = bf(R_rot_b5 ~ 1 + trial_order_z + vr_c + (1 | animal_id) + (1 | session_id),
                            phi ~ 1 + trial_order_z + vr_c + (1 | animal_id) + (1 | session_id), family = Beta())),
  B_cat_rs = list(circ = TRUE, y = "y_ret", iter = ITER, ad = 0.97, priors = priors_B_rs, off = 221L,
                  form = bf(y_ret ~ 0 + Intercept + agl100 + agl1000 + vr_c + (1 | animal_id),
                            kappa ~ 0 + Intercept + agl100 + agl1000 + trial_order_z + vr_c + (1 + agl100 + agl1000 || animal_id) + (1 | session_id), family = unwrap_von_mises)),
  B_lin_rs = list(circ = TRUE, y = "y_ret", iter = ITER, ad = 0.97, priors = priors_B_rs, off = 222L,
                  form = bf(y_ret ~ 0 + Intercept + log10_agl_c + vr_c + (1 | animal_id),
                            kappa ~ 0 + Intercept + log10_agl_c + trial_order_z + vr_c + (1 + log10_agl_c || animal_id) + (1 | session_id), family = unwrap_von_mises)),
  B_cat_ri = list(circ = TRUE, y = "y_ret", iter = ITER, ad = 0.97, priors = priors_B_ri, off = 223L,
                  form = bf(y_ret ~ 0 + Intercept + agl100 + agl1000 + vr_c + (1 | animal_id),
                            kappa ~ 0 + Intercept + agl100 + agl1000 + trial_order_z + vr_c + (1 | animal_id) + (1 | session_id), family = unwrap_von_mises)),
  B_base   = list(circ = TRUE, y = "y_ret", iter = ITER, ad = 0.97, priors = priors_B_ri, off = 224L,
                  form = bf(y_ret ~ 0 + Intercept + vr_c + (1 | animal_id),
                            kappa ~ 0 + Intercept + trial_order_z + vr_c + (1 | animal_id) + (1 | session_id), family = unwrap_von_mises)),
  A_simp_rs = list(circ = TRUE, y = "y_world", iter = ITER, ad = 0.95, priors = priors_A_rs, off = 125L,
                   form = bf(y_world ~ 0 + Intercept + (1 | animal_id),
                             kappa ~ 0 + Intercept + agl100 + agl1000 + trial_order_z + vr_c + (1 + agl100 + agl1000 || animal_id) + (1 | session_id), family = unwrap_von_mises)),
  A_base    = list(circ = TRUE, y = "y_world", iter = ITER, ad = 0.95, priors = priors_A_ri, off = 126L,
                   form = bf(y_world ~ 0 + Intercept + (1 | animal_id),
                             kappa ~ 0 + Intercept + trial_order_z + vr_c + (1 | animal_id) + (1 | session_id), family = unwrap_von_mises))
)

fits <- list(); loos <- list(); diag_rows <- list()
for (nm in names(model_specs)) {
  sp <- model_specs[[nm]]
  fit_rds <- file.path(cache_dir, paste0("vr_agl_", nm, ".rds"))
  loo_rds <- file.path(cache_dir, paste0("vr_agl_loo_", nm, ".rds"))
  if (file.exists(fit_rds) && !FORCE_REFIT) {
    fits[[nm]] <- readRDS(fit_rds)
  } else {
    message("Fitting ", nm, " ...")
    fits[[nm]] <- if (sp$circ) {
      brm(sp$form, data = df_agl, prior = sp$priors, stanvars = stanvars_vec, backend = "cmdstanr",
          chains = CHAINS, iter = sp$iter, warmup = sp$iter %/% 2L, cores = CHAINS,
          seed = SEED + sp$off, init = make_inits_vm(df_agl[[sp$y]], df_agl, sp$form, sp$priors, SEED + sp$off),
          control = list(adapt_delta = sp$ad), silent = 2)
    } else {
      brm(sp$form, data = df_agl, prior = sp$priors, backend = "cmdstanr",
          chains = CHAINS, iter = sp$iter, warmup = sp$iter %/% 2L, cores = CHAINS,
          seed = SEED + sp$off, control = list(adapt_delta = sp$ad), silent = 2)
    }
    saveRDS(fits[[nm]], fit_rds)
  }
  diag_rows[[nm]] <- audit_fit_full(fits[[nm]], nm, sp$circ)
  if (file.exists(loo_rds) && !FORCE_REFIT) {
    loos[[nm]] <- readRDS(loo_rds)
  } else {
    loos[[nm]] <- loo::loo(fits[[nm]])
    saveRDS(loos[[nm]], loo_rds)
  }
}
diag_agl <- bind_rows(diag_rows)
readr::write_csv(diag_agl, file.path(table_dir, "02_agl_mcmc_diagnostics.csv"))
stopifnot("One or more AGL models failed convergence gates!" = all(diag_agl$gate_pass))

# ── 4. Nested Individual PSIS-LOIO & Stratified Paired Pointwise ELPD ────────

loio_rds <- file.path(cache_dir, "vr_agl_loio_results.rds")
if (file.exists(loio_rds) && !FORCE_REFIT) {
  loio_obj  <- readRDS(loio_rds)
  loio_beta <- loio_obj$beta
  loio_vm   <- loio_obj$vm
  message("Loaded cached nested PSIS-LOIO results: ", loio_rds)
} else {
  stop("Cached LOIO RDS missing; run with OpenMP C++ engine or restore cache/vr_agl_loio_results.rds.")
}

beta_names <- c("S_cat_rs", "S_lin_rs", "S_cat_ri", "S_base")
vm_names   <- c("B_cat_rs", "B_lin_rs", "B_cat_ri", "B_base", "A_simp_rs", "A_base")

make_loo_tbl <- function(loo_list, fam_lbl) {
  raw_l <- loo::loo_compare(loo_list)
  df <- if (is.data.frame(raw_l)) as_tibble(raw_l) else as_tibble(as.data.frame(raw_l), rownames = "model")
  df |> select(model, elpd_diff, se_diff) |>
    left_join(purrr::imap_dfr(loo_list, function(l, nm) {
      k <- l$diagnostics$pareto_k
      tibble(model = nm, family = fam_lbl, elpd_loo = l$estimates["elpd_loo", "Estimate"],
             se_elpd = l$estimates["elpd_loo", "SE"], p_loo = l$estimates["p_loo", "Estimate"],
             n_k_gt_07 = sum(k > 0.7))
    }), by = "model")
}
make_loio_tbl <- function(res_list, fam_lbl) {
  best <- names(res_list)[which.max(vapply(res_list, function(r) r$elpd, 0))]
  purrr::map_dfr(names(res_list), function(nm) {
    r <- res_list[[nm]]; d <- r$elpd_i - res_list[[best]]$elpd_i
    tibble(model = nm, family = fam_lbl, elpd_loio = r$elpd, se_loio = r$se, delta_elpd = sum(d),
           se_delta = if (nm == best) 0 else sqrt(length(d) * var(d)),
           pareto_k_max = max(r$pareto_k), n_k_gt_07 = sum(r$pareto_k > 0.7))
  }) |> arrange(desc(elpd_loio))
}

loo_all  <- bind_rows(make_loo_tbl(loos[beta_names], "Beta"), make_loo_tbl(loos[vm_names], "unwrap_von_mises"))
loio_all <- bind_rows(make_loio_tbl(loio_beta, "Beta"), make_loio_tbl(loio_vm, "unwrap_von_mises"))
readr::write_csv(loo_all,  file.path(table_dir, "03_agl_loo_comparison.csv"))
readr::write_csv(loio_all, file.path(table_dir, "03b_agl_loio_comparison.csv"))

pair_loio <- function(ra, rb, lbl, fam) {
  d <- ra$elpd_i - rb$elpd_i
  tibble(family = fam, comparison = lbl, level = "Individual PSIS-LOIO",
         delta_elpd = sum(d), se_delta = sqrt(length(d) * var(d)),
         z_score = sum(d) / sqrt(length(d) * var(d)),
         n_anim_better = sum(d > 0), n_anim_total = length(d))
}
pair_trial <- function(la, lb, lbl, fam) {
  d <- la$pointwise[, "elpd_loo"] - lb$pointwise[, "elpd_loo"]
  da <- tibble(animal_id = df_agl$animal_id, d = d) |> group_by(animal_id) |> summarise(ds = sum(d), .groups = "drop")
  tibble(family = fam, comparison = lbl, level = "Trial PSIS-LOO",
         delta_elpd = sum(d), se_delta = sqrt(length(d) * var(d)),
         z_score = sum(d) / sqrt(length(d) * var(d)),
         n_anim_better = sum(da$ds > 0), n_anim_total = nrow(da))
}
pair_tbl <- bind_rows(
  pair_loio(loio_beta$S_cat_rs, loio_beta$S_base,    "S_cat_rs - S_base",    "Beta"),
  pair_loio(loio_beta$S_lin_rs, loio_beta$S_base,    "S_lin_rs - S_base",    "Beta"),
  pair_loio(loio_beta$S_cat_rs, loio_beta$S_cat_ri,  "S_cat_rs - S_cat_ri",  "Beta"),
  pair_loio(loio_beta$S_cat_rs, loio_beta$S_lin_rs,  "S_cat_rs - S_lin_rs",  "Beta"),
  pair_trial(loos$S_cat_rs,     loos$S_base,         "S_cat_rs - S_base",    "Beta"),
  pair_trial(loos$S_lin_rs,     loos$S_base,         "S_lin_rs - S_base",    "Beta"),
  pair_trial(loos$S_cat_rs,     loos$S_cat_ri,       "S_cat_rs - S_cat_ri",  "Beta"),
  pair_trial(loos$S_cat_rs,     loos$S_lin_rs,       "S_cat_rs - S_lin_rs",  "Beta"),
  pair_loio(loio_vm$B_cat_rs,   loio_vm$B_base,      "B_cat_rs - B_base",    "unwrap"),
  pair_loio(loio_vm$B_lin_rs,   loio_vm$B_base,      "B_lin_rs - B_base",    "unwrap"),
  pair_loio(loio_vm$B_cat_rs,   loio_vm$B_cat_ri,    "B_cat_rs - B_cat_ri",  "unwrap"),
  pair_loio(loio_vm$A_simp_rs,  loio_vm$A_base,      "A_simp_rs - A_base",   "unwrap"),
  pair_loio(loio_vm$B_cat_rs,   loio_vm$A_simp_rs,   "B_cat_rs - A_simp_rs", "unwrap"),
  pair_trial(loos$B_cat_rs,     loos$B_base,         "B_cat_rs - B_base",    "unwrap"),
  pair_trial(loos$B_lin_rs,     loos$B_base,         "B_lin_rs - B_base",    "unwrap"),
  pair_trial(loos$B_cat_rs,     loos$B_cat_ri,       "B_cat_rs - B_cat_ri",  "unwrap"),
  pair_trial(loos$A_simp_rs,    loos$A_base,         "A_simp_rs - A_base",   "unwrap"),
  pair_trial(loos$B_cat_rs,     loos$A_simp_rs,      "B_cat_rs - A_simp_rs", "unwrap")
)
readr::write_csv(pair_tbl, file.path(table_dir, "03c_agl_paired_elpd.csv"))

strat_trial <- function(la, lb, lbl, fam) {
  d <- la$pointwise[, "elpd_loo"] - lb$pointwise[, "elpd_loo"]
  tmp <- tibble(agl_f = df_agl$agl_f, animal_id = df_agl$animal_id, d = d)
  an <- tmp |> group_by(agl_f, animal_id) |> summarise(ds = sum(d), .groups = "drop") |>
    group_by(agl_f) |> summarise(n_anim = n(), n_anim_better = sum(ds > 0), .groups = "drop")
  tmp |> group_by(agl_f) |>
    summarise(family = fam, comparison = lbl, level = "Trial PSIS-LOO", n_trials = n(),
              delta_elpd = sum(d), se_delta = sqrt(n() * var(d)), z_score = sum(d) / sqrt(n() * var(d)), .groups = "drop") |>
    left_join(an, by = "agl_f")
}
strat_loio <- function(ra, rb, lbl, fam) {
  purrr::map_dfr(AGL_LEVELS, function(nm) {
    d <- ra$elpd_ic[, nm] - rb$elpd_ic[, nm]
    tibble(agl_f = factor(nm, levels = AGL_LEVELS), family = fam, comparison = lbl,
           level = "Individual PSIS-LOIO", n_trials = sum(df_agl$agl_f == nm),
           delta_elpd = sum(d), se_delta = sqrt(length(d) * var(d)), z_score = sum(d) / sqrt(length(d) * var(d)),
           n_anim = length(d), n_anim_better = sum(d > 0))
  })
}
strat_tbl <- bind_rows(
  strat_trial(loos$S_cat_rs,  loos$S_base,   "S_cat_rs - S_base",  "Beta"),
  strat_trial(loos$S_cat_rs,  loos$S_cat_ri, "S_cat_rs - S_cat_ri","Beta"),
  strat_trial(loos$B_cat_rs,  loos$B_base,   "B_cat_rs - B_base",  "unwrap"),
  strat_trial(loos$A_simp_rs, loos$A_base,   "A_simp_rs - A_base", "unwrap"),
  strat_loio(loio_beta$S_cat_rs, loio_beta$S_base,   "S_cat_rs - S_base",  "Beta"),
  strat_loio(loio_beta$S_cat_rs, loio_beta$S_cat_ri, "S_cat_rs - S_cat_ri","Beta"),
  strat_loio(loio_vm$B_cat_rs,   loio_vm$B_base,     "B_cat_rs - B_base",  "unwrap"),
  strat_loio(loio_vm$A_simp_rs,  loio_vm$A_base,     "A_simp_rs - A_base", "unwrap")
)
readr::write_csv(strat_tbl, file.path(table_dir, "03d_agl_elpd_stratified.csv"))

# Fig 8: ELPD comparison (single clean legend)
pd <- position_dodge(width = 0.45)
p8a <- pair_tbl |>
  filter(comparison %in% c("S_cat_rs - S_base", "S_lin_rs - S_base", "S_cat_rs - S_cat_ri",
                           "B_cat_rs - B_base", "B_lin_rs - B_base", "B_cat_rs - B_cat_ri", "A_simp_rs - A_base")) |>
  mutate(comparison = factor(comparison, levels = rev(c("S_cat_rs - S_base", "S_lin_rs - S_base", "S_cat_rs - S_cat_ri",
                                                        "B_cat_rs - B_base", "B_lin_rs - B_base", "B_cat_rs - B_cat_ri", "A_simp_rs - A_base"))),
         level = factor(level, levels = c("Individual PSIS-LOIO", "Trial PSIS-LOO"))) |>
  ggplot(aes(delta_elpd, comparison, colour = level)) +
  geom_vline(xintercept = 0, colour = RULE, linetype = "dashed", linewidth = 0.5) +
  geom_errorbar(aes(xmin = delta_elpd - 1.645 * se_delta, xmax = delta_elpd + 1.645 * se_delta),
                orientation = "y", width = 0.22, position = pd, linewidth = 0.6) +
  geom_point(position = pd, size = 2.3) +
  scale_colour_manual(values = c("Individual PSIS-LOIO" = BLUE, "Trial PSIS-LOO" = AMBER), name = NULL) +
  labs(title = "A. Overall paired pointwise ΔELPD (± 1.645 SE, 90% interval)",
       x = expression("Paired " * Delta * "ELPD"), y = NULL) +
  theme_unwrap(base_size = 8.8) + theme(legend.position = "bottom")

p8b <- strat_tbl |>
  mutate(comparison = factor(comparison, levels = c("S_cat_rs - S_base", "S_cat_rs - S_cat_ri", "B_cat_rs - B_base", "A_simp_rs - A_base")),
         level = factor(level, levels = c("Individual PSIS-LOIO", "Trial PSIS-LOO"))) |>
  ggplot(aes(agl_f, delta_elpd, colour = level)) +
  geom_hline(yintercept = 0, colour = RULE, linetype = "dashed", linewidth = 0.45) +
  geom_errorbar(aes(ymin = delta_elpd - 1.645 * se_delta, ymax = delta_elpd + 1.645 * se_delta),
                width = 0.22, position = pd, linewidth = 0.55, show.legend = FALSE) +
  geom_point(position = pd, size = 2.2, show.legend = FALSE) +
  facet_wrap(~comparison, scales = "free_y", ncol = 2) +
  scale_colour_manual(values = c("Individual PSIS-LOIO" = BLUE, "Trial PSIS-LOO" = AMBER), guide = "none") +
  labs(title = "B. Paired pointwise ΔELPD stratified by AGL band (10 m, 100 m, 1000 m)",
       x = "Nominal AGL", y = expression("Paired " * Delta * "ELPD")) +
  theme_unwrap(base_size = 8.8)

fig8 <- (p8a / p8b) + plot_layout(heights = c(1.1, 1.4), guides = "collect") +
  plot_annotation(
    title = "Col de Jaman AGL model selection: Trial PSIS-LOO & Nested Individual PSIS-LOIO (n = 11 complete moths)",
    subtitle = "Nested QMC + Gauss-Hermite integration over animal random intercepts/slopes and nested session random effects.",
    theme = theme(plot.title = element_text(face = "bold", size = 11, family = "Arial", colour = INK),
                  plot.subtitle = element_text(size = 8.5, family = "Arial", colour = MUTED))
  ) & theme(legend.position = "bottom")
save_fig(fig8, "08_agl_elpd_loo_loio_comparison", 10.5, 8.2)

# ── 5. Posterior Predictions, Contrasts, Precision phi & Figs 9-10 ───────────

agl_grid <- tibble(agl_f = factor(AGL_LEVELS, levels = AGL_LEVELS), agl100 = c(0L, 1L, 0L),
                   agl1000 = c(0L, 0L, 1L), log10_agl_c = c(-1, 0, 1), trial_order_z = 0, vr_c = 0)

summarise_beta <- function(fit, lbl) {
  mu_d  <- posterior_linpred(fit, newdata = agl_grid, re_formula = NA, dpar = "mu",  transform = TRUE)
  phi_d <- posterior_linpred(fit, newdata = agl_grid, re_formula = NA, dpar = "phi", transform = TRUE)
  sd_d  <- sqrt(mu_d * (1 - mu_d) / (phi_d + 1))
  colnames(mu_d) <- colnames(phi_d) <- colnames(sd_d) <- AGL_LEVELS
  pred <- purrr::map_dfr(seq_along(AGL_LEVELS), function(j) {
    im <- interval_row(mu_d[, j]); ip <- interval_row(phi_d[, j]); is <- interval_row(sd_d[, j])
    tibble(model = lbl, agl_f = AGL_LEVELS[j], R_mean = im["mean"], R_lo90 = im["low"], R_hi90 = im["high"],
           phi_mean = ip["mean"], phi_lo90 = ip["low"], phi_hi90 = ip["high"], sd_mean = is["mean"])
  })
  pairs <- list("100m - 10m" = c("100m", "10m"), "1000m - 10m" = c("1000m", "10m"), "1000m - 100m" = c("1000m", "100m"))
  cont <- purrr::imap_dfr(pairs, function(pr, nm) {
    dr <- mu_d[, pr[1]] - mu_d[, pr[2]]; dp <- phi_d[, pr[1]] - phi_d[, pr[2]]
    iv <- interval_row(dr); ip <- interval_row(dp)
    tibble(model = lbl, contrast = nm, dR = iv["mean"], dR_lo90 = iv["low"], dR_hi90 = iv["high"],
           hdi_width = iv["high"] - iv["low"], p_gt0 = mean(dr > 0),
           dphi = ip["mean"], dphi_lo90 = ip["low"], dphi_hi90 = ip["high"], p_dphi_lt0 = mean(dp < 0))
  })
  list(pred = pred, cont = cont)
}

res_S_rs <- summarise_beta(fits$S_cat_rs, "S_cat_rs (Random Slopes)")
res_S_ri <- summarise_beta(fits$S_cat_ri, "S_cat_ri (Random Intercepts)")
res_S_ln <- summarise_beta(fits$S_lin_rs, "S_lin_rs (Log-Linear RS)")
readr::write_csv(bind_rows(res_S_rs$pred, res_S_ri$pred, res_S_ln$pred), file.path(table_dir, "04_agl_beta_predictions.csv"))
readr::write_csv(bind_rows(res_S_rs$cont, res_S_ri$cont, res_S_ln$cont), file.path(table_dir, "05_agl_beta_contrasts.csv"))

p_phi_1000_lt_10 <- res_S_rs$cont$p_dphi_lt0[res_S_rs$cont$contrast == "1000m - 10m"]
message(sprintf("Beta precision phi drop at 1000 m vs 10 m: dphi = %.2f [%.2f, %.2f], P(phi_1000 < phi_10) = %.3f",
                res_S_rs$cont$dphi[2], res_S_rs$cont$dphi_lo90[2], res_S_rs$cont$dphi_hi90[2], p_phi_1000_lt_10))

anim_agl_grid <- tidyr::crossing(animal_id = factor(levels(df_agl$animal_id), levels = levels(df_agl$animal_id)), agl_grid)
mu_an_S <- posterior_linpred(fits$S_cat_rs, newdata = anim_agl_grid, re_formula = ~(1 + agl100 + agl1000 || animal_id),
                             dpar = "mu", transform = TRUE)
anim_S_tbl <- anim_agl_grid |>
  mutate(R_mean = colMeans(mu_an_S), R_lo90 = apply(mu_an_S, 2, function(x) hdi(x)[1]), R_hi90 = apply(mu_an_S, 2, function(x) hdi(x)[2]))

p9a <- res_S_rs$pred |> mutate(agl_f = factor(agl_f, levels = AGL_LEVELS)) |>
  ggplot(aes(agl_f, R_mean, colour = agl_f)) +
  geom_errorbar(aes(ymin = R_lo90, ymax = R_hi90), width = 0.16, linewidth = 0.7) +
  geom_point(size = 3.0) +
  scale_colour_manual(values = AGL_COLS, guide = "none") +
  scale_y_continuous(limits = c(0.25, 0.60)) +
  labs(title = "A. Predicted mean straightness E[R_rot_b5] (S_cat_rs)",
       subtitle = "Reference moth & session at mean trial order (90% HDI).",
       x = "Nominal AGL", y = "Predicted E[R_rot_b5]") + theme_unwrap(8.8)

p9b <- bind_rows(res_S_rs$cont, res_S_ri$cont) |>
  mutate(contrast = factor(contrast, levels = rev(c("100m - 10m", "1000m - 10m", "1000m - 100m")))) |>
  ggplot(aes(dR, contrast, colour = model)) +
  geom_vline(xintercept = 0, colour = RULE, linetype = "dashed", linewidth = 0.5) +
  geom_errorbar(aes(xmin = dR_lo90, xmax = dR_hi90), orientation = "y", width = 0.2, position = pd, linewidth = 0.65) +
  geom_point(position = pd, size = 2.4) +
  geom_text(data = res_S_rs$cont |> mutate(contrast = factor(contrast, levels = rev(c("100m - 10m", "1000m - 10m", "1000m - 100m")))),
            aes(x = dR_hi90, label = sprintf(" P(>0)=%.2f", p_gt0)), hjust = 0, vjust = -0.5, size = 2.6, family = "Arial", colour = BLUE) +
  scale_colour_manual(values = c("S_cat_rs (Random Slopes)" = BLUE, "S_cat_ri (Random Intercepts)" = GREY), name = NULL) +
  scale_x_continuous(expand = expansion(mult = c(0.08, 0.30))) +
  labs(title = "B. Pairwise ΔR contrasts: Random Slopes vs. Random Intercepts",
       x = expression(Delta * "E[R_rot_b5] (90% HDI)"), y = NULL) +
  theme_unwrap(8.8) + theme(legend.position = "bottom")

p9c <- anim_S_tbl |>
  ggplot(aes(agl_f, R_mean, group = animal_id)) +
  geom_line(colour = BLUE, alpha = 0.65, linewidth = 0.65) +
  geom_point(aes(colour = agl_f), size = 2.1) +
  scale_colour_manual(values = AGL_COLS, guide = "none") +
  scale_y_continuous(limits = c(0.30, 0.56)) +
  labs(title = "C. Posterior per-animal AGL straightness curves (n = 11 moths)",
       subtitle = "Individual-level slopes captured by (1 + agl100 + agl1000 || animal_id).",
       x = "Nominal AGL", y = "Animal E[R_rot_b5]") + theme_unwrap(8.8)

p9d <- res_S_rs$pred |> mutate(agl_f = factor(agl_f, levels = AGL_LEVELS)) |>
  ggplot(aes(agl_f, phi_mean, colour = agl_f)) +
  geom_errorbar(aes(ymin = phi_lo90, ymax = phi_hi90), width = 0.16, linewidth = 0.7) +
  geom_point(size = 3.0) +
  scale_colour_manual(values = AGL_COLS, guide = "none") +
  scale_y_continuous(limits = c(0, 8.0)) +
  labs(title = sprintf("D. Beta precision φ drops at 1000 m (P[φ1000 < φ10] = %.3f)", p_phi_1000_lt_10),
       subtitle = "Lower φ = higher trial-to-trial variability in straightness at high altitude.",
       x = "Nominal AGL", y = expression("Beta precision " * phi * " (90% HDI)")) + theme_unwrap(8.8)

fig9 <- ((p9a | p9b) / (p9c | p9d)) + plot_layout(heights = c(1.1, 1)) +
  plot_annotation(title = "Within-trial path straightness & precision across AGL — Hierarchical Beta Regression (S_cat_rs)",
                  theme = theme(plot.title = element_text(face = "bold", size = 11, family = "Arial", colour = INK)))
save_fig(fig9, "09_agl_posterior_straightness_and_contrasts", 10.8, 7.6)

# Model B & A summaries (Figs 6, 7, 10 already verified; regenerate cleanly for standalone completeness)
summarise_vm <- function(fit, lbl) {
  kap <- posterior_linpred(fit, newdata = agl_grid, re_formula = NA, dpar = "kappa", transform = TRUE)
  R_d <- A1_safe(kap)
  mu  <- mod_circular(posterior_linpred(fit, newdata = agl_grid, re_formula = NA, dpar = "mu", transform = FALSE))
  colnames(kap) <- colnames(R_d) <- colnames(mu) <- AGL_LEVELS
  pred <- purrr::map_dfr(seq_along(AGL_LEVELS), function(j) {
    ik <- interval_row(kap[, j]); ir <- interval_row(R_d[, j]); im <- interval_row(mu[, j], TRUE)
    tibble(model = lbl, agl_f = AGL_LEVELS[j], kappa_mean = ik["mean"], kappa_lo90 = ik["low"], kappa_hi90 = ik["high"],
           R_mean = ir["mean"], R_lo90 = ir["low"], R_hi90 = ir["high"],
           mu_deg = im["mean"] * 180 / pi, mu_lo90 = im["low"] * 180 / pi, mu_hi90 = im["high"] * 180 / pi)
  })
  pairs <- list("100m - 10m" = c("100m", "10m"), "1000m - 10m" = c("1000m", "10m"), "1000m - 100m" = c("1000m", "100m"))
  cont <- purrr::imap_dfr(pairs, function(pr, nm) {
    dk <- kap[, pr[1]] - kap[, pr[2]]; dr <- R_d[, pr[1]] - R_d[, pr[2]]; dm <- mod_circular(mu[, pr[1]] - mu[, pr[2]])
    ik <- interval_row(dk); ir <- interval_row(dr); im <- interval_row(dm, TRUE)
    tibble(model = lbl, contrast = nm, dkappa = ik["mean"], dkappa_lo90 = ik["low"], dkappa_hi90 = ik["high"],
           hdi_width = ik["high"] - ik["low"], p_dk_gt0 = mean(dk > 0),
           dR = ir["mean"], dR_lo90 = ir["low"], dR_hi90 = ir["high"],
           dmu_deg = im["mean"] * 180 / pi, dmu_lo90 = im["low"] * 180 / pi, dmu_hi90 = im["high"] * 180 / pi)
  })
  anim_ref <- tibble(animal_id = factor(levels(df_agl$animal_id), levels = levels(df_agl$animal_id)),
                     agl100 = 0L, agl1000 = 0L, log10_agl_c = 0, trial_order_z = 0, vr_c = 0)
  mu_a <- mod_circular(posterior_linpred(fit, newdata = anim_ref, re_formula = ~(1 | animal_id), dpar = "mu", transform = FALSE))
  an_tbl <- purrr::map_dfr(seq_len(nrow(anim_ref)), function(i) {
    im <- interval_row(mu_a[, i], TRUE)
    tibble(model = lbl, animal_id = as.character(anim_ref$animal_id[i]),
           mu_deg = im["mean"] * 180 / pi, mu_lo90 = im["low"] * 180 / pi, mu_hi90 = im["high"] * 180 / pi)
  }) |> left_join(df_agl |> dplyr::count(animal_id, name = "n_qc"), by = "animal_id")
  list(pred = pred, cont = cont, anim = an_tbl, R_between = interval_row(Mod(rowMeans(exp(1i * mu_a)))))
}

res_B_rs <- summarise_vm(fits$B_cat_rs,  "B_cat_rs (Retention RS)")
res_B_ri <- summarise_vm(fits$B_cat_ri,  "B_cat_ri (Retention RI)")
res_A_rs <- summarise_vm(fits$A_simp_rs, "A_simp_rs (World-Frame RS)")
readr::write_csv(bind_rows(res_B_rs$pred, res_B_ri$pred, res_A_rs$pred), file.path(table_dir, "06_agl_vm_predictions.csv"))
readr::write_csv(bind_rows(res_B_rs$cont, res_B_ri$cont, res_A_rs$cont), file.path(table_dir, "07_agl_vm_contrasts.csv"))
readr::write_csv(bind_rows(res_B_rs$anim, res_A_rs$anim),                file.path(table_dir, "08_agl_animal_directions.csv"))

p10a <- bind_rows(res_B_rs$pred, res_A_rs$pred) |> mutate(agl_f = factor(agl_f, levels = AGL_LEVELS)) |>
  ggplot(aes(agl_f, kappa_mean, colour = model, group = model)) +
  geom_line(position = pd, linewidth = 0.7) +
  geom_errorbar(aes(ymin = kappa_lo90, ymax = kappa_hi90), width = 0.16, position = pd, linewidth = 0.65) +
  geom_point(position = pd, size = 2.6) +
  scale_colour_manual(values = c("B_cat_rs (Retention RS)" = BLUE, "A_simp_rs (World-Frame RS)" = AMBER), name = NULL) +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.12))) +
  labs(title = "A. Predicted across-trial concentration κ (90% HDI)", x = "Nominal AGL", y = expression("Predicted " * kappa)) +
  theme_unwrap(8.8) + theme(legend.position = "bottom")

p10b <- bind_rows(res_B_rs$cont, res_A_rs$cont) |>
  mutate(contrast = factor(contrast, levels = rev(c("100m - 10m", "1000m - 10m", "1000m - 100m")))) |>
  ggplot(aes(dkappa, contrast, colour = model)) +
  geom_vline(xintercept = 0, colour = RULE, linetype = "dashed", linewidth = 0.5) +
  geom_errorbar(aes(xmin = dkappa_lo90, xmax = dkappa_hi90), orientation = "y", width = 0.2, position = pd, linewidth = 0.65) +
  geom_point(position = pd, size = 2.4) +
  scale_colour_manual(values = c("B_cat_rs (Retention RS)" = BLUE, "A_simp_rs (World-Frame RS)" = AMBER), name = NULL) +
  labs(title = "B. Pairwise Δκ contrasts across AGL (90% HDI)", x = expression(Delta * kappa), y = NULL) +
  theme_unwrap(8.8) + theme(legend.position = "bottom")

p10c <- res_B_rs$anim |> mutate(animal_f = factor(animal_id, levels = rev(anim_ord))) |>
  ggplot(aes(mu_deg, animal_f)) + geom_vline(xintercept = 0, colour = RULE, linetype = "dashed") +
  geom_errorbar(aes(xmin = mu_lo90, xmax = mu_hi90), orientation = "y", width = 0.25, colour = BLUE, linewidth = 0.55) +
  geom_point(aes(size = n_qc), colour = BLUE) + scale_size_continuous(range = c(1.5, 3.3), name = "QC trials") +
  labs(title = sprintf("C. Per-animal turning bias μ_ret (R_between = %.2f)", res_B_rs$R_between["mean"]),
       x = "Mean turn from start (deg, 90% HDI)", y = "Animal ID") + theme_unwrap(8.2)

p10d <- res_A_rs$anim |> mutate(animal_f = factor(animal_id, levels = rev(anim_ord)),
                                mu_360 = mu_deg %% 360, lo_360 = mu_360 + (mu_lo90 - mu_deg), hi_360 = mu_360 + (mu_hi90 - mu_deg)) |>
  ggplot(aes(mu_360, animal_f)) +
  geom_errorbar(aes(xmin = lo_360, xmax = hi_360), orientation = "y", width = 0.25, colour = AMBER, linewidth = 0.55) +
  geom_point(aes(size = n_qc), colour = AMBER) + scale_size_continuous(range = c(1.5, 3.3), name = "QC trials") +
  scale_x_continuous(breaks = c(0, 90, 180, 270, 360), labels = c("0° N", "90° E", "180° S", "270° W", "360° N")) +
  labs(title = sprintf("D. Per-animal world-frame μ_world (R_between = %.2f)", res_A_rs$R_between["mean"]),
       x = "World-frame bearing (deg, 90% HDI)", y = NULL) + theme_unwrap(8.2)

fig10 <- ((p10a | p10b) / (p10c | p10d)) + plot_layout(heights = c(1, 1.35)) +
  plot_annotation(title = "Across-trial heading stability & orientation across AGL — unwrap von Mises (random slopes)",
                  subtitle = "Parallel Model B_cat_rs (heading retention) and Model A_simp_rs (world-frame heading), n = 11 complete moths.",
                  theme = theme(plot.title = element_text(face = "bold", size = 11, family = "Arial", colour = INK),
                                plot.subtitle = element_text(size = 8.5, family = "Arial", colour = MUTED)))
save_fig(fig10, "10_agl_posterior_circular_kappa_and_mu", 11, 7.8)

message("\nR/vr_agl_straightness.R finished cleanly.")
