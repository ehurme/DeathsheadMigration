# Pluralistic multiverse & specification curve analysis for MATREX VR moth
# flight-choice experiments (Landscape x Stars x Milky Way).
#
# Implements the multiverse recommendation of Yang, Pan, Warton & Nakagawa
# (2026), Nature Reviews Biodiversity (Fig. 1 & Recommendation), testing whether
# cue effects on path straightness remain robust across defensible combinations
# of:
#   - Flight quality-control thresholds (min_prop_flying, max_flight_stops)
#   - Post-teleportation burn-in trimming (0, 5, 10 s)
#   - Straightness metric (orientation resultant R_rot vs path straightness S_path)
#   - Time-of-day adjustment (Fourier harmonics vs Mundlak between/within)
#   - Model & dependence class (Beta GLMM RI, Location-Scale Beta GLMM,
#     Beta GLMM + AR1, Logit-LMM + CR2 RVE, Marginal GEE AR1, Within-moth FE)
#
# Note on estimands (Yang et al. 2026, p. 10 & 14-15):
#   Conditional models (Beta GLMM, logit-LMM, within-moth FE) and marginal
#   models (GEE) target different population quantities under a logit link
#   (marginal coefficients are attenuated toward zero relative to conditional
#   ones when random-effect variance is large). Comparing them side by side
#   illuminates both robustness and how inference shifts across estimands.

library(tidyverse)
library(glmmTMB)
library(lme4)

# Load helper functions only (the flag stops vr_model_cues.R running its own
# pipeline; it is removed again even if sourcing fails).
.vr_flag_preset <- isTRUE(get0("vr_sourcing_helpers", envir = globalenv()))
assign("vr_sourcing_helpers", TRUE, envir = globalenv())
tryCatch(source("R/vr_model_cues.R"),
         finally = if (!.vr_flag_preset) rm("vr_sourcing_helpers", envir = globalenv()))

# ── Config ────────────────────────────────────────────────────────────────────

input_rds       <- "cache/vr_trials_summary.rds"
multiverse_rds  <- "cache/vr_multiverse_results.rds"
multiverse_csv  <- "cache/vr_multiverse_results.csv"
plot_dir        <- "cache/vr_plots"

# Code binary cues as -0.5 / +0.5 so that, in the factorial model, each cue
# coefficient is its effect averaged over the other cues (and each interaction
# coefficient is the difference-in-differences). With 0/1 treatment coding,
# `landscape` would only be the landscape effect when stars = milkyway = 0.
effect_code_cues <- TRUE

# Defensible analytical decision grid (edit to expand or narrow)
spec_grid <- tidyr::crossing(
  min_prop_flying  = c(0.85, 0.90, 0.95),
  max_flight_stops = c(1L, 2L, 5L),
  burn_in_sec      = c(0L, 5L, 10L),
  metric           = c("R_rot", "S_path"),
  tod_spec         = c("fourier", "mundlak"),
  model_class      = c(
    "beta_glmm_ri",
    "beta_glmm_disp",
    "beta_glmm_ar1",
    "lmm_logit_cr2",
    "gee_ar1",
    "fe_within"
  )
)

# Model classes that need an optional package. Drop them (loudly) if it is
# missing, rather than silently producing no estimates for that class.
optional_pkgs <- c(lmm_logit_cr2 = "clubSandwich", gee_ar1 = "geepack", fe_within = "fixest")
missing_pkgs  <- optional_pkgs[!vapply(optional_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs) > 0) {
  warning("Dropping model classes whose packages are not installed: ",
          paste0(names(missing_pkgs), " (", missing_pkgs, ")", collapse = ", "),
          "\n  Install with: install.packages(c(",
          paste0('"', unique(missing_pkgs), '"', collapse = ", "), "))",
          call. = FALSE)
  spec_grid <- spec_grid |> filter(!model_class %in% names(missing_pkgs))
}

# Identify the primary (pre-registered) specification to highlight on curves
is_primary_spec <- function(df) {
  df$min_prop_flying == 0.90 &
    df$max_flight_stops == 2L &
    df$burn_in_sec == 5L &
    df$metric == "R_rot" &
    df$tod_spec == "fourier" &
    df$model_class == "beta_glmm_disp"
}

# ── Helper: fit one model specification and return tidy cue coefficients ──────

extract_cue_terms <- function(coef_tbl, design_mode) {
  if (is.null(coef_tbl) || nrow(coef_tbl) == 0) return(NULL)
  if (design_mode == "factorial") {
    pat <- "^(landscape|stars|milkyway)"
  } else {
    pat <- "^condition"
  }
  coef_tbl |>
    filter(grepl(pat, term))
}

# Tidy conditional-model coefficients from a glmmTMB fit. Returns NULL unless
# the optimiser converged AND the Hessian is positive-definite (otherwise SEs
# are NaN and the spec would be miscounted as "uncertain").
tidy_glmmTMB_cond <- function(mod) {
  if (is.null(mod) || mod$fit$convergence != 0 || !isTRUE(mod$sdr$pdHess)) return(NULL)
  co <- summary(mod)$coefficients$cond
  tibble(
    term     = rownames(co),
    estimate = co[, "Estimate"],
    se       = co[, "Std. Error"],
    p_value  = co[, "Pr(>|z|)"],
    estimand = "conditional"
  )
}

fit_one_specification <- function(df_qc, model_class, tod_spec) {
  cue_info <- build_cue_rhs(df_qc)
  cov_rhs  <- build_covariate_rhs(df_qc, mundlak = (tod_spec == "mundlak"))
  re_rhs   <- build_base_re_rhs(df_qc)
  beta_fam <- glmmTMB::beta_family(link = "logit")
  fixed    <- paste0(cue_info$rhs, " + ", cov_rhs)

  res <- NULL

  if (model_class == "beta_glmm_ri") {
    f   <- stats::as.formula(paste0("y_beta ~ ", fixed, " + ", re_rhs))
    mod <- safe_glmmTMB(f, data = df_qc, family = beta_fam, label = "mv_beta_ri")
    res <- tidy_glmmTMB_cond(mod)

  } else if (model_class == "beta_glmm_disp") {
    f      <- stats::as.formula(paste0("y_beta ~ ", fixed, " + ", re_rhs))
    disp_f <- stats::as.formula(paste0("~ ", cue_info$rhs))
    mod    <- safe_glmmTMB(f, data = df_qc, family = beta_fam,
                           dispformula = disp_f, label = "mv_beta_disp")
    res    <- tidy_glmmTMB_cond(mod)

  } else if (model_class == "beta_glmm_ar1") {
    # The AR(1) process is per session, so drop the session random intercept
    # (a constant session offset is nearly confounded with a high-rho AR1 and
    # drives rho -> 1 / singular fits). Animal intercept stays.
    re_ar1 <- gsub("(1 | animal_id / session_id)", "(1 | animal_id)", re_rhs, fixed = TRUE)
    f <- stats::as.formula(paste0(
      "y_beta ~ ", fixed, " + ", re_ar1, " + ar1(trial_fac + 0 | session_id)"
    ))
    mod <- safe_glmmTMB(f, data = df_qc, family = beta_fam, label = "mv_beta_ar1")
    res <- tidy_glmmTMB_cond(mod)

  } else if (model_class == "lmm_logit_cr2") {
    # clubSandwich's lmerMod method needs strictly nested random effects, so
    # crossed terms (experiment date, VR rig) are dropped for this class; the
    # CR2 cluster-robust SEs by animal cover remaining dependence.
    re_nested <- gsub(" \\+ \\(1 \\| (experiment_date|vr)\\)", "", re_rhs)
    f   <- stats::as.formula(paste0("y_logit ~ ", fixed, " + ", re_nested))
    mod <- tryCatch(suppressWarnings(lme4::lmer(f, data = df_qc, REML = TRUE)),
                    error = function(e) { message("  [fail] mv_lmm: ", conditionMessage(e)); NULL })
    if (!is.null(mod)) {
      ct <- tryCatch(
        # Cluster vector taken from the model frame so it matches rows lmer kept
        clubSandwich::coef_test(mod, vcov = "CR2", cluster = mod@frame$animal_id,
                                test = "Satterthwaite"),
        error = function(e) { message("  [fail] mv_lmm CR2: ", conditionMessage(e)); NULL }
      )
      if (!is.null(ct)) {
        res <- tibble(
          term     = if ("Coef" %in% names(ct)) as.character(ct$Coef) else rownames(ct),
          estimate = ct$beta,
          se       = ct$SE,
          p_value  = ct$p_Satt,
          estimand = "conditional (CR2 RVE)"
        )
      }
    }

  } else if (model_class == "gee_ar1") {
    df_gee <- df_qc |> arrange(animal_id, trial_order)
    f <- stats::as.formula(paste0("y_beta ~ ", fixed))
    mod <- tryCatch(
      # binomial variance on a proportion = quasi-likelihood; geeglm estimates
      # the scale parameter, so this is equivalent to quasibinomial (which
      # geepack does not accept as a family name).
      suppressWarnings(geepack::geeglm(
        formula = f, data = df_gee, id = animal_id, waves = trial_order,
        family = stats::binomial(link = "logit"), corstr = "ar1"
      )),
      error = function(e) { message("  [fail] mv_gee: ", conditionMessage(e)); NULL }
    )
    if (!is.null(mod)) {
      co <- summary(mod)$coefficients
      res <- tibble(
        term     = rownames(co),
        estimate = co[, "Estimate"],
        se       = co[, "Std.err"],
        p_value  = co[, "Pr(>|W|)"],
        estimand = "marginal (GEE)"
      )
    }

  } else if (model_class == "fe_within") {
    # Use the same covariates as the other classes so tod_spec actually changes
    # this model (previously both tod_spec values gave identical duplicate
    # specs). Time-invariant covariates (e.g. sex) are dropped by fixest as
    # collinear with the animal fixed effect.
    f <- stats::as.formula(paste0("y_logit ~ ", fixed, " | animal_id"))
    mod <- tryCatch(
      suppressMessages(suppressWarnings(fixest::feols(f, data = df_qc, cluster = ~animal_id))),
      error = function(e) { message("  [fail] mv_fe: ", conditionMessage(e)); NULL }
    )
    if (!is.null(mod)) {
      co <- fixest::coeftable(mod)
      res <- tibble(
        term     = rownames(co),
        estimate = co[, 1],
        se       = co[, 2],
        p_value  = co[, 4],
        estimand = "within-moth (FE)"
      )
    }
  }

  out <- extract_cue_terms(res, cue_info$mode)
  if (!is.null(out) && nrow(out) > 0) {
    out <- out |>
      mutate(
        ci_low  = estimate - 1.96 * se,
        ci_high = estimate + 1.96 * se
      )
  }
  out
}

# ── Run multiverse across all specifications ──────────────────────────────────

run_multiverse <- function(trials_df, grid = spec_grid) {
  # Cache prepared datasets by unique data-processing slice to avoid redundant work
  data_slices <- grid |>
    distinct(min_prop_flying, max_flight_stops, burn_in_sec, metric)

  message("Preparing ", nrow(data_slices), " data-processing slices across ",
          nrow(grid), " total specifications...")

  slice_cache <- list()
  for (i in seq_len(nrow(data_slices))) {
    s <- data_slices[i, ]
    resp_col <- paste0(s$metric, "_b", s$burn_in_sec)
    if (!resp_col %in% names(trials_df)) {
      warning("Response column ", resp_col, " not in trials data; skipping that slice.",
              call. = FALSE)
      next
    }
    key <- paste(s$min_prop_flying, s$max_flight_stops, s$burn_in_sec, s$metric, sep = "|")
    prepped <- prepare_cue_data(
      trials_df,
      response_col = resp_col,
      min_fly      = s$min_prop_flying,
      max_stops    = s$max_flight_stops
    )
    df_qc <- prepped$qc_trials
    if (effect_code_cues) {
      df_qc <- df_qc |>
        mutate(across(any_of(c("landscape", "stars", "milkyway")), \(x) as.numeric(x) - 0.5))
    }
    slice_cache[[key]] <- df_qc
  }
  if (length(slice_cache) == 0) stop("No data slices could be prepared.")
  first_slice <- slice_cache[[1L]]
  first_mode  <- build_cue_rhs(first_slice)$mode
  message("  Design mode: ", first_mode,
          " | e.g. first slice: ", nrow(first_slice), " QC trials, ",
          dplyr::n_distinct(first_slice$animal_id), " animals, ",
          dplyr::n_distinct(first_slice$condition), " conditions")
  if (first_mode == "condition" && dplyr::n_distinct(first_slice$condition) < 2L) {
    stop("Only one cue condition survives (", unique(first_slice$condition), "). ",
         "The cue mapping in the trials RDS is probably stale: re-run R/vr_extract_trials.R.")
  }

  results <- vector("list", nrow(grid))
  for (i in seq_len(nrow(grid))) {
    row <- grid[i, ]
    key <- paste(row$min_prop_flying, row$max_flight_stops, row$burn_in_sec, row$metric, sep = "|")
    df_qc <- slice_cache[[key]]
    if (is.null(df_qc) || nrow(df_qc) < 15L || dplyr::n_distinct(df_qc$animal_id) < 3L) {
      next
    }
    est <- fit_one_specification(df_qc, row$model_class, row$tod_spec)
    if (!is.null(est) && nrow(est) > 0) {
      results[[i]] <- est |>
        mutate(
          spec_id          = i,
          min_prop_flying  = row$min_prop_flying,
          max_flight_stops = row$max_flight_stops,
          burn_in_sec      = row$burn_in_sec,
          metric           = row$metric,
          tod_spec         = row$tod_spec,
          model_class      = row$model_class,
          n_trials         = nrow(df_qc),
          n_animals        = dplyr::n_distinct(df_qc$animal_id)
        )
    }
    if (i %% 25L == 0L || i == nrow(grid)) {
      message(sprintf("  Completed %d / %d specifications", i, nrow(grid)))
    }
  }

  mv <- bind_rows(results)
  if (nrow(mv) == 0) {
    stop("No specification produced estimates (all skipped or failed). ",
         "Check the [fail]/[warn] messages above.")
  }
  n_ok <- mv |> distinct(spec_id, model_class) |> dplyr::count(model_class, name = "n_specs_ok")
  message("Specifications with estimates, by model class:")
  print(n_ok)
  mv |>
    mutate(
      is_primary = is_primary_spec(pick(everything())),
      sig_dir = case_when(
        p_value < 0.05 & estimate > 0 ~ "Positive (p < 0.05)",
        p_value < 0.05 & estimate < 0 ~ "Negative (p < 0.05)",
        TRUE                          ~ "Uncertain (p >= 0.05)"
      )
    )
}

# ── Summary & Specification Curve Plot (Simonsohn et al. 2020) ────────────────

summarise_multiverse <- function(mv) {
  mv |>
    group_by(term) |>
    summarise(
      n_specs         = n(),
      median_est      = stats::median(estimate, na.rm = TRUE),
      q25_est         = stats::quantile(estimate, 0.25, na.rm = TRUE),
      q75_est         = stats::quantile(estimate, 0.75, na.rm = TRUE),
      pct_positive    = 100 * mean(estimate > 0, na.rm = TRUE),
      pct_sig_pos     = 100 * mean(estimate > 0 & p_value < 0.05, na.rm = TRUE),
      pct_sig_neg     = 100 * mean(estimate < 0 & p_value < 0.05, na.rm = TRUE),
      primary_est     = estimate[is_primary][1L],
      primary_p       = p_value[is_primary][1L],
      .groups         = "drop"
    )
}

plot_specification_curve <- function(mv, focal_term) {
  sub <- mv |>
    filter(term == focal_term) |>
    arrange(estimate) |>
    mutate(rank = row_number())

  if (nrow(sub) == 0) {
    warning("No multiverse specifications found for term: ", focal_term)
    return(NULL)
  }

  pal <- c(
    "Positive (p < 0.05)"   = "#1b7837",
    "Negative (p < 0.05)"   = "#b2182b",
    "Uncertain (p >= 0.05)" = "#878787"
  )

  p_top <- ggplot(sub, aes(x = rank, y = estimate, colour = sig_dir)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey30") +
    geom_linerange(aes(ymin = ci_low, ymax = ci_high), alpha = 0.45, linewidth = 0.5) +
    geom_point(size = 1.6) +
    geom_point(data = sub |> filter(is_primary),
               shape = 21, size = 3.2, fill = "gold", colour = "black", stroke = 0.9) +
    scale_colour_manual(values = pal, name = NULL) +
    labs(
      title    = paste("Specification Curve:", focal_term),
      subtitle = "Logit-scale cue effect (95% CI). Gold circle = primary specification.",
      x        = NULL,
      y        = "Effect estimate (logit scale)"
    ) +
    theme_light(base_size = 11) +
    theme(
      legend.position  = "top",
      axis.text.x      = element_blank(),
      axis.ticks.x     = element_blank(),
      panel.grid.minor = element_blank()
    )

  # Bottom panel: indicator matrix of analytical decisions
  ind <- sub |>
    transmute(
      rank,
      sig_dir,
      `Flight >= 85%`   = min_prop_flying == 0.85,
      `Flight >= 90%`   = min_prop_flying == 0.90,
      `Flight >= 95%`   = min_prop_flying == 0.95,
      `Stops <= 1`      = max_flight_stops == 1L,
      `Stops <= 2`      = max_flight_stops == 2L,
      `Stops <= 5`      = max_flight_stops == 5L,
      `Burn-in 0s`      = burn_in_sec == 0L,
      `Burn-in 5s`      = burn_in_sec == 5L,
      `Burn-in 10s`     = burn_in_sec == 10L,
      `Metric: R_rot`   = metric == "R_rot",
      `Metric: S_path`  = metric == "S_path",
      `ToD: Fourier`    = tod_spec == "fourier",
      `ToD: Mundlak`    = tod_spec == "mundlak",
      `Beta GLMM (RI)`  = model_class == "beta_glmm_ri",
      `Beta GLMM (Disp)` = model_class == "beta_glmm_disp",
      `Beta GLMM (AR1)` = model_class == "beta_glmm_ar1",
      `LMM logit (CR2)` = model_class == "lmm_logit_cr2",
      `GEE (AR1)`       = model_class == "gee_ar1",
      `Within-moth FE`  = model_class == "fe_within"
    ) |>
    pivot_longer(-c(rank, sig_dir), names_to = "choice", values_to = "active") |>
    filter(active) |>
    mutate(choice = factor(choice, levels = rev(unique(choice))))

  p_bot <- ggplot(ind, aes(x = rank, y = choice, colour = sig_dir)) +
    geom_point(size = 1.2, alpha = 0.85) +
    scale_colour_manual(values = pal, guide = "none") +
    labs(x = "Specification (ranked by effect size)", y = NULL) +
    theme_light(base_size = 10) +
    theme(panel.grid.minor = element_blank())

  if (requireNamespace("patchwork", quietly = TRUE)) {
    patchwork::wrap_plots(p_top, p_bot, ncol = 1, heights = c(1.2, 1.4))
  } else if (requireNamespace("cowplot", quietly = TRUE)) {
    cowplot::plot_grid(p_top, p_bot, ncol = 1, align = "v", rel_heights = c(1.2, 1.4))
  } else {
    p_top
  }
}

# ── Execute when run directly ─────────────────────────────────────────────────

# (Previously guarded by sys.nframe() == 0, which is FALSE under RStudio's
# Source button, so nothing below ran.)
if (!isTRUE(get0("vr_sourcing_helpers", envir = globalenv()))) {
  if (!file.exists(input_rds)) {
    stop("Extracted trials RDS not found: ", input_rds,
         "\nRun R/vr_extract_trials.R first.")
  }
  trials_df <- readRDS(input_rds)
  mv_df     <- run_multiverse(trials_df)
  mv_sum    <- summarise_multiverse(mv_df)

  print(mv_sum, n = Inf)

  saveRDS(list(results = mv_df, summary = mv_sum), multiverse_rds)
  readr::write_csv(mv_df, multiverse_csv)
  message("Saved multiverse results to ", multiverse_rds)

  dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
  for (trm in unique(mv_df$term)) {
    plt <- plot_specification_curve(mv_df, trm)
    if (!is.null(plt)) {
      fname <- paste0("spec_curve_", gsub("[^A-Za-z0-9]+", "_", trm), ".png")
      ggsave(file.path(plot_dir, fname), plt, width = 9, height = 8, dpi = 200)
    }
  }
}
