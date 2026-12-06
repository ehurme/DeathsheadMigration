# Hierarchical, diagnostic, and robust modeling framework for MATREX VR moth
# flight-choice experiments (Landscape x Stars x Milky Way).
#
# Structure operationalizes Yang, Pan, Warton & Nakagawa (2026),
# "Robust statistical modelling and inference for conservation biology",
# Nature Reviews Biodiversity:
#   - Stage 0: Attrition / flight-QC selection bias check (Binomial GLMM).
#   - Stage 1: Mechanistic hierarchical Beta / Ordered-Beta GLMMs (glmmTMB)
#              with location-scale dispersion, random slopes, AR(1)/OU temporal
#              autocorrelation, circadian Fourier harmonics, and Mundlak
#              between/within time-of-day decomposition.
#   - Stage 2: DHARMa simulation-based residual diagnostics (uniformity,
#              dispersion, outliers, and within-session temporal autocorrelation)
#              plus conditional (emmeans) and marginal (marginaleffects) contrasts.
#   - Stage 3: Bearing-maintenance / active compass reorientation models
#              (after post-trial teleportation & random heading reset) and
#              migratory-motivation moderation.
#   - Stage 4: Complementary robust & resampling inference (Table 2 of Yang et al.):
#              glmmTMB cluster sandwich, logit-LMM + CR2 small-sample RVE
#              (clubSandwich), marginal GEE with AR(1) (geepack), within-moth
#              fixed-effects estimator (fixest), cluster block bootstrap, and
#              an optional Bayesian distributional brms template.

library(tidyverse)
library(glmmTMB)
library(lme4)

# Optional packages (checked gracefully with requireNamespace)
# - emmeans         (conditional predicted means & pairwise contrasts)
# - DHARMa          (residual & temporal autocorrelation diagnostics)
# - performance     (Nakagawa R2, ICC, singularity/convergence checks)
# - marginaleffects (population-averaged marginal comparisons from GLMM)
# - clubSandwich    (small-sample CR2 cluster-robust SEs for LMM)
# - geepack         (marginal GEE with AR1 working correlation)
# - fixest          (within-moth fixed-effects estimator with clustered SEs)
# - brms            (optional Bayesian distributional GLMM)

# ── Config ────────────────────────────────────────────────────────────────────

input_rds    <- "cache/vr_trials_summary.rds"
results_rds  <- "cache/vr_cue_models_results.rds"
plot_dir     <- "cache/vr_plots"

# Primary QC & response settings (varied systematically in R/vr_multiverse.R)
min_prop_flying  <- 0.90
max_flight_stops <- 2L
min_duration_sec <- 20
primary_response <- "R_rot_b5"   # Post-5s-burn-in time-weighted orientation R
min_reset_deg    <- 30           # Min random heading offset to test active reorientation

# Cluster bootstrap replicates (set higher, e.g. 1000, for final manuscript)
n_boot_clusters  <- 300L
boot_seed        <- 20261204L

# Set TRUE to also fit the Bayesian distributional Beta GLMM via brms
run_brms_model   <- FALSE

# ── Helpers ───────────────────────────────────────────────────────────────────

# Smithson & Verkuilen (2006) squeeze for strict (0, 1) Beta / logit transforms
squeeze_unit_interval <- function(y) {
  n <- sum(is.finite(y))
  if (n <= 1L) return(y)
  (y * (n - 1) + 0.5) / n
}

# Safely detect whether all 8 cells of 2x2x2 (landscape x stars x milkyway) exist
is_full_factorial <- function(df, min_per_cell = 3L) {
  if (!all(c("landscape", "stars", "milkyway") %in% names(df))) return(FALSE)
  if (any(is.na(df$landscape) | is.na(df$stars) | is.na(df$milkyway))) return(FALSE)
  cell_counts <- df |>
    dplyr::count(landscape, stars, milkyway)   # mclust masks count()
  nrow(cell_counts) == 8L && all(cell_counts$n >= min_per_cell)
}

# Build cue fixed-effects RHS string depending on design completeness
build_cue_rhs <- function(df) {
  if (is_full_factorial(df)) {
    list(
      mode = "factorial",
      rhs  = "landscape * stars * milkyway"
    )
  } else {
    list(
      mode = "condition",
      rhs  = "condition"
    )
  }
}

# Build covariate fixed-effects RHS respecting level counts (Gomes 2022 rule:
# grouping factors with < 5 levels belong as fixed effects, not random effects)
build_covariate_rhs <- function(df, mundlak = FALSE) {
  terms <- c("trial_order_z")
  if (dplyr::n_distinct(df$trial_order) >= 5L) {
    terms <- c(terms, "I(trial_order_z^2)")
  }
  if (mundlak) {
    terms <- c(terms, "sess_tod_sin1", "sess_tod_cos1", "elapsed_min_z")
  } else {
    terms <- c(terms, "tod_sin1", "tod_cos1")
    # Add 2nd circadian harmonic only if sampling spans >= 12 h of the day
    hr_span <- diff(range(df$hour_of_day, na.rm = TRUE))
    if (is.finite(hr_span) && hr_span >= 12) {
      terms <- c(terms, "tod_sin2", "tod_cos2")
    }
  }
  # VR rig as fixed effect when 2..4 rigs exist
  if ("vr" %in% names(df) && dplyr::n_distinct(na.omit(df$vr)) >= 2L &&
      dplyr::n_distinct(na.omit(df$vr)) < 5L) {
    terms <- c(terms, "vr")
  }
  # Sex as fixed effect when >= 2 levels have at least 3 trials each
  if ("sex" %in% names(df)) {
    sex_tab <- table(df$sex)
    if (sum(sex_tab >= 3L) >= 2L) {
      terms <- c(terms, "sex")
    }
  }
  paste(terms, collapse = " + ")
}

# Build base hierarchical random-effects string based on actual data hierarchy
build_base_re_rhs <- function(df) {
  re <- character(0)
  n_animals  <- dplyr::n_distinct(df$animal_id)
  n_sessions <- dplyr::n_distinct(df$session_id)
  if (n_sessions > n_animals && n_animals >= 3L) {
    re <- c(re, "(1 | animal_id / session_id)")
  } else {
    re <- c(re, "(1 | animal_id)")
  }
  # Crossed date random intercept only if >= 5 experiment dates (Gomes 2022)
  if ("experiment_date" %in% names(df) && dplyr::n_distinct(df$experiment_date) >= 5L) {
    re <- c(re, "(1 | experiment_date)")
  }
  # VR rig as random intercept only if >= 5 rigs
  if ("vr" %in% names(df) && dplyr::n_distinct(na.omit(df$vr)) >= 5L) {
    re <- c(re, "(1 | vr)")
  }
  paste(re, collapse = " + ")
}

# Safe glmmTMB fitter returning NULL with a clear message on failure
safe_glmmTMB <- function(formula, data, family, dispformula = ~1, REML = FALSE, label = "model") {
  tryCatch(
    {
      mod <- glmmTMB::glmmTMB(
        formula     = formula,
        data        = data,
        family      = family,
        dispformula = dispformula,
        REML        = REML,
        control     = glmmTMB::glmmTMBControl(
          optimizer = stats::nlminb,
          optCtrl   = list(iter.max = 1000, eval.max = 1000)
        )
      )
      if (!isTRUE(mod$sdr$pdHess)) {
        message("  [warn] ", label, ": non-positive-definite Hessian (check overparameterisation)")
      }
      mod
    },
    error = function(e) {
      message("  [fail] ", label, ": ", conditionMessage(e))
      NULL
    }
  )
}

# Choose Beta vs Ordered-Beta family depending on exact 0/1 boundary values
select_straightness_family <- function(y) {
  has_boundary <- any(y <= 0 | y >= 1, na.rm = TRUE)
  if (has_boundary && exists("ordbeta", where = asNamespace("glmmTMB"), inherits = FALSE)) {
    list(family = glmmTMB::ordbeta(), needs_squeeze = FALSE, name = "ordbeta")
  } else {
    list(family = glmmTMB::beta_family(link = "logit"), needs_squeeze = has_boundary, name = "beta")
  }
}

# Prepare clean modeling dataframe from extracted trials table
prepare_cue_data <- function(trials_df,
                             response_col = primary_response,
                             min_fly = min_prop_flying,
                             max_stops = max_flight_stops,
                             min_dur = min_duration_sec,
                             cue_trials_only = TRUE) {
  # Keep only trials from the Landscape x Stars x Milky Way experiment (configs
  # mapped to binary cues). Unmapped configs (e.g. altitude night-sky runs) are
  # a different experiment and would otherwise enter as extra `condition` levels.
  if (cue_trials_only && all(c("landscape", "stars", "milkyway") %in% names(trials_df))) {
    keep <- !is.na(trials_df$landscape) & !is.na(trials_df$stars) & !is.na(trials_df$milkyway)
    if (!any(keep)) {
      stop("No trials have mapped cues (landscape/stars/milkyway all NA). ",
           "Check `cue_lookup_table` in R/vr_extract_trials.R and re-run extraction.")
    }
    trials_df <- trials_df[keep, , drop = FALSE]
  }

  df <- trials_df |>
    mutate(
      animal_id       = factor(animal_id),
      session_id      = factor(session_id),
      vr              = factor(vr),
      sex             = factor(ifelse(is.na(sex) | sex == "", "unknown", as.character(sex))),
      condition       = factor(condition),
      experiment_date = factor(experiment_date),
      pass_qc = !is.na(prop_flying) &
        prop_flying >= min_fly &
        !is.na(n_flight_stops) &
        n_flight_stops <= max_stops &
        duration_sec >= min_dur,
      y_raw = .data[[response_col]]
    )

  # Reference level for condition: "None" (no cues) if present, else first level
  if ("None" %in% levels(df$condition)) {
    df$condition <- stats::relevel(df$condition, ref = "None")
  }

  # QC-filtered subset for straightness modeling
  df_qc <- df |>
    filter(pass_qc, is.finite(y_raw)) |>
    arrange(session_id, session_trial_order) |>
    mutate(
      # Factor time index required by glmmTMB::ar1(). Built ungrouped with
      # explicit levels 1..max: inside group_by() each session got its own
      # levels, and combining them put gaps from QC-dropped trials out of order
      # (e.g. 1,2,4,3,5), which scrambles ar1 adjacency.
      trial_fac   = factor(session_trial_order,
                           levels = seq_len(max(session_trial_order))),
      # Continuous time coordinate required by glmmTMB::ou()
      elapsed_num = glmmTMB::numFactor(round(elapsed_min, 4)),

      trial_order_z = as.numeric(scale(trial_order)),
      elapsed_min_z = as.numeric(scale(elapsed_min)),
      y_beta        = squeeze_unit_interval(y_raw),
      y_logit       = stats::qlogis(y_beta)
    )

  list(all_trials = df, qc_trials = df_qc)
}

# ── Stage 0: Attrition / Flight-QC selection bias check ───────────────────────

fit_stage0_qc_bias <- function(df_all) {
  message("\n── Stage 0: Flight-QC attrition bias check ──")
  cue_info <- build_cue_rhs(df_all)
  cov_rhs  <- build_covariate_rhs(df_all)
  re_rhs   <- build_base_re_rhs(df_all)

  f_qc <- stats::as.formula(paste0("as.integer(pass_qc) ~ ", cue_info$rhs, " + ", cov_rhs, " + ", re_rhs))
  mod  <- safe_glmmTMB(f_qc, data = df_all, family = stats::binomial(link = "logit"),
                       label = "stage0_pass_qc")
  if (!is.null(mod)) {
    message("  QC pass rate: ", round(100 * mean(df_all$pass_qc, na.rm = TRUE), 1), "% (",
            sum(df_all$pass_qc, na.rm = TRUE), "/", nrow(df_all), " trials)")
  }
  mod
}

# ── Stage 1: Mechanistic hierarchical straightness models ─────────────────────

fit_stage1_straightness_models <- function(df_qc) {
  message("\n── Stage 1: Mechanistic hierarchical straightness models (glmmTMB) ──")
  cue_info <- build_cue_rhs(df_qc)
  cov_rhs  <- build_covariate_rhs(df_qc, mundlak = FALSE)
  cov_mun  <- build_covariate_rhs(df_qc, mundlak = TRUE)
  re_base  <- build_base_re_rhs(df_qc)

  fam_info <- select_straightness_family(df_qc$y_raw)
  y_var    <- if (fam_info$needs_squeeze) "y_beta" else "y_raw"
  message("  Design mode: ", cue_info$mode, " | Response family: ", fam_info$name,
          " (response column: ", y_var, ")")

  # M1: Random-intercept Beta / Ordered-Beta GLMM
  f1 <- stats::as.formula(paste0(y_var, " ~ ", cue_info$rhs, " + ", cov_rhs, " + ", re_base))
  m1_ri <- safe_glmmTMB(f1, data = df_qc, family = fam_info$family, label = "m1_ri")

  # M2: Location-scale (distributional) GLMM allowing dispersion to vary by cue & order
  disp_f <- stats::as.formula(paste0("~ ", cue_info$rhs, " + trial_order_z"))
  m2_disp <- safe_glmmTMB(f1, data = df_qc, family = fam_info$family,
                          dispformula = disp_f, label = "m2_disp")

  # M3: Random slopes for visual cues across individuals (maximal -> parsimonious fallback)
  m3_rs <- NULL
  if (cue_info$mode == "factorial") {
    re_max <- if (grepl("animal_id / session_id", re_base, fixed = TRUE)) {
      gsub("(1 | animal_id / session_id)",
           "(1 + landscape + stars + milkyway | animal_id) + (1 | animal_id:session_id)",
           re_base, fixed = TRUE)
    } else {
      gsub("(1 | animal_id)",
           "(1 + landscape + stars + milkyway | animal_id)",
           re_base, fixed = TRUE)
    }
    f3_max <- stats::as.formula(paste0(y_var, " ~ ", cue_info$rhs, " + ", cov_rhs, " + ", re_max))
    m3_rs  <- safe_glmmTMB(f3_max, data = df_qc, family = fam_info$family,
                           dispformula = disp_f, label = "m3_rs_maximal")

    if (is.null(m3_rs) || !isTRUE(m3_rs$sdr$pdHess)) {
      message("  Falling back to uncorrelated cue random slopes (parsimonious structure)...")
      re_unc <- paste0(re_base,
                       " + (0 + landscape | animal_id) + (0 + stars | animal_id) + (0 + milkyway | animal_id)")
      f3_unc <- stats::as.formula(paste0(y_var, " ~ ", cue_info$rhs, " + ", cov_rhs, " + ", re_unc))
      m3_rs  <- safe_glmmTMB(f3_unc, data = df_qc, family = fam_info$family,
                             dispformula = disp_f, label = "m3_rs_uncorrelated")
    }
  } else {
    # Condition-level random interaction (animal x condition) captures individual cue preferences
    re_cond <- paste0(re_base, " + (1 | animal_id:condition)")
    f3_cond <- stats::as.formula(paste0(y_var, " ~ ", cue_info$rhs, " + ", cov_rhs, " + ", re_cond))
    m3_rs   <- safe_glmmTMB(f3_cond, data = df_qc, family = fam_info$family,
                            dispformula = disp_f, label = "m3_rs_animal_x_condition")
  }

  # M4: Discrete-time AR(1) residual autocorrelation across trial order within session
  f4_ar1 <- stats::as.formula(paste0(
    y_var, " ~ ", cue_info$rhs, " + ", cov_rhs, " + ", re_base,
    " + ar1(trial_fac + 0 | session_id)"
  ))
  m4_ar1 <- safe_glmmTMB(f4_ar1, data = df_qc, family = fam_info$family,
                         dispformula = disp_f, label = "m4_ar1")

  # M5: Continuous-time AR(1) / Ornstein-Uhlenbeck autocorrelation over elapsed minutes
  f5_ou <- stats::as.formula(paste0(
    y_var, " ~ ", cue_info$rhs, " + ", cov_rhs, " + ", re_base,
    " + ou(elapsed_num + 0 | session_id)"
  ))
  m5_ou <- safe_glmmTMB(f5_ou, data = df_qc, family = fam_info$family,
                        dispformula = disp_f, label = "m5_ou")

  # M6: Mundlak within-between time-of-day decomposition (Yang et al. 2026, p. 11)
  f6_mun <- stats::as.formula(paste0(y_var, " ~ ", cue_info$rhs, " + ", cov_mun, " + ", re_base))
  m6_mundlak <- safe_glmmTMB(f6_mun, data = df_qc, family = fam_info$family,
                             dispformula = disp_f, label = "m6_mundlak_tod")

  models <- list(
    m1_ri      = m1_ri,
    m2_disp    = m2_disp,
    m3_rs      = m3_rs,
    m4_ar1     = m4_ar1,
    m5_ou      = m5_ou,
    m6_mundlak = m6_mundlak
  )

  # Model comparison table (AIC / BIC / convergence)
  comp <- purrr::imap_dfr(models, function(mod, nm) {
    if (is.null(mod)) {
      return(tibble(model = nm, converged = FALSE, pd_hess = FALSE,
                    k = NA_integer_, logLik = NA_real_, AIC = NA_real_, BIC = NA_real_))
    }
    ll <- tryCatch(stats::logLik(mod), error = function(e) NA)
    tibble(
      model     = nm,
      converged = (mod$fit$convergence == 0),
      pd_hess   = isTRUE(mod$sdr$pdHess),
      k         = if (inherits(ll, "logLik")) as.integer(attr(ll, "df")) else NA_integer_,
      logLik    = if (inherits(ll, "logLik")) as.numeric(ll) else NA_real_,
      AIC       = tryCatch(stats::AIC(mod), error = function(e) NA_real_),
      BIC       = tryCatch(stats::BIC(mod), error = function(e) NA_real_)
    )
  }) |>
    arrange(AIC)

  # Select best converged, positive-definite model for primary diagnostics & contrasts
  valid_models <- comp |> filter(converged, pd_hess, is.finite(AIC))
  best_name <- if (nrow(valid_models) > 0) valid_models$model[1L] else comp$model[1L]
  message("  Top candidate by AIC: ", best_name)

  list(
    models      = models,
    comparison  = comp,
    best_name   = best_name,
    best_model  = models[[best_name]],
    design_mode = cue_info$mode,
    family_name = fam_info$name
  )
}

# ── Stage 2: DHARMa diagnostics, variance partitioning, & contrasts ───────────

diagnose_and_summarise <- function(best_mod, df_qc, design_mode, save_plots = TRUE) {
  message("\n── Stage 2: Diagnostics (DHARMa) & estimands (conditional vs marginal) ──")
  out <- list()

  if (is.null(best_mod)) {
    warning("No converged primary model available for diagnostics.")
    return(out)
  }

  # 2A. DHARMa simulation-based quantile residuals (Box 2 of Yang et al. 2026)
  if (requireNamespace("DHARMa", quietly = TRUE)) {
    sim <- DHARMa::simulateResiduals(best_mod, n = 1000, plot = FALSE)
    out$dharma_uniformity <- DHARMa::testUniformity(sim, plot = FALSE)
    out$dharma_dispersion <- DHARMa::testDispersion(sim, plot = FALSE)
    out$dharma_outliers   <- DHARMa::testOutliers(sim, plot = FALSE)

    # Check residual temporal autocorrelation:
    # (1) Aggregated across sessions by trial order via DHARMa
    ord_levels <- sort(unique(df_qc$session_trial_order))
    sim_time <- tryCatch(
      DHARMa::recalculateResiduals(
        sim,
        group = factor(df_qc$session_trial_order, levels = ord_levels)
      ),
      error = function(e) NULL
    )
    if (!is.null(sim_time)) {
      out$dharma_temporal_ac <- tryCatch(
        DHARMa::testTemporalAutocorrelation(sim_time, time = ord_levels, plot = FALSE),
        error = function(e) NULL
      )
    }
    # (2) Direct within-session lag-1 correlation of quantile residuals
    res_df <- tibble(
      session_id = df_qc$session_id,
      ord        = df_qc$session_trial_order,
      qres       = sim$scaledResiduals
    ) |>
      group_by(session_id) |>
      arrange(ord, .by_group = TRUE) |>
      mutate(qres_lag1 = dplyr::lag(qres)) |>
      ungroup() |>
      filter(is.finite(qres), is.finite(qres_lag1))
    if (nrow(res_df) >= 10L) {
      out$within_session_lag1_cor <- stats::cor.test(res_df$qres, res_df$qres_lag1)
      message(sprintf("  Within-session lag-1 residual r = %.3f (p = %.3f)",
                      out$within_session_lag1_cor$estimate,
                      out$within_session_lag1_cor$p.value))
    }

    message(sprintf(
      "  DHARMa p-values -> Uniformity: %.3f | Dispersion: %.3f | Outliers: %.3f%s",
      out$dharma_uniformity$p.value,
      out$dharma_dispersion$p.value,
      out$dharma_outliers$p.value,
      if (!is.null(out$dharma_temporal_ac)) {
        sprintf(" | Temporal AC: %.3f", out$dharma_temporal_ac$p.value)
      } else ""
    ))

    if (save_plots) {
      dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
      grDevices::png(file.path(plot_dir, "dharma_primary_diagnostics.png"),
                     width = 1200, height = 600, res = 150)
      plot(sim)
      grDevices::dev.off()
    }
  } else {
    message("  [note] Install 'DHARMa' for simulation-based residual & autocorrelation checks.")
  }

  # 2B. Variance components & Nakagawa R2 (marginal vs conditional)
  if (requireNamespace("performance", quietly = TRUE)) {
    out$r2 <- tryCatch(performance::r2_nakagawa(best_mod), error = function(e) NULL)
    if (!is.null(out$r2)) {
      message(sprintf("  Nakagawa R2 -> Marginal (fixed): %.3f | Conditional (fixed+random): %.3f",
                      out$r2$R2_marginal, out$r2$R2_conditional))
    }
  }

  # 2C. Conditional predicted means & pairwise contrasts (emmeans)
  emm_spec <- if (design_mode == "factorial") ~ landscape * stars * milkyway else ~ condition
  out$emmeans <- tryCatch(
    emmeans::emmeans(best_mod, specs = emm_spec, type = "response"),
    error = function(e) NULL
  )
  out$pairwise <- if (!is.null(out$emmeans)) {
    tryCatch(as_tibble(pairs(out$emmeans, adjust = "tukey")), error = function(e) NULL)
  } else NULL

  # 2D. Population-averaged marginal contrasts via marginaleffects (bridges
  #     conditional GLMM vs marginal estimands highlighted in Yang et al. 2026)
  if (requireNamespace("marginaleffects", quietly = TRUE)) {
    vars_to_cmp <- if (design_mode == "factorial") {
      c("landscape", "stars", "milkyway")
    } else {
      "condition"
    }
    out$marginal_comparisons <- tryCatch(
      as_tibble(marginaleffects::avg_comparisons(best_mod, variables = vars_to_cmp)),
      error = function(e) NULL
    )
  }

  out
}

# ── Stage 3: Bearing maintenance & migratory motivation models ────────────────

fit_stage3_reorientation <- function(df_qc) {
  message("\n── Stage 3: Bearing maintenance (reorientation) & motivation models ──")
  out <- list()

  # 3A. Active compass reorientation on trials following a valid prior trial
  #     where the random heading reset moved the moth >= min_reset_deg away
  df_reor <- df_qc |>
    filter(
      prev_pass_qc == TRUE,
      is.finite(cos_bearing_return),
      is.finite(abs_reset_offset_deg),
      abs_reset_offset_deg >= min_reset_deg
    ) |>
    mutate(
      # Transform cosine return [-1, 1] -> (0, 1) for Beta GLMM
      return_01     = squeeze_unit_interval((cos_bearing_return + 1) / 2),
      reset_offset_z = as.numeric(scale(abs_reset_offset_deg))
    )

  if (nrow(df_reor) >= 20L && dplyr::n_distinct(df_reor$animal_id) >= 3L) {
    cue_info <- build_cue_rhs(df_reor)
    cov_rhs  <- build_covariate_rhs(df_reor)
    re_rhs   <- build_base_re_rhs(df_reor)

    f_ret <- stats::as.formula(paste0(
      "return_01 ~ ", cue_info$rhs, " + reset_offset_z + ", cov_rhs, " + ", re_rhs
    ))
    out$bearing_return_glmm <- safe_glmmTMB(
      f_ret, data = df_reor, family = glmmTMB::beta_family(link = "logit"),
      label = "stage3_bearing_return_beta"
    )

    # Active reorientation gain: cos(err_end) - cos(err_start) in [-2, 2]
    f_gain <- stats::as.formula(paste0(
      "reorientation_gain ~ ", cue_info$rhs, " + reset_offset_z + ", cov_rhs, " + ", re_rhs
    ))
    out$reorientation_gain_lmm <- safe_glmmTMB(
      f_gain, data = df_reor, family = stats::gaussian(),
      label = "stage3_reorientation_gain_lmm"
    )
    message("  Fitted reorientation models on ", nrow(df_reor), " post-reset trials from ",
            dplyr::n_distinct(df_reor$animal_id), " animals.")
  } else {
    message("  [skip] Insufficient post-reset trials (", nrow(df_reor), ") for reorientation model.")
  }

  # 3B. Motivation moderation: does baseline bearing consistency (computed ONLY
  #     on baseline/full-cue trials to prevent circularity) moderate cue preference?
  df_mot <- df_qc |>
    filter(!is_baseline, is.finite(indiv_R_baseline)) |>
    mutate(motiv_z = as.numeric(scale(indiv_R_baseline)))

  if (nrow(df_mot) >= 25L && dplyr::n_distinct(df_mot$animal_id) >= 5L &&
      dplyr::n_distinct(df_mot$condition) >= 2L) {
    cue_info <- build_cue_rhs(df_mot)
    cov_rhs  <- build_covariate_rhs(df_mot)
    re_rhs   <- build_base_re_rhs(df_mot)

    f_mot <- stats::as.formula(paste0(
      "y_beta ~ (", cue_info$rhs, ") * motiv_z + ", cov_rhs, " + ", re_rhs
    ))
    out$motivation_moderation <- safe_glmmTMB(
      f_mot, data = df_mot, family = glmmTMB::beta_family(link = "logit"),
      label = "stage3_motivation_moderation"
    )
    message("  Fitted baseline-motivation moderation model on ", nrow(df_mot), " non-baseline trials.")
  } else {
    message("  [skip] Insufficient non-baseline trials with baseline motivation score for 3B.")
  }

  out
}

# ── Stage 4: Complementary robust, resampling & Bayesian inference ────────────

fit_stage4_robust_inference <- function(df_qc, best_mod, design_mode,
                                        n_boot = n_boot_clusters,
                                        seed = boot_seed) {
  message("\n── Stage 4: Robust inference (RVE, GEE, within-moth FE, cluster bootstrap) ──")
  out <- list()

  cue_info <- build_cue_rhs(df_qc)
  cov_rhs  <- build_covariate_rhs(df_qc)
  re_rhs   <- build_base_re_rhs(df_qc)

  # 4A. Cluster-robust sandwich SEs on primary glmmTMB model (Table 2 of Yang et al.)
  # Note: glmmTMB currently provides unadjusted HC0 cluster sandwich for ML fits.
  if (!is.null(best_mod)) {
    out$glmmTMB_sandwich_vcov <- tryCatch(
      stats::vcov(best_mod, sandwich = TRUE, cluster = df_qc$animal_id),
      error = function(e) {
        message("  [note] glmmTMB cluster sandwich unavailable for this fit: ", conditionMessage(e))
        NULL
      }
    )
  }

  # 4B. Logit-LMM + Small-sample CR2 RVE via clubSandwich (recommended when
  #     number of moths is moderate, Table 2 & p. 12-13 of Yang et al. 2026)
  # clubSandwich only supports strictly nested random effects, so crossed
  # date / rig intercepts are dropped here (CR2 by animal covers dependence).
  re_nested <- gsub(" \\+ \\(1 \\| (experiment_date|vr)\\)", "", re_rhs)
  f_lmm <- stats::as.formula(paste0("y_logit ~ ", cue_info$rhs, " + ", cov_rhs, " + ", re_nested))
  lmm_fit <- tryCatch(lme4::lmer(f_lmm, data = df_qc, REML = TRUE), error = function(e) NULL)
  out$logit_lmm <- lmm_fit
  if (!is.null(lmm_fit) && requireNamespace("clubSandwich", quietly = TRUE)) {
    out$logit_lmm_cr2 <- tryCatch(
      as_tibble(clubSandwich::coef_test(lmm_fit, vcov = "CR2",
                                        cluster = lmm_fit@frame$animal_id)),
      error = function(e) {
        message("  [warn] CR2 RVE failed: ", conditionMessage(e))
        NULL
      }
    )
    if (!is.null(out$logit_lmm_cr2)) {
      message("  Computed CR2 small-sample cluster-robust SEs on logit-LMM.")
    }
  }

  # 4C. Marginal GEE with AR(1) working correlation (population-averaged estimand)
  if (requireNamespace("geepack", quietly = TRUE)) {
    df_gee <- df_qc |>
      arrange(animal_id, trial_order)
    f_gee <- stats::as.formula(paste0("y_beta ~ ", cue_info$rhs, " + ", cov_rhs))
    out$gee_ar1 <- tryCatch(
      geepack::geeglm(
        formula = f_gee,
        data    = df_gee,
        id      = animal_id,
        waves   = trial_order,
        family  = stats::binomial(link = "logit"),
        corstr  = "ar1"
      ),
      error = function(e) {
        message("  [warn] GEE AR(1) failed (", conditionMessage(e), "); trying exchangeable.")
        tryCatch(
          geepack::geeglm(
            formula = f_gee, data = df_gee, id = animal_id,
            family = stats::binomial(link = "logit"), corstr = "exchangeable"
          ),
          error = function(e2) NULL
        )
      }
    )
    if (!is.null(out$gee_ar1)) {
      out$gee_summary <- as_tibble(summary(out$gee_ar1)$coefficients, rownames = "term")
      message("  Fitted marginal GEE (population-averaged cue effects).")
    }
  } else {
    message("  [note] Install 'geepack' for marginal GEE estimation.")
  }

  # 4D. Fixed-Effects (within-moth) estimator absorbing all stable individual traits
  if (requireNamespace("fixest", quietly = TRUE)) {
    # Time-varying predictors only (sex/vr are time-invariant within moth and absorbed;
    # avoid pairing collinear trial_order_z + elapsed_min_z in the same within model)
    f_fe <- stats::as.formula(paste0(
      "y_logit ~ ", cue_info$rhs, " + trial_order_z + I(trial_order_z^2) | animal_id"
    ))
    out$within_moth_fe <- tryCatch(
      fixest::feols(f_fe, data = df_qc, cluster = ~animal_id),
      error = function(e) NULL
    )
    if (!is.null(out$within_moth_fe)) {
      message("  Fitted within-moth fixed-effects model (fixest, clustered by animal_id).")
    }
  } else {
    message("  [note] Install 'fixest' for within-moth fixed-effects estimation.")
  }

  # 4E. Cluster block bootstrap (resamples whole moths, preserving all within-moth
  #     hierarchical + temporal dependence without parametric covariance assumptions)
  if (!is.null(best_mod) && n_boot > 0L && dplyr::n_distinct(df_qc$animal_id) >= 5L) {
    message("  Running cluster block bootstrap (B = ", n_boot, " whole-moth resamples)...")
    set.seed(seed)
    animals <- levels(droplevels(df_qc$animal_id))
    n_a     <- length(animals)
    by_anim <- split(df_qc, df_qc$animal_id)

    # Use fast random-intercept Beta GLMM with same fixed formula for bootstrap speed
    f_boot <- stats::as.formula(paste0("y_beta ~ ", cue_info$rhs, " + ", cov_rhs, " + (1 | animal_id)"))
    orig_fit <- safe_glmmTMB(f_boot, data = df_qc, family = glmmTMB::beta_family(link = "logit"),
                             label = "boot_base")
    if (!is.null(orig_fit)) {
      orig_b <- glmmTMB::fixef(orig_fit)$cond
      boot_mat <- matrix(NA_real_, nrow = n_boot, ncol = length(orig_b),
                         dimnames = list(NULL, names(orig_b)))

      for (b in seq_len(n_boot)) {
        sampled <- sample(animals, size = n_a, replace = TRUE)
        d_b <- purrr::imap_dfr(sampled, function(aid, idx) {
          by_anim[[aid]] |> mutate(animal_id = factor(paste0("boot_", idx)))
        })
        fit_b <- tryCatch(
          suppressWarnings(glmmTMB::glmmTMB(f_boot, data = d_b,
                                            family = glmmTMB::beta_family(link = "logit"))),
          error = function(e) NULL
        )
        if (!is.null(fit_b) && fit_b$fit$convergence == 0) {
          cb <- glmmTMB::fixef(fit_b)$cond
          common <- intersect(names(cb), colnames(boot_mat))
          boot_mat[b, common] <- cb[common]
        }
      }

      ok_rows <- rowSums(is.finite(boot_mat)) == ncol(boot_mat)
      out$cluster_bootstrap <- tibble(
        term     = colnames(boot_mat),
        estimate = as.numeric(orig_b),
        boot_se  = apply(boot_mat[ok_rows, , drop = FALSE], 2, stats::sd),
        ci_low   = apply(boot_mat[ok_rows, , drop = FALSE], 2, stats::quantile, probs = 0.025),
        ci_high  = apply(boot_mat[ok_rows, , drop = FALSE], 2, stats::quantile, probs = 0.975),
        n_valid  = sum(ok_rows)
      )
      message("  Cluster bootstrap completed (", sum(ok_rows), "/", n_boot, " converged resamples).")
    }
  }

  out
}

# ── Optional Stage 4F: Bayesian distributional Beta GLMM (brms) ───────────────
# Propagates joint uncertainty across fixed effects, random-effect variances,
# dispersion, and AR(1) autocorrelation (Yang et al. 2026, p. 9 & 12).

fit_brms_cue_model <- function(df_qc, chains = 4L, iter = 3000L, cores = 4L) {
  if (!requireNamespace("brms", quietly = TRUE)) {
    stop("Package 'brms' is not installed.")
  }
  cue_info <- build_cue_rhs(df_qc)
  cov_rhs  <- build_covariate_rhs(df_qc)

  mu_form <- stats::as.formula(paste0(
    "y_beta ~ ", cue_info$rhs, " + ", cov_rhs,
    " + ar(time = session_trial_order, gr = session_id, p = 1)",
    if (cue_info$mode == "factorial") {
      " + (1 + landscape + stars + milkyway | animal_id)"
    } else {
      " + (1 | animal_id) + (1 | animal_id:condition)"
    }
  ))
  phi_form <- stats::as.formula(paste0("phi ~ ", cue_info$rhs, " + (1 | animal_id)"))

  bf_mod <- brms::bf(mu_form, phi_form, family = brms::Beta(link = "logit"))

  priors <- c(
    brms::prior(normal(0, 1.5), class = "b"),
    brms::prior(normal(0, 1.5), class = "b", dpar = "phi"),
    brms::prior(exponential(1), class = "sd"),
    brms::prior(lkj(2), class = "cor")
  )

  brms::brm(
    formula = bf_mod,
    data    = df_qc,
    prior   = priors,
    chains  = chains,
    iter    = iter,
    cores   = cores,
    control = list(adapt_delta = 0.95, max_treedepth = 12),
    seed    = boot_seed
  )
}

# ── Master runner ─────────────────────────────────────────────────────────────

run_cue_modeling_pipeline <- function(trials_df,
                                      response_col = primary_response,
                                      n_boot = n_boot_clusters,
                                      run_brms = run_brms_model,
                                      save_plots = TRUE) {
  prepped <- prepare_cue_data(trials_df, response_col = response_col)
  df_all  <- prepped$all_trials
  df_qc   <- prepped$qc_trials

  message("Loaded ", nrow(df_all), " total trials (", nrow(df_qc), " pass QC) across ",
          dplyr::n_distinct(df_qc$animal_id), " animals.")

  stage0 <- fit_stage0_qc_bias(df_all)
  stage1 <- fit_stage1_straightness_models(df_qc)
  stage2 <- diagnose_and_summarise(stage1$best_model, df_qc, stage1$design_mode,
                                   save_plots = save_plots)
  stage3 <- fit_stage3_reorientation(df_qc)
  stage4 <- fit_stage4_robust_inference(df_qc, stage1$best_model, stage1$design_mode,
                                        n_boot = n_boot)

  brms_fit <- if (isTRUE(run_brms)) fit_brms_cue_model(df_qc) else NULL

  list(
    data   = prepped,
    stage0 = stage0,
    stage1 = stage1,
    stage2 = stage2,
    stage3 = stage3,
    stage4 = stage4,
    brms   = brms_fit
  )
}

# (sys.nframe() == 0 is FALSE under RStudio's Source button, so use a flag that
# R/vr_multiverse.R sets when it only wants the functions.)
if (!isTRUE(get0("vr_sourcing_helpers", envir = globalenv()))) {
  if (!file.exists(input_rds)) {
    stop("Extracted trials RDS not found: ", input_rds,
         "\nRun R/vr_extract_trials.R first.")
  }
  trials_df <- readRDS(input_rds)
  results   <- run_cue_modeling_pipeline(trials_df)
  saveRDS(results, results_rds)
  message("\nSaved full modeling results to ", results_rds)
}
