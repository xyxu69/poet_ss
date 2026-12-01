# Independent R reproduction, based on manuscript and primary papers only.
default_config <- function() {
  list(
    version = "code2-literature-audited-20261124",
    cv = list(folds = 5L, repeats = 2L,
              C_grid = 2^seq(-4, 3, length.out = 15), max_expand = 3L,
              local_refine_points = 2L,
              pilot_folds = 5L, pilot_repeats = 1L,
              pilot_C_grid = 2^seq(-4, 3, length.out = 10),
              score_aggregation = "mean", portfolio_gap = 5L),
    huber = list(folds = 5L, repeats = 1L,
                 multipliers = c(0.5, 1, 1.5), epsilon = 0.1,
                 radial_multipliers = c(0.25, 0.5, 1, 2, 4)),
    numerics = list(eig_floor = 1e-8, glasso_thr = 1e-7,
                    glasso_kkt_tol = 5e-5, glasso_maxit = 10000L,
                    psd_tol = 2e-5, psd_maxit = 4000L,
                    tyler_tol = 1e-7, tyler_maxit = 2000L),
    flw = list(moment_estimator = "catoni", catoni_variance_multiplier = 3,
               psd_algorithm = "zhao_apg", mu_selection = "paper_rate",
               mu_multipliers = c(0.5, 2, 8),
               mu_default = 2, zhao_epsilon = 1e-3, gap_fraction = 0.1,
               zhao_maxit = 4000L,
               backtracking = TRUE, eta_factor = 1, check_every = 1L,
               final_diagnostic = FALSE, dual_strategy = "adaptive",
               warm_start = TRUE),
    simulation = list(n = 250L, d = 500L, m = 3L, reps = 100L,
                      factor_dims = c(200L, 300L, 400L, 500L),
                      factor_reps = 1000L, factor_max = 5L,
                      master_seed = 20261123L, save_data = TRUE,
                      fixed_C = list(TME = 0.8, IPSN = 1, FLW = 1, SAMPLE = 1),
                      penalty_C = c(0.0625, 0.125, 0.25, 0.5, 1, 2, 4)),
    portfolio = list(train_months = 120L, start = "2005-01-01",
                     end = "2023-12-31", max_factors = 10L,
                     factor_settings = c("GR", "1", "2", "3"),
                     missing_policy = "error", weight_policy = "constant", return_type = "raw",
                     hac_kernel = "Bartlett", hac_bandwidth = NULL),
    regtme = list(alpha_rule = "data_contraction", contraction = 0.5,
                  alpha_margin = 0.1, alpha = 10),
    methods = c("TME", "IPSN", "FLW", "SAMPLE", "RegTME", "SS"))
}

flw_mu_selection_mode <- function(cfg) {
  mode <- cfg$flw$mu_selection
  if (is.null(mode)) mode <- "paper_rate"
  if (!is.character(mode) || length(mode) != 1L || is.na(mode) ||
      !mode %in% c("paper_rate", "joint_cv"))
    stop("FLW mu_selection must be 'paper_rate' or 'joint_cv'")
  mode
}

merge_config <- function(base, updates) {
  for (nm in names(updates)) {
    if (is.list(updates[[nm]]) && is.list(base[[nm]]))
      base[[nm]] <- merge_config(base[[nm]], updates[[nm]])
    else base[[nm]] <- updates[[nm]]
  }
  base
}

read_config <- function(path = NULL) {
  cfg <- default_config()
  if (!is.null(path)) {
    if (!requireNamespace("jsonlite", quietly = TRUE)) stop("Install jsonlite")
    cfg <- merge_config(cfg, jsonlite::fromJSON(path, simplifyVector = TRUE))
  }
  cfg
}

smoke_config <- function() {
  cfg <- default_config()
  cfg$cv <- modifyList(cfg$cv, list(folds = 2L, repeats = 1L,
                    C_grid = c(0.25, 1, 4), max_expand = 2L,
                    pilot_folds = 2L, pilot_repeats = 1L,
                    pilot_C_grid = c(0.25, 1, 4)))
  cfg$huber$folds <- 2L
  cfg$simulation <- modifyList(cfg$simulation, list(n = 60L, d = 24L,
           reps = 1L, factor_dims = c(20L, 24L), factor_reps = 2L,
           penalty_C = c(0.25, 1, 4), save_estimates = TRUE))
  cfg
}
