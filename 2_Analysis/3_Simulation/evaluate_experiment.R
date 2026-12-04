# ---------------------------------------------------------------------------- #
# "A super learner for heterogeneous net treatment effects"
#
# Experiment section 5: Evaluation
# ---------------------------------------------------------------------------- #

rm(list = objects())
gc()
source(here::here("0_config.R"))

library(ggplot2)
library(dplyr)
library(tidyr)
library(purrr)
library(stringr)
library(tibble)

# load functions
source(file.path(fun_dir, "5_sims_evaluation_functions.R"))

# --- Settings ----------------------------------------------------------------
n_vals        <- c(500, 2000)
n_test        <- 1000
R             <- 100
p_tau         <- 2
p_nuisance_vals <- c(2, 4)
p_irr_vals      <- c(5, 20)
scenarios     <- c(1, 2, 3, 5)

result_dir <- file.path(data_mgmt_dir, "1_Simulation")
plot_dir   <- file.path(fig_dir,       "1_Simulation")

dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

# --- Build grid of all parameter combinations --------------------------------
param_grid <- tidyr::expand_grid(
  n          = n_vals,
  p_nuisance = p_nuisance_vals,
  p_irr      = p_irr_vals
)

# --- Main loop over parameter combinations -----------------------------------
purrr::pwalk(param_grid, function(n, p_nuisance, p_irr) {
  
  message(sprintf(
    "\n=== Running: n=%d | p_nuisance=%d | p_irr=%d ===",
    n, p_nuisance, p_irr
  ))
  
  # Helper: build the filename suffix shared by every read/write call
  # (keeps the repetitive paste0(...) in one place)
  make_suffix <- function(prefix) {
    paste0(
      prefix,
      "scenario_", "{s}",   # placeholder; replaced per-scenario below
      "_R_", R,
      "_n_", n,
      "_ntest_", n_test,
      "_ptau_", p_tau,
      "_pnuisance_", p_nuisance,
      "_pirr_", p_irr,
      ".csv"
    )
  }
  
  # --- Read train metrics ----------------------------------------------------
  train_raw <- read_results_by_scenario(
    prefix     = "train_metrics_",
    scenarios  = scenarios,
    R          = R,
    n          = n,
    n_test     = n_test,
    p_tau      = p_tau,
    p_nuisance = p_nuisance,
    p_irr      = p_irr,
    result_dir = result_dir
  )
  
  # --- Read test metrics -----------------------------------------------------
  test_raw <- read_results_by_scenario(
    prefix     = "test_metrics_",
    scenarios  = scenarios,
    R          = R,
    n          = n,
    n_test     = n_test,
    p_tau      = p_tau,
    p_nuisance = p_nuisance,
    p_irr      = p_irr,
    result_dir = result_dir
  )
  
  # --- Read nuisance quality -------------------------------------------------
  train_nuis <- read_results_by_scenario(
    prefix     = "train_nuisance_quality_",
    scenarios  = scenarios,
    R          = R,
    n          = n,
    n_test     = n_test,
    p_tau      = p_tau,
    p_nuisance = p_nuisance,
    p_irr      = p_irr,
    result_dir = result_dir
  )
  
  test_nuis <- read_results_by_scenario(
    prefix     = "test_nuisance_quality_",
    scenarios  = scenarios,
    R          = R,
    n          = n,
    n_test     = n_test,
    p_tau      = p_tau,
    p_nuisance = p_nuisance,
    p_irr      = p_irr,
    result_dir = result_dir
  )
  
  # --- Read winner summary ---------------------------------------------------
  winner_df <- read_results_by_scenario(
    prefix     = "winner_summary_",
    scenarios  = scenarios,
    R          = R,
    n          = n,
    n_test     = n_test,
    p_tau      = p_tau,
    p_nuisance = p_nuisance,
    p_irr      = p_irr,
    result_dir = result_dir
  )
  
  # --- Reshape train/test metrics --------------------------------------------
  read_long <- function(prefix, sample_label) {
    purrr::map_dfr(scenarios, function(s) {
      path <- file.path(
        result_dir,
        paste0(
          prefix,
          "scenario_", s,
          "_R_", R,
          "_n_", n,
          "_ntest_", n_test,
          "_ptau_", p_tau,
          "_pnuisance_", p_nuisance,
          "_pirr_", p_irr,
          ".csv"
        )
      )
      read_metric_file(path, s, metric_config, label_map, method_order) %>%
        dplyr::mutate(
          sample   = sample_label,
          scenario = factor(s, levels = scenarios)
        )
    })
  }
  
  train_long <- read_long("train_metrics_", "train")
  test_long  <- read_long("test_metrics_",  "test")
  
  # --- Helper: save one metric plot -----------------------------------------
  save_metric_plot <- function(long_df, sample_label) {
    purrr::walk(scenarios, function(s) {
      purrr::walk(unique(long_df$metric), function(m) {
        
        plot_data <- dplyr::filter(long_df, scenario == s, metric == m)
        
        p <- make_metric_plot(
          plot_data,
          paste0(m, " (", sample_label, ", scenario ", s, ")")
        )
        
        file_name <- make_plot_filename(
          prefix     = paste0(
            sample_label, "_scenario_", s, "_",
            stringr::str_replace_all(m, " |[()]", "")
          ),
          R          = R,
          n          = n,
          n_test     = n_test,
          p_tau      = p_tau,
          p_nuisance = p_nuisance,
          p_irr      = p_irr
        )
        
        ggplot2::ggsave(
          file.path(plot_dir, file_name),
          p,
          width  = 10,
          height = 6.5
        )
      })
    })
  }
  
  save_metric_plot(train_long, "train")
  save_metric_plot(test_long,  "test")
  
  # --- Nuisance quality plots by scenario ------------------------------------
  purrr::walk(scenarios, function(s) {
    
    save_nuis_plot <- function(nuis_df, sample_label) {
      p <- make_nuisance_plot(
        dplyr::filter(nuis_df, scenario == paste("Scenario", s)),
        paste0("Nuisance Quality (", sample_label, ", scenario ", s, ")")
      )
      ggplot2::ggsave(
        file.path(
          plot_dir,
          make_plot_filename(
            prefix     = paste0(sample_label, "_nuisance_quality_scenario_", s),
            R          = R,
            n          = n,
            n_test     = n_test,
            p_tau      = p_tau,
            p_nuisance = p_nuisance,
            p_irr      = p_irr
          )
        ),
        p,
        width  = 10,
        height = 6.5
      )
    }
    
    save_nuis_plot(train_nuis, "train")
    save_nuis_plot(test_nuis,  "test")
  })
  
}) # end pwalk over param_grid