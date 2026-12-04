# ------------------------------------------------------------------------------
# Evaluation helper functions for simulation results
# ------------------------------------------------------------------------------

method_order <- c(
  "Transformed",
  "Joint",
  "Separate",
  "Stacking",
  "Discrete SL"
)

label_map <- c(
  "transformed" = "Transformed",
  "joint"       = "Joint",
  "separate"    = "Separate",
  "stack"       = "Stacking",
  "winner"      = "Discrete SL"
)

metric_config <- tibble::tribble(
  ~prefix,            ~metric_label,
  "common_empr",      "Empirical Risk",
  "rmse",             "RMSE",
  "mae",              "MAE",
  "oracle_full_empr", "Excess EmpR (full oracle)",
  "oracle_psi_empr",  "Excess EmpR (psi oracle)"
)

read_metric_file <- function(path, scenarios, metric_config, label_map, method_order) {
  df <- read.csv(path)
  
  purrr::map_dfr(seq_len(nrow(metric_config)), function(i) {
    prefix <- metric_config$prefix[i]
    
    df %>%
      dplyr::select(dplyr::starts_with(prefix)) %>%
      tidyr::pivot_longer(dplyr::everything(), names_to = "est", values_to = "value") %>%
      dplyr::mutate(
        method_key = stringr::str_remove(est, paste0("^", prefix, "_?")),
        method_key = stringr::str_remove(method_key, "^train\\."),
        method_key = stringr::str_remove(method_key, "^test\\."),
        Candidates = label_map[method_key],
        metric = metric_config$metric_label[i]
      ) %>%
      dplyr::filter(!is.na(Candidates)) %>%
      dplyr::select(metric, Candidates, value)
  }) %>%
    dplyr::mutate(
      Candidates = factor(Candidates, levels = method_order)
    )
}

make_metric_plot <- function(df, metric_name) {
  
  df <- df %>%
    dplyr::mutate(
      is_winner = Candidates == "SL winner"
    )
  
  ggplot2::ggplot(df, ggplot2::aes(x = Candidates, y = value, color = is_winner)) +
    ggplot2::geom_boxplot(fill = NA, size = 0.7) +
    ggplot2::facet_wrap(~ scenario, ncol = 3, scales = "free_y") +
    ggplot2::scale_color_manual(
      values = c("FALSE" = "black", "TRUE" = "red"),
      guide = "none"
    ) +
    ggplot2::labs(title = metric_name, x = NULL, y = metric_name) +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, size = 10),
      strip.text = ggplot2::element_text(face = "bold"),
      panel.grid = ggplot2::element_blank(),
      panel.border = ggplot2::element_rect(colour = "black", fill = NA),
      axis.line = ggplot2::element_line(colour = "black")
    )
}

make_nuisance_plot <- function(df, title = "Nuisance Quality") {
  ggplot2::ggplot(df, ggplot2::aes(x = nuisance, y = rmse)) +
    ggplot2::geom_boxplot(outlier.size = 0.5) +
    ggplot2::facet_wrap(~ scenario, ncol = 3, scales = "free_y") +
    ggplot2::labs(title = title, x = NULL, y = "RMSE") +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, size = 10),
      strip.text = ggplot2::element_text(face = "bold"),
      panel.grid = ggplot2::element_blank(),
      panel.border = ggplot2::element_rect(colour = "black", fill = NA),
      axis.line = ggplot2::element_line(colour = "black")
    )
}

read_results_by_scenario <- function(prefix, scenarios, R, n, n_test, p_tau, p_nuisance, p_irr, result_dir) {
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
    
    read.csv(path) %>%
      dplyr::mutate(
        scenario = factor(paste("Scenario", s), levels = paste("Scenario", scenarios))
      )
  })
}

make_plot_filename <- function(prefix, R, n, n_test, p_tau, p_nuisance, p_irr, ext = "pdf") {
  paste0(
    prefix,
    "_R_", R,
    "_n_", n,
    "_ntest_", n_test,
    "_ptau_", p_tau,
    "_pnuisance_", p_nuisance,
    "_pirr_", p_irr,
    ".", ext
  )
}
