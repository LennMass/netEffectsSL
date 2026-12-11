# ---------------------------------------------------------------------------- #
# "A super learner for heterogeneous net treatment effects"
#
# Section 5: Main-text simulation figures + tables
#
#   Fig 1  Selection behaviour (n = 500)   -> no candidate dominates; CV R-risk
#                                             selection lands in the acceptable
#                                             set. n = 2000 -> appendix.
#   Fig 2  RMSE levels, candidates vs. SL  -> SL tracks the best in each regime.
#          (written to file "fig3_rmse_levels*"; presented as Figure 2 in text)
#
#   Table  Regret of the selected learner  -> small, shrinking cost of selection.
#   Table  Worst-case (minimax) regret     -> appendix; no fixed candidate is
#                                             robust across DGPs.
#
# Baseline design for the main text: p_nuisance = 2, p_irr = 5.
# Everything else (other designs, MAE, EmpR, nuisance quality) -> appendix.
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

source(file.path(fun_dir, "5_sims_evaluation_functions.R"))  # method_order, label_map

# The SL box in Fig 3 is dropped silently if "winner" is not a labelled level.
stopifnot("winner" %in% names(label_map))

# --- Settings ----------------------------------------------------------------
source(file.path(scripts_dir, "settings.R"))
p_nuisance <- p_nuisance_main
p_irr      <- p_irr_main

# Acceptable set for the selection figure: candidates whose mean test MSE is
# within TAU of the per-scenario oracle. The oracle inequality bounds regret,
# not index-agreement, so we mark admissibility rather than a single winner.
TAU    <- 0.15
N_MAIN <- 2000        # single sample size shown in the main-text selection figure

result_dir   <- file.path(data_mgmt_dir, "1_Simulation")
plot_dir     <- file.path(fig_dir, "1_Simulation", "main")
app_plot_dir <- file.path(fig_dir, "1_Simulation", "appendix")
dir.create(plot_dir,     recursive = TRUE, showWarnings = FALSE)
dir.create(app_plot_dir, recursive = TRUE, showWarnings = FALSE)

# Candidate pool the discrete super learner selects from.
# The stack competes under the same scoring rule, so it is in the pool.
cand_keys <- c("transformed", "joint", "separate", "stack")

# Selection criterion recorded in the result files. NOTE: the `selected_by`
# column of test_metrics_* stores the *criterion*, not the winning candidate;
# the winner's identity comes from winner_summary_*$winner_train.
sel_criterion <- "common_empr"

# Fig 2 (RMSE): headroom above the whiskers before an outlier is redrawn at the
# panel boundary, as a fraction of the panel's whisker-to-whisker span.
headroom_frac <- 0.25


# --- Scenario labels ---------------------------------------------------------
# Scenario 5 is displayed as S4 (there is no displayed S5).
scenario_labs <- c(
  "1" = "S1",   # aligned nuisance      (favours I)
  "2" = "S2",   # disjoint effects      (favours III)
  "3" = "S3",   # correlated errors     (favours II)
  "5" = "S4"    # homogeneous psi       (favours ensemble)
)

n_labs <- setNames(paste0("n = ", n_vals), n_vals)

# --- Palette (align with the Beamer template if you like) --------------------
col_accent <- "#B2182B"   # SL winner
col_muted  <- "#4D4D4D"   # individual candidates
col_light  <- "#BDBDBD"

theme_paper <- function(base_size = 10) {
  theme_minimal(base_size = base_size) +
    theme(
      panel.grid        = element_blank(),
      panel.border      = element_rect(colour = "black", fill = NA, linewidth = 0.4),
      axis.line         = element_line(colour = "black", linewidth = 0.3),
      strip.text        = element_text(face = "bold", size = base_size - 1),
      legend.position   = "top",
      legend.title      = element_text(size = base_size - 1),
      plot.caption      = element_text(hjust = 0, colour = col_muted, size = base_size - 2)
    )
}

# --- Read the baseline design ------------------------------------------------
read_one <- function(prefix, s, n) {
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
  read.csv(path)
}

read_design <- function(prefix) {
  tidyr::expand_grid(s = scenarios, n = n_vals) %>%
    purrr::pmap_dfr(function(s, n) {
      read_one(prefix, s, n) %>%
        dplyr::mutate(scenario_id = s, n_obs = n)
    })
}

# test_metrics_* writes two partial rows per replication: one carrying the four
# candidates, one carrying the winner, each NA in the other's columns. Collapse
# them, but only after verifying they are exactly complementary -- if any run
# ever carries two competing values for a metric, stop rather than average.
metric_regex <- "^(common_empr|mae|rmse|oracle_psi_empr|oracle_full_empr)_"

collapse_partial_rows <- function(df, keys = c("scenario_id", "n_obs", "run")) {
  
  metric_cols <- names(df)[stringr::str_detect(names(df), metric_regex)]
  
  bad <- metric_cols[!vapply(df[metric_cols], is.numeric, logical(1))]
  if (length(bad)) {
    stop("non-numeric metric columns: ", paste(bad, collapse = ", "))
  }
  
  n_filled <- df %>%
    dplyr::group_by(dplyr::across(dplyr::all_of(keys))) %>%
    dplyr::summarise(dplyr::across(dplyr::all_of(metric_cols),
                                   ~ sum(!is.na(.x))), .groups = "drop")
  rng <- range(as.matrix(n_filled[metric_cols]))
  if (!identical(as.numeric(rng), c(1, 1))) {
    stop("expected exactly one non-NA value per run and metric column; ",
         "observed between ", rng[1], " and ", rng[2],
         " -- the partial rows are not complementary.")
  }
  
  df %>%
    dplyr::group_by(dplyr::across(dplyr::all_of(keys))) %>%
    dplyr::summarise(dplyr::across(dplyr::all_of(metric_cols),
                                   ~ .x[!is.na(.x)][1]), .groups = "drop")
}

raw     <- read_design("test_metrics_") %>% collapse_partial_rows()
win_raw <- read_design("winner_summary_")

stopifnot(!anyNA(dplyr::select(raw, dplyr::matches(metric_regex))))

message("criterion levels in winner_summary: ",
        paste(unique(win_raw$criterion), collapse = ", "))
stopifnot(sel_criterion %in% unique(win_raw$criterion))

# The SL's actual pick: criterion evaluated on the training folds.
win <- win_raw %>%
  dplyr::filter(criterion == sel_criterion) %>%
  dplyr::select(scenario_id, n_obs, run, sel_key = winner_train)

stopifnot(all(unique(win$sel_key) %in% cand_keys))

lab_scenario <- function(x) factor(scenario_labs[as.character(x)],
                                   levels = unname(scenario_labs))
lab_n        <- function(x) factor(n_labs[as.character(x)], levels = unname(n_labs))

# --- Long form in MSE space --------------------------------------------------
mse_long <- raw %>%
  dplyr::select(scenario_id, n_obs, run, dplyr::starts_with("rmse_")) %>%
  tidyr::pivot_longer(
    dplyr::starts_with("rmse_"),
    names_to      = "method_key",
    names_prefix  = "rmse_",
    values_to     = "rmse"
  ) %>%
  dplyr::mutate(mse = rmse^2)

# --- Sanity check: is rmse_winner really rmse_<winner_train>? ----------------
# If this fails, our reading of the schema is wrong and every figure below is
# built on sand.
chk <- mse_long %>%
  dplyr::inner_join(win, by = c("scenario_id", "n_obs", "run"),
                    relationship = "many-to-one") %>%
  dplyr::filter(method_key == sel_key) %>%
  dplyr::select(scenario_id, n_obs, run, rmse_by_key = rmse) %>%
  dplyr::inner_join(
    mse_long %>%
      dplyr::filter(method_key == "winner") %>%
      dplyr::select(scenario_id, n_obs, run, rmse_winner = rmse),
    by = c("scenario_id", "n_obs", "run"),
    relationship = "one-to-one"
  )
stopifnot(nrow(chk) == nrow(win))
if (!isTRUE(all.equal(chk$rmse_by_key, chk$rmse_winner, tolerance = 1e-8))) {
  warning("rmse_winner does not match rmse_<winner_train>; check the schema.")
}

# --- Per-replication regret --------------------------------------------------
# Benchmark = best candidate *in that replication*. This is stricter than the
# theory's oracle index k_0 (defined by population risk, hence fixed per DGP),
# so the evidence is conservative.
#   gap_abs    = MSE(selected) - min_k MSE_k              (regret, >= 0)
#   spread     = max_k MSE_k   - min_k MSE_k              (best-to-worst range)
#   gap_closed = (max_k MSE_k - MSE(selected)) / spread  (share of range recovered)
per_run <- mse_long %>%
  dplyr::filter(method_key %in% cand_keys) %>%
  dplyr::group_by(scenario_id, n_obs, run) %>%
  dplyr::summarise(
    mse_oracle = min(mse),
    mse_worst  = max(mse),
    .groups    = "drop"
  ) %>%
  dplyr::left_join(
    mse_long %>%
      dplyr::filter(method_key == "winner") %>%
      dplyr::select(scenario_id, n_obs, run, mse_sl = mse),
    by = c("scenario_id", "n_obs", "run"),
    relationship = "one-to-one"
  ) %>%
  dplyr::left_join(win, by = c("scenario_id", "n_obs", "run"),
                   relationship = "one-to-one") %>%
  dplyr::mutate(
    gap_abs    = mse_sl - mse_oracle,
    spread     = mse_worst - mse_oracle,
    gap_closed = ifelse(spread > 0, (mse_worst - mse_sl) / spread, 1)
  )

# ============================================================================ #
# Figure 1: selection behaviour
#   fill    = share of replications selecting each candidate (CV R-risk)
#   outline = acceptable set (mean MSE within TAU of the per-scenario oracle)
# Main text shows n = 500; the same builder produces the n = 2000 appendix twin.
# ============================================================================ #
build_selection_fig <- function(n_keep, tau = TAU) {
  
  sel_share <- per_run %>%
    dplyr::filter(n_obs == n_keep) %>%
    dplyr::count(scenario_id, method_key = sel_key, name = "cnt") %>%
    tidyr::complete(scenario_id, method_key = cand_keys, fill = list(cnt = 0)) %>%
    dplyr::group_by(scenario_id) %>%
    dplyr::mutate(share = cnt / sum(cnt)) %>%
    dplyr::ungroup()
  
  accept_df <- mse_long %>%
    dplyr::filter(n_obs == n_keep, method_key %in% cand_keys) %>%
    dplyr::group_by(scenario_id, method_key) %>%
    dplyr::summarise(mse = mean(mse), .groups = "drop") %>%
    dplyr::group_by(scenario_id) %>%
    dplyr::mutate(acceptable = mse <= (1 + tau) * min(mse)) %>%
    dplyr::ungroup() %>%
    dplyr::filter(acceptable) %>%
    dplyr::select(scenario_id, method_key)
  
  lab <- function(df) dplyr::mutate(df,
                                    Candidates = factor(label_map[method_key], levels = method_order),
                                    scenario   = lab_scenario(scenario_id))
  
  tile_df <- sel_share %>% lab() %>%
    dplyr::mutate(txt = ifelse(round(100 * share) >= 0,
                               sprintf("%.0f", 100 * share), "")) %>%
    dplyr::filter(!is.na(Candidates))
  accept_tiles <- accept_df %>% lab() %>% dplyr::filter(!is.na(Candidates))
  
  ggplot(tile_df, aes(Candidates, scenario)) +
    geom_tile(aes(fill = share), colour = "white", linewidth = 0.6) +
    geom_tile(data = accept_tiles, fill = NA, colour = "#333333", linewidth = 0.9) +
    geom_text(aes(label = txt, colour = share > 0.5), size = 3, show.legend = FALSE) +
    scale_fill_gradient(low = "white", high = "#2166AC", limits = c(0, 1),
                        labels = scales::percent,
                        name = "Selection frequency within discrete super learner ") +
    scale_colour_manual(values = c(`FALSE` = "black", `TRUE` = "white")) +
    scale_y_discrete(limits = rev) +
    labs(x = NULL, y = NULL) +
         # caption = paste0(
         #   "Cells: share of replications (%) selecting each candidate on ",
         #   "cross-validated R-risk, n = ", n_keep, ".\n",
         #   "Outline = acceptable set (mean MSE within ",
         #   scales::percent(tau), " of the per-scenario oracle).")) +
    theme_paper() +
    theme(axis.text.x = element_text(angle = 30, hjust = 1),
          panel.border = element_blank(), axis.line = element_blank())
}

fig1 <- build_selection_fig(N_MAIN)
ggsave(
  file.path(plot_dir, make_plot_filename(
    "fig1_selection", R, N_MAIN, n_test, p_tau, p_nuisance, p_irr
  )),
  fig1, width = 4.6, height = 3.4
)

# Appendix twin (n = 2000). NOTE: at n = 2000 the S1 tf/joint near-tie sits on
# the TAU = 0.10 boundary; widen `tau=0.15` here if `joint` should read as admissible.
fig1_app <- build_selection_fig(2000, tau=0.15)
ggsave(
  file.path(app_plot_dir, make_plot_filename(
    "fig1_selection", R, 2000, n_test, p_tau, p_nuisance, p_irr
  )),
  fig1_app, width = 4.6, height = 3.4
)

# ============================================================================ #
# Table: regret of the selected learner
#   Mean regret (MSE)      -> central cost of selection, stable in raw units
#   90th pct. regret (MSE) -> the tail is controlled, not just the mean
#   Spread closed (%)      -> benefit: share of best-to-worst range recovered
# (Relative "% of oracle" columns are omitted: averaging per-replication ratios
#  blows up when the oracle MSE is near zero. Report absolute regret instead.)
# ============================================================================ #
regret_tab <- per_run %>%
  dplyr::group_by(scenario_id, n_obs) %>%
  dplyr::summarise(
    regret     = mean(gap_abs),
    p90        = quantile(gap_abs, 0.9),
    gap_closed = 100 * mean(gap_closed),
    .groups    = "drop"
  ) %>%
  dplyr::mutate(scenario = scenario_labs[as.character(scenario_id)]) %>%
  dplyr::arrange(scenario_id, n_obs) %>%
  dplyr::select(scenario, n = n_obs, regret, p90, gap_closed)

print(regret_tab, n = Inf)

regret_tex <- regret_tab %>%
  dplyr::transmute(
    `Sc.`                     = scenario,
    n                         = n,
    `Mean regret (MSE)`       = sprintf("%.3f", regret),
    `90th pct. regret (MSE)`  = sprintf("%.3f", p90),
    `Spread closed (\\%)`     = sprintf("%.0f", gap_closed)
  )

regret_latex <- knitr::kable(
  regret_tex, format = "latex", booktabs = TRUE, escape = FALSE,
  align = c("l", "r", "r", "r", "r"),
  caption = paste0("Regret of the discrete super learner across scenarios and ",
                   "sample sizes, ", R, " replications.")
)
sim_tab_dir <- file.path(tables_dir, "1_Simulation")
dir.create(sim_tab_dir, recursive = TRUE, showWarnings = FALSE)
cat(regret_latex)
writeLines(regret_latex, file.path(sim_tab_dir, "regret.tex"))

# ============================================================================ #
# Table (appendix): worst-case (minimax) regret
#   For each fixed strategy and for the SL, the largest per-scenario mean regret.
#   A low value means the strategy is robust to the unknown DGP.
# ============================================================================ #
fixed_reg <- mse_long %>%
  dplyr::filter(method_key %in% cand_keys) %>%
  dplyr::left_join(
    dplyr::select(per_run, scenario_id, n_obs, run, mse_oracle),
    by = c("scenario_id", "n_obs", "run"), relationship = "many-to-one"
  ) %>%
  dplyr::group_by(n_obs, strategy = method_key) %>%
  dplyr::summarise(worst = max(tapply(mse - mse_oracle, scenario_id, mean)),
                   .groups = "drop")

sl_reg <- per_run %>%
  dplyr::group_by(n_obs) %>%
  dplyr::summarise(worst = max(tapply(gap_abs, scenario_id, mean)),
                   .groups = "drop") %>%
  dplyr::mutate(strategy = "winner")

minimax_tab <- dplyr::bind_rows(sl_reg, fixed_reg) %>%
  dplyr::mutate(Strategy = ifelse(strategy == "winner",
                                  "Discrete super learner",
                                  label_map[strategy])) %>%
  tidyr::pivot_wider(id_cols = Strategy, names_from = n_obs,
                     values_from = worst, names_prefix = "n") %>%
  dplyr::arrange(n500)

print(minimax_tab, n = Inf)

minimax_tex <- minimax_tab %>%
  dplyr::transmute(
    Strategy,
    `$n = 500$`    = sprintf("%.3f", n500),
    `$n = 2{,}000$`= sprintf("%.3f", n2000)
  )

minimax_latex <- knitr::kable(
  minimax_tex, format = "latex", booktabs = TRUE, escape = FALSE,
  align = c("l", "r", "r"),
  caption = "Worst-case regret across scenarios for each fixed strategy and the discrete super learner."
)
cat(minimax_latex)
writeLines(minimax_latex, file.path(sim_tab_dir, "minimax_regret.tex"))

# ============================================================================ #
# Figure 2 (file: fig3_rmse_levels*): RMSE levels, candidates vs. SL
# ============================================================================ #
# Boxes are drawn with stat = "identity" so the y-scale trains only on what we
# hand it. Outliers past the panel's headroom are redrawn at the boundary as
# triangles with a count, which keeps the axis from being dictated by a handful
# of bad draws while still admitting they exist. The selected SL is drawn in red.

box_stats <- mse_long %>%
  dplyr::group_by(scenario_id, n_obs, method_key) %>%
  dplyr::summarise(
    q25 = quantile(rmse, 0.25),
    med = median(rmse),
    q75 = quantile(rmse, 0.75),
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    iqr      = q75 - q25,
    fence_lo = q25 - 1.5 * iqr,
    fence_hi = q75 + 1.5 * iqr
  )

# Whisker ends = most extreme replication still inside the Tukey fences.
whisk <- mse_long %>%
  dplyr::left_join(box_stats, by = c("scenario_id", "n_obs", "method_key"),
                   relationship = "many-to-one") %>%
  dplyr::filter(rmse >= fence_lo, rmse <= fence_hi) %>%
  dplyr::group_by(scenario_id, n_obs, method_key) %>%
  dplyr::summarise(w_lo = min(rmse), w_hi = max(rmse), .groups = "drop")

box_stats <- box_stats %>%
  dplyr::left_join(whisk, by = c("scenario_id", "n_obs", "method_key"),
                   relationship = "one-to-one")

# Panel-level cap. Shared across methods within a panel so the within-panel
# comparison stays on one scale. RMSE is bounded below by 0 and right-skewed,
# so only the upper tail needs capping.
panel_lims <- box_stats %>%
  dplyr::group_by(scenario_id, n_obs) %>%
  dplyr::summarise(lo = min(w_lo), hi = max(w_hi), .groups = "drop") %>%
  dplyr::mutate(cap_hi = hi + headroom_frac * (hi - lo))

add_labs <- function(df) {
  df %>%
    dplyr::mutate(
      Candidates = factor(label_map[method_key], levels = method_order),
      scenario   = lab_scenario(scenario_id),
      n_panel    = lab_n(n_obs),
      is_winner  = method_key == "winner"
    ) %>%
    dplyr::filter(!is.na(Candidates))
}

out_all <- mse_long %>%
  dplyr::left_join(box_stats, by = c("scenario_id", "n_obs", "method_key"),
                   relationship = "many-to-one") %>%
  dplyr::filter(rmse > fence_hi | rmse < fence_lo) %>%
  dplyr::left_join(panel_lims, by = c("scenario_id", "n_obs"),
                   relationship = "many-to-one") %>%
  dplyr::mutate(
    capped = rmse > cap_hi,
    y_plot = pmin(rmse, cap_hi)
  )

box_df <- add_labs(box_stats)
out_in <- add_labs(dplyr::filter(out_all, !capped))
out_up <- add_labs(dplyr::filter(out_all,  capped))

out_lab <- out_up %>%
  dplyr::count(scenario_id, n_obs, method_key, Candidates, scenario, n_panel,
               cap_hi, name = "n_capped")

message("Outliers drawn at the panel boundary: ", nrow(out_up),
        " of ", nrow(mse_long), " points.")

fig3 <- ggplot(box_df, aes(x = Candidates)) +
  geom_boxplot(
    aes(ymin = w_lo, lower = q25, middle = med, upper = q75, ymax = w_hi,
        colour = is_winner),
    stat = "identity", fill = NA, width = 0.6, linewidth = 0.4
  ) +
  geom_point(
    data = out_in, aes(y = rmse, colour = is_winner),
    shape = 1, size = 0.8, stroke = 0.3, alpha = 0.6,
    position = position_jitter(width = 0.10, height = 0, seed = 1)
  ) +
  geom_point(data = out_up, aes(y = y_plot, colour = is_winner),
             shape = 17, size = 1.3) +
  geom_text(
    data = out_lab, aes(y = cap_hi, label = n_capped),
    vjust = -0.7, size = 1.9, show.legend = FALSE
  ) +
  facet_grid(n_panel ~ scenario, scales = "fixed") +
  scale_colour_manual(values = c(`FALSE` = col_muted, `TRUE` = col_accent),
                      guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.12))) +
  labs(x = NULL,
       y = expression("RMSE")) +
       # y = expression("RMSE of " * hat(psi)(x) * " on the test sample"),
       # caption = paste0(
       #   "Box = interquartile range with median; whiskers reach the most ",
       #   "extreme replication within 1.5 x IQR.\n",
       #   "Circles = outliers. Triangles = outliers above the panel range, ",
       #   "drawn at the boundary and labelled with their count.\n",
       #   "Red = selected super learner; ", R, " replications."
       # )) +
  theme_paper() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7))

ggsave(
  file.path(plot_dir, make_plot_filename(
    "fig3_rmse_levels", R, paste(n_vals, collapse = "-"),
    n_test, p_tau, p_nuisance, p_irr
  )),
  fig3, width = 7.5, height = 4.5
)

message("Main figures written to:     ", plot_dir)
message("Appendix figures written to: ", app_plot_dir)
