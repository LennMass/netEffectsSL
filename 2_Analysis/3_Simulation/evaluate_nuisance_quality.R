# ---------------------------------------------------------------------------- #
# Section 5 (appendix): nuisance-quality check
#   Fig N1  Out-of-fold RMSE of each nuisance vs. its truth, by scenario and n.
# ---------------------------------------------------------------------------- #

rm(list = objects()); gc()
source(here::here("0_config.R"))
source(file.path(fun_dir, "5_sims_evaluation_functions.R"))   # make_plot_filename
stopifnot(exists("make_plot_filename"))

library(ggplot2); library(dplyr); library(tidyr); library(purrr)
library(latex2exp)

# --- Settings ----------------------------------------------------------------
n_vals     <- c(500, 2000)
n_test     <- 1000
R          <- 100
p_tau      <- 2
p_nuisance <- 2      # baseline design (previewed file was 4; set to match yours)
p_irr      <- 5      #                                        (previewed 20)
scenarios  <- c(1, 2, 3, 5)

result_dir <- file.path(data_mgmt_dir, "1_Simulation")
plot_dir   <- file.path(fig_dir, "1_Simulation", "appendix")
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

# --- Labels ------------------------------------------------------------------
# muY, muC -> separate; muZ -> transformed (direct E[Z|x]);
# muY - muC -> joint (E[Z|x] via component difference); e -> shared propensity.
nuis_order <- c("RMSE_e", "RMSE_muY", "RMSE_muC", "RMSE_muZ", "RMSE_muYC")
lab_tex <- c(
  RMSE_e    = "$\\widehat{e}(x)$",
  RMSE_muY  = "$\\widehat{m}_Y(x)$",
  RMSE_muC  = "$\\widehat{m}_C(x)$",
  RMSE_muZ  = "$\\widehat{m}_Z(x)$",
  RMSE_muYC = "$\\widehat{m}_Y(x)-\\widehat{m}_C(x)$"
)
lab_math <- vapply(lab_tex, function(s) TeX(s, output = "character"), character(1))

scenario_labs <- c("1" = "S1", "2" = "S2", "3" = "S3", "5" = "S4")
lab_scenario  <- function(x) factor(scenario_labs[as.character(x)],
                                    levels = unname(scenario_labs))
lab_n         <- function(x) factor(paste0("n = ", x),
                                    levels = paste0("n = ", n_vals))

col_muted <- "#4D4D4D"
theme_paper <- function(base_size = 10) {
  theme_minimal(base_size = base_size) +
    theme(panel.grid      = element_blank(),
          panel.border    = element_rect(colour = "black", fill = NA, linewidth = 0.4),
          axis.line       = element_line(colour = "black", linewidth = 0.3),
          strip.text      = element_text(size = base_size),
          legend.position = "top",
          plot.caption    = element_text(hjust = 0, colour = col_muted, size = base_size - 2))
}

# --- Read --------------------------------------------------------------------
nuis_path <- function(s, n) file.path(result_dir, paste0(
  "test_nuisance_quality_scenario_", s, "_R_", R, "_n_", n,
  "_ntest_", n_test, "_ptau_", p_tau,
  "_pnuisance_", p_nuisance, "_pirr_", p_irr, ".csv"))

nuis <- tidyr::expand_grid(s = scenarios, n = n_vals) %>%
  purrr::pmap_dfr(function(s, n) {
    read.csv(nuis_path(s, n)) %>% dplyr::mutate(scenario_id = s, n_obs = n)
  }) %>%
  dplyr::filter(sample == "test")

stopifnot(all(nuis_order %in% unique(nuis$nuisance)))

# --- Figure ------------------------------------------------------------------
n1_df <- nuis %>%
  dplyr::mutate(
    Nuisance = factor(lab_math[nuisance], levels = lab_math[nuis_order]),
    scenario = lab_scenario(scenario_id),
    n_grp    = lab_n(n_obs)
  ) %>%
  dplyr::filter(!is.na(Nuisance))

figN1 <- ggplot(n1_df, aes(scenario, rmse, fill = n_grp)) +
  geom_boxplot(width = 0.7, linewidth = 0.3, outlier.size = 0.4,
               position = position_dodge(width = 0.8)) +
  facet_wrap(~ Nuisance, scales = "free_y", nrow = 1, labeller = label_parsed) +
  scale_fill_manual(values = c("grey70", "grey35"), name = NULL) +
  labs(x = NULL, y = "RMSE") +
  theme_paper() +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))

ggsave(
  file.path(plot_dir, make_plot_filename(
    "figN1_nuisance_accuracy", R, paste(n_vals, collapse = "-"),
    n_test, p_tau, p_nuisance, p_irr
  )),
  figN1, width = 9.5, height = 3.2
)

message("Nuisance figure written to: ", plot_dir)