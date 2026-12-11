# ---------------------------------------------------------------------------- #
# Simulation design: one place for all settings.
# Read by run_experiment.R and the three evaluate_*.R scripts, so result file
# names always match.
# ---------------------------------------------------------------------------- #

R               <- 100            # replications per setting
n_vals          <- c(500, 2000)   # training sample sizes
n_test          <- 1000           # test sample size
k               <- 5              # cross-fitting folds
p_tau           <- 2
p_nuisance_vals <- c(2, 4)
p_irr_vals      <- c(5, 20)
scenarios       <- c(1, 2, 3, 5)  # code scenario 5 is S4 in the paper

# Baseline design shown in the main text
p_nuisance_main <- 2
p_irr_main      <- 5
