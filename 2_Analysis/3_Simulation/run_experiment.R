# ---------------------------------------------------------------------------- #
# "A super learner for heterogeneous net treatment effects"
#
# Experiment section 5: Simulation loop
# ---------------------------------------------------------------------------- #

rm(list=objects())
gc()
source(here::here("0_config.R"))

library(grf)
library(ggplot2)
library(dplyr)
library(tidyr)
library(sl3)


# load functions
source(file.path(fun_dir, "1_dgp_scen1235.R"))
source(file.path(fun_dir, "2_nuisance_learners.R"))
source(file.path(fun_dir, "3_net_effect_learners.R"))
source(file.path(fun_dir, "4_select_winner.R")) 
source(file.path(fun_dir, "utils","MLfunc.R"))

set.seed(12345)


# ---------------------------------------------------------------------------- #
# Set simulation parameters
# ---------------------------------------------------------------------------- #

source(file.path(scripts_dir, "settings.R"))
n          <- n_vals
p_nuisance <- p_nuisance_vals
p_irr      <- p_irr_vals

dir.create(file.path(data_mgmt_dir, "1_Simulation"), recursive = TRUE, showWarnings = FALSE)


for (s in scenarios) {
	
	for (nn in n) {
		
		for (pnuis in p_nuisance) {
			
			for (pirr in p_irr) {
				
				# initialize list for storing results in specific setting
			  all_train_results <- list()
			  all_test_results <- list()
			  all_train_nuisances <- list()
			  all_test_nuisances <- list()
			  all_winners <- list()
				
				# Loop over runs
				for (r in 1:R){ # Loop over runs
					
				  # 0. Generate data ------------------------------------------------------------
				  
				  full_dat <- simulate_data(
				    scenario    = s,
				    n           = nn,
				    p_tau       = p_tau,
				    p_nuisance  = pnuis,
				    p_irr       = pirr,
				    confounding = 0,
				    rho         = 0.8,
				    seed        = NULL
				  )
				  
				  full_test_dat <- simulate_data(
				    scenario    = s,
				    n           = n_test,
				    p_tau       = p_tau,
				    p_nuisance  = pnuis,
				    p_irr       = pirr,
				    confounding = 0,
				    rho         = 0.8,
				    seed        = NULL
				  )
				  
				  dat <- full_dat$data
				  test_dat <- full_test_dat$data
				  
				  # 1. Define cross-fitting folds -----------------------------------------------
				  
				  cvidx <- sample(rep(seq_len(k), length.out = nrow(dat)))
				  
				  # 2. Estimate nuisance parameters ---------------------------------------------
				  
				  nuisance_fit <- estimate_nuisance(
				    dat = dat,
				    cvidx = cvidx,
				    test_dat = test_dat
				  )
				  
				  # 3. Fit candidate learners ---------------------------------------------------
				  
				  learner_fit <- fit_candidate_learners(
				    dat = dat,
				    nuisance = nuisance_fit,
				    cvidx = cvidx,
				    test_dat = test_dat
				  )
				  
				  # 4. Build evaluation data set ------------------------------------------------
				  
				  train_eval_dat <- cbind(
				    dat,
				    nuisance_fit$train,
				    learner_fit$train
				  )
				  
				  train_eval_dat <- cbind(
				    train_eval_dat,
				    theta = full_dat$truth$psi,
				    mu0_Y = full_dat$truth$mu_Y,
				    mu0_C = full_dat$truth$mu_C,
				    mu0_Z = full_dat$truth$mu_Y - full_dat$truth$mu_C,
				    e0    = full_dat$truth$e
				  )
				  
				  # 5. Build test evaluation data set -------------------------------------------
				  
				  test_eval_dat <- cbind(
				    test_dat,
				    nuisance_fit$test,
				    learner_fit$test
				  )
				  
				  test_eval_dat <- cbind(
				    test_eval_dat,
				    theta = full_test_dat$truth$psi,
				    mu0_Y = full_test_dat$truth$mu_Y,
				    mu0_C = full_test_dat$truth$mu_C,
				    mu0_Z = full_test_dat$truth$mu_Y - full_test_dat$truth$mu_C,
				    e0    = full_test_dat$truth$e
				  )
				  
				  # 6. Compute learner performance ----------------------------------------------
				  
				  metrics_train <- compute_metrics(train_eval_dat)
				  metrics_test <- compute_metrics(test_eval_dat)
				  
				  winner_train <- select_winner(
				    metrics = metrics_train,
				    criterion = "common_empr"
				  )
				  
				  # Add winner row to training metric table
				  winner_row <- metrics_train %>%
				    dplyr::filter(candidate == winner_train$candidate) %>%
				    dplyr::mutate(
				      candidate = "winner",
				      selected_by = winner_train$criterion
				    )
				  
				  metrics_train <- dplyr::bind_rows(metrics_train, winner_row)
				  
				  winner_test <- select_winner(
				    metrics = metrics_test,
				    criterion = "common_empr"
				  )
				  
				  test_metric_selected <- metrics_test %>%
				    dplyr::filter(candidate == winner_train$candidate) %>%
				    dplyr::pull(common_empr)
				  
				  winner_row_test <- metrics_test %>%
				    dplyr::filter(candidate == winner_train$candidate) %>%
				    dplyr::mutate(
				      candidate = "winner",
				      selected_by = winner_train$criterion
				    )
				  
				  metrics_test <- dplyr::bind_rows(metrics_test, winner_row_test)
				  
				  # 7. Compute nuisance quality -------------------------------------------------
				  
				  nuisance_quality_train <- evaluate_nuisance(train_eval_dat)
				  nuisance_quality_test  <- evaluate_nuisance(test_eval_dat)
				  
				  # 8. Store training learner performance --------------------------------------
				  
				  train_metrics_wide <- metrics_train %>%
				    dplyr::mutate(candidate = make.names(candidate)) %>%
				    tidyr::pivot_wider(
				      names_from = candidate,
				      values_from = c(common_empr, mae, rmse, oracle_psi_empr, oracle_full_empr),
				      names_glue = "{.value}_{candidate}"
				    ) %>%
				    dplyr::mutate(
				      sample = "train",
				      selected_by = winner_train$criterion,
				      scenario = s,
				      run = r,
				      n = nn,
				      n_test = n_test,
				      p_tau = p_tau,
				      p_nuisance = pnuis,
				      p_irr = pirr
				    )
				  
				  all_train_results[[r]] <- train_metrics_wide
				  
				  # 9. Store test learner performance -----------------------------------------
				  
				  test_metrics_wide <- metrics_test %>%
				    dplyr::mutate(candidate = make.names(candidate)) %>%
				    tidyr::pivot_wider(
				      names_from = candidate,
				      values_from = c(common_empr, mae, rmse, oracle_psi_empr, oracle_full_empr),
				      names_glue = "{.value}_{candidate}"
				    ) %>%
				    dplyr::mutate(
				      sample = "test",
				      selected_by = winner_train$criterion,
				      scenario = s,
				      run = r,
				      n = nn,
				      n_test = n_test,
				      p_tau = p_tau,
				      p_nuisance = pnuis,
				      p_irr = pirr
				    )
				  
				  all_test_results[[r]] <- test_metrics_wide
				  
				  # 10. Store training nuisance quality ---------------------------------------
				  
				  nuisance_quality_train <- nuisance_quality_train %>%
				    dplyr::mutate(
				      sample = "train",
				      scenario = s,
				      run = r,
				      n = nn,
				      n_test = n_test,
				      p_tau = p_tau,
				      p_nuisance = pnuis,
				      p_irr = pirr
				    )
				  
				  all_train_nuisances[[r]] <- nuisance_quality_train
				  
				  # 11. Store test nuisance quality -------------------------------------------
				  
				  nuisance_quality_test <- nuisance_quality_test %>%
				    dplyr::mutate(
				      sample = "test",
				      scenario = s,
				      run = r,
				      n = nn,
				      n_test = n_test,
				      p_tau = p_tau,
				      p_nuisance = pnuis,
				      p_irr = pirr
				    )
				  
				  all_test_nuisances[[r]] <- nuisance_quality_test
				  
				  # 9. Store winner information -------------------------------------------------
				  
				  winner_info <- data.frame(
				    scenario = s,
				    run = r,
				    n = nn,
				    n_test = n_test,
				    p_tau = p_tau,
				    p_nuisance = pnuis,
				    p_irr = pirr,
				    criterion = winner_train$criterion,
				    winner_train = winner_train$candidate,
				    winner_test = winner_test$candidate,
				    same_winner = winner_train$candidate == winner_test$candidate,
				    train_metric = winner_train$metric_value,
				    test_metric_selected = test_metric_selected,
				    test_metric_best = winner_test$metric_value
				  )
				  
				  all_winners[[r]] <- winner_info
					
					# Print system time
					print(Sys.time())
					print(paste("Sim run", r, "of", R,
											", scenario ", s,
											", n ", nn,
											", p_nuisance ", pnuis,
											", p_irr ", pirr,
											"finished.", sep=" "))
					
				}
				
			  # Store results in data frames
			  train_results_df <- dplyr::bind_rows(all_train_results)
			  test_results_df <- dplyr::bind_rows(all_test_results)
			  train_nuis_quality_df <- dplyr::bind_rows(all_train_nuisances)
			  test_nuis_quality_df <- dplyr::bind_rows(all_test_nuisances)
			  winner_df <- dplyr::bind_rows(all_winners)
				
			  # Save training learner metrics
			  write.csv(
			    train_results_df,
			    file.path(
			      data_mgmt_dir,
			      "1_Simulation",
			      paste0(
			        "train_metrics_",
			        "scenario_", s,
			        "_R_", R,
			        "_n_", nn,
			        "_ntest_", n_test,
			        "_ptau_", p_tau,
			        "_pnuisance_", pnuis,
			        "_pirr_", pirr,
			        ".csv"
			      )
			    ),
			    row.names = FALSE
			  )
			  
			  # Save test learner metrics
			  write.csv(
			    test_results_df,
			    file.path(
			      data_mgmt_dir,
			      "1_Simulation",
			      paste0(
			        "test_metrics_",
			        "scenario_", s,
			        "_R_", R,
			        "_n_", nn,
			        "_ntest_", n_test,
			        "_ptau_", p_tau,
			        "_pnuisance_", pnuis,
			        "_pirr_", pirr,
			        ".csv"
			      )
			    ),
			    row.names = FALSE
			  )
			  
			  # Save training nuisance quality
			  write.csv(
			    train_nuis_quality_df,
			    file.path(
			      data_mgmt_dir,
			      "1_Simulation",
			      paste0(
			        "train_nuisance_quality_",
			        "scenario_", s,
			        "_R_", R,
			        "_n_", nn,
			        "_ntest_", n_test,
			        "_ptau_", p_tau,
			        "_pnuisance_", pnuis,
			        "_pirr_", pirr,
			        ".csv"
			      )
			    ),
			    row.names = FALSE
			  )
			  
			  # Save test nuisance quality
			  write.csv(
			    test_nuis_quality_df,
			    file.path(
			      data_mgmt_dir,
			      "1_Simulation",
			      paste0(
			        "test_nuisance_quality_",
			        "scenario_", s,
			        "_R_", R,
			        "_n_", nn,
			        "_ntest_", n_test,
			        "_ptau_", p_tau,
			        "_pnuisance_", pnuis,
			        "_pirr_", pirr,
			        ".csv"
			      )
			    ),
			    row.names = FALSE
			  )
			  
			  # Save winner summary
			  write.csv(
			    winner_df,
			    file.path(
			      data_mgmt_dir,
			      "1_Simulation",
			      paste0(
			        "winner_summary_",
			        "scenario_", s,
			        "_R_", R,
			        "_n_", nn,
			        "_ntest_", n_test,
			        "_ptau_", p_tau,
			        "_pnuisance_", pnuis,
			        "_pirr_", pirr,
			        ".csv"
			      )
			    ),
			    row.names = FALSE
			  )
				
				
			} # end of pirr loop
			
		} # end of pnuis loop
		
	} # end of nn loop
	
} # end of s loop

writeLines(capture.output(sessionInfo()),
           file.path(data_mgmt_dir, "1_Simulation", "sessionInfo_run_experiment.txt"))
