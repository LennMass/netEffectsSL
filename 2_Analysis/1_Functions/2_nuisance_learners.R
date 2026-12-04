# ---------------------------------------------------------------------------- #
# nuis_est: Estimate nuisance parameters for outcome, cost, net outcome, and
#          propensity score.
#
# Inputs:  Training data, cross-validation fold indices, optional test data.
# Outputs: Cross-fitted nuisance predictions for training data and optional
#          nuisance predictions for test data.
# Used in: Candidate learners and super learner selection.
# ------------------------------------------------------------------------------

estimate_nuisance <- function(dat, cvidx, test_dat = NULL, known_propensity = NULL){
  
  covars <- dat %>%
    dplyr::select(starts_with("X")) %>%
    colnames()
  
  dat <- dat %>%
    dplyr::mutate(Z = Y - C)
  
  if (!is.null(test_dat)) {
    test_dat <- test_dat %>%
      dplyr::mutate(Z = Y - C)
  }
  
  n <- nrow(dat)
  k <- length(unique(cvidx))
  
  # Initialize cross-fitted nuisance predictions for training data
  Y.hat <- numeric(n)
  C.hat <- numeric(n)
  Z.hat <- numeric(n)
  W.hat <- numeric(n)
  
  # Cross-fitted nuisance predictions for training data -----
  for (i in seq_len(k)) {
    print(paste("Start: k =", i))
    
    train_idx <- cvidx != i
    valid_idx <- cvidx == i
    
    valid_task_continuous <- make_sl3_Task(
      data = dat[valid_idx, , drop = FALSE],
      covariates = covars,
      outcome = "Y",
      outcome_type = "continuous"
    )
    
    valid_task_binomial <- make_sl3_Task(
      data = dat[valid_idx, , drop = FALSE],
      covariates = covars,
      outcome = "W",
      outcome_type = "binomial"
    )
    
    # Outcome nuisance: E[Y | X]
    task_train <- make_sl3_Task(
      data = dat[train_idx, , drop = FALSE],
      covariates = covars,
      outcome = "Y",
      outcome_type = "continuous",
      drop_missing_outcome = TRUE
    )
    
    print("E[Y | X] train")
    mod <- MLfunct(task = task_train, family = "gaussian")

    print("E[Y | X] predict")
    Y.hat[valid_idx] <- mod$predict(task = valid_task_continuous)

    # Cost nuisance: E[C | X]
    task_train <- make_sl3_Task(
      data = dat[train_idx, , drop = FALSE],
      covariates = covars,
      outcome = "C",
      outcome_type = "continuous",
      drop_missing_outcome = TRUE
    )
    
    print("E[C | X] train")
    mod <- MLfunct(task = task_train, family = "gaussian")
    print("E[C | X] predict")
    C.hat[valid_idx] <- mod$predict(task = valid_task_continuous)
    
    # Net outcome nuisance: E[Z | X]
    task_train <- make_sl3_Task(
      data = dat[train_idx, , drop = FALSE],
      covariates = covars,
      outcome = "Z",
      outcome_type = "continuous",
      drop_missing_outcome = TRUE
    )
    
    print("E[Z | X] train")
    mod <- MLfunct(task = task_train, family = "gaussian")
    print("E[Z | X] predict")
    Z.hat[valid_idx] <- mod$predict(task = valid_task_continuous)
    
    # Propensity score: use the design probability when it is known.
    if (is.null(known_propensity)) {
      task_train <- make_sl3_Task(
        data = dat[train_idx, , drop = FALSE], covariates = covars,
        outcome = "W", outcome_type = "binomial", drop_missing_outcome = TRUE
      )
      print("E[W | X] train")
      mod <- MLfunct(task = task_train, family = "binomial")
      print("E[W | X] predict")
      W.hat[valid_idx] <- mod$predict(task = valid_task_binomial)
    } else {
      W.hat[valid_idx] <- known_propensity
    }
    
    print(paste("Finished: k =", i))
  }
  
  train_results <- data.frame(
    Z     = dat$Z,
    Y.hat = Y.hat,
    C.hat = C.hat,
    Z.hat = Z.hat,
    W.hat = W.hat
  )
  
  # Optional nuisance predictions for test data -----
  
  test_results <- NULL
  
  if (!is.null(test_dat)) {
    
    n_test <- nrow(test_dat)
    
    Y.hat.test <- numeric(n_test)
    C.hat.test <- numeric(n_test)
    Z.hat.test <- numeric(n_test)
    W.hat.test <- numeric(n_test)
    
    test_task_continuous <- make_sl3_Task(
      data = test_dat,
      covariates = covars,
      outcome = "Y",
      outcome_type = "continuous"
    )
    
    test_task_binomial <- make_sl3_Task(
      data = test_dat,
      covariates = covars,
      outcome = "W",
      outcome_type = "binomial"
    )
    
    # Outcome nuisance: E[Y | X]
    task_train <- make_sl3_Task(
      data = dat,
      covariates = covars,
      outcome = "Y",
      outcome_type = "continuous",
      drop_missing_outcome = TRUE
    )
    
    mod <- MLfunct(task = task_train, family = "gaussian")
    Y.hat.test <- mod$predict(task = test_task_continuous)
    
    # Cost nuisance: E[C | X]
    task_train <- make_sl3_Task(
      data = dat,
      covariates = covars,
      outcome = "C",
      outcome_type = "continuous",
      drop_missing_outcome = TRUE
    )
    
    mod <- MLfunct(task = task_train, family = "gaussian")
    C.hat.test <- mod$predict(task = test_task_continuous)
    
    # Net outcome nuisance: E[Z | X]
    task_train <- make_sl3_Task(
      data = dat,
      covariates = covars,
      outcome = "Z",
      outcome_type = "continuous",
      drop_missing_outcome = TRUE
    )
    
    mod <- MLfunct(task = task_train, family = "gaussian")
    Z.hat.test <- mod$predict(task = test_task_continuous)
    
    # Propensity score: use the design probability when it is known.
    if (is.null(known_propensity)) {
      task_train <- make_sl3_Task(
        data = dat, covariates = covars, outcome = "W",
        outcome_type = "binomial", drop_missing_outcome = TRUE
      )
      mod <- MLfunct(task = task_train, family = "binomial")
      W.hat.test <- mod$predict(task = test_task_binomial)
    } else {
      W.hat.test[] <- known_propensity
    }
    
    test_results <- data.frame(
      Z     = test_dat$Z,
      Y.hat = Y.hat.test,
      C.hat = C.hat.test,
      Z.hat = Z.hat.test,
      W.hat = W.hat.test
    )
  }
  
  # Return nuisance predictions -----
  
  return(list(
    train = train_results,
    test  = test_results
  ))
}


# ---------------------------------------------------------------------------- #
# Evaluate nuisance estimation quality (simulation only)
# ---------------------------------------------------------------------------- #
# Description:
#   Computes RMSE of estimated nuisance functions against true nuisance
#   functions available in simulated data.
#
# Inputs:
#   dat  Data frame containing:
#        - estimated nuisances: Y.hat, C.hat, Z.hat, W.hat
#        - true nuisances: mu0_Y, mu0_C, mu0_Z, e0
#
# Outputs:
#   Data frame with RMSE for each nuisance component.
# -----------------------------------------------------------------------------

evaluate_nuisance <- function(dat){
  
  # Nuisance RMSE
  # Outcome nuisances
  RMSE_muY <- sqrt(mean((dat$Y.hat - dat$mu0_Y)^2))   
  RMSE_muC <- sqrt(mean((dat$C.hat - dat$mu0_C)^2))
  RMSE_muZ <- sqrt(mean((dat$Z.hat - dat$mu0_Z)^2))
  RMSE_muYC <- sqrt(mean(((dat$Y.hat - dat$C.hat) - dat$mu0_Z)^2))
  
  # Propensity
  RMSE_e   <- sqrt(mean((dat$W.hat - dat$e0)^2))
  
  rmse_nuis <- c(RMSE_muY, RMSE_muC, RMSE_muZ, RMSE_muYC, RMSE_e)
  
  names <- c("RMSE_muY", "RMSE_muC", "RMSE_muZ", "RMSE_muYC", "RMSE_e")
  
  return(data.frame(nuisance = names, 
                    rmse = rmse_nuis))
  
}

