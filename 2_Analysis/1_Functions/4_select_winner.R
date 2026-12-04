# ------------------------------------------------------------------------------
# Purpose: Compute performance metrics for candidate net-effect learners.
# Inputs:  Observed data, nuisance predictions, learner predictions, and
#          optionally true treatment effects and true nuisance functions.
# Outputs: Data frame with performance metrics for all candidate learners.
# Used in: Learner selection and simulation evaluation.
# ------------------------------------------------------------------------------

# ------------------------------------------------------------------------------
# Compute root mean squared error
# ------------------------------------------------------------------------------

compute_rmse <- function(estimate, truth) {
  sqrt(mean((estimate - truth)^2))
}

# ------------------------------------------------------------------------------
# Compute empirical risk
# ------------------------------------------------------------------------------

compute_empirical_risk <- function(Z, z_hat, W, e_hat, theta_hat) {
  mean(((Z - z_hat) - (W - e_hat) * theta_hat)^2)
}

# ------------------------------------------------------------------------------
# Compute learner performance metrics
# ------------------------------------------------------------------------------
# Description:
#   Computes empirical risk and simulation-based accuracy metrics for all
#   candidate learners. If true treatment effects and true nuisance functions are
#   available, oracle metrics are reported as well.
#
# Arguments:
#   dat  Data frame containing:
#        - observed variables: Y, C, W
#        - nuisance predictions: Y.hat, C.hat, Z.hat, W.hat
#        - learner predictions: transformed.hat, joint.hat, separate.hat, stack.hat
#        - optional truth for simulations: theta, mu0_Y, mu0_C, mu0_Z, e0
#
# Returns:
#   Data frame with one row per learner and one column per metric.
# ------------------------------------------------------------------------------

compute_metrics <- function(dat) {
  
  Z <- dat$Y - dat$C
  
  candidate_names <- c("transformed", "joint", "separate", "stack")
  
  # --------------------------------------------------------------------------
  # Common empirical risk
  # --------------------------------------------------------------------------
  
  common_empr <- c(
    compute_empirical_risk(Z, dat$Z.hat, dat$W, dat$W.hat, dat$transformed.hat),
    compute_empirical_risk(Z, dat$Z.hat, dat$W, dat$W.hat, dat$joint.hat),
    compute_empirical_risk(Z, dat$Z.hat, dat$W, dat$W.hat, dat$separate.hat),
    compute_empirical_risk(Z, dat$Z.hat, dat$W, dat$W.hat, dat$stack.hat)
  )
  
  results <- data.frame(
    candidate = candidate_names,
    common_empr = common_empr
  )
  
  # --------------------------------------------------------------------------
  # Oracle metrics using true treatment effect, if available
  # --------------------------------------------------------------------------
  
  if ("theta" %in% names(dat)) {
    
    mae <- c(
      mean(abs(dat$transformed.hat - dat$theta)),
      mean(abs(dat$joint.hat - dat$theta)),
      mean(abs(dat$separate.hat - dat$theta)),
      mean(abs(dat$stack.hat - dat$theta))
    )
    
    rmse_values <- c(
      compute_rmse(dat$transformed.hat, dat$theta),
      compute_rmse(dat$joint.hat, dat$theta),
      compute_rmse(dat$separate.hat, dat$theta),
      compute_rmse(dat$stack.hat, dat$theta)
    )
    
    results$mae <- mae
    results$rmse <- rmse_values
    
    # Oracle empirical risk with true theta but estimated nuisance
    oracle_psi_empr <- c(
      compute_empirical_risk(Z, dat$Z.hat, dat$W, dat$W.hat, dat$transformed.hat) -
        compute_empirical_risk(Z, dat$Z.hat, dat$W, dat$W.hat, dat$theta),
      
      compute_empirical_risk(Z, dat$Y.hat - dat$C.hat, dat$W, dat$W.hat, dat$joint.hat) -
        compute_empirical_risk(Z, dat$Y.hat - dat$C.hat, dat$W, dat$W.hat, dat$theta),
      
      compute_empirical_risk(Z, dat$Y.hat - dat$C.hat, dat$W, dat$W.hat, dat$separate.hat) -
        compute_empirical_risk(Z, dat$Y.hat - dat$C.hat, dat$W, dat$W.hat, dat$theta),
      
      compute_empirical_risk(Z, dat$Z.hat, dat$W, dat$W.hat, dat$stack.hat) -
        compute_empirical_risk(Z, dat$Z.hat, dat$W, dat$W.hat, dat$theta)
    )
    
    results$oracle_psi_empr <- oracle_psi_empr
  }
  
  # --------------------------------------------------------------------------
  # Full oracle empirical risk, if true nuisance functions are available
  # --------------------------------------------------------------------------
  
  if (all(c("theta", "mu0_Y", "mu0_C", "mu0_Z", "e0") %in% names(dat))) {
    
    oracle_full_empr <- c(
      compute_empirical_risk(Z, dat$Z.hat, dat$W, dat$W.hat, dat$transformed.hat) -
        compute_empirical_risk(Z, dat$mu0_Z, dat$W, dat$e0, dat$theta),
      
      compute_empirical_risk(Z, dat$Y.hat - dat$C.hat, dat$W, dat$W.hat, dat$joint.hat) -
        compute_empirical_risk(Z, dat$mu0_Y - dat$mu0_C, dat$W, dat$e0, dat$theta),
      
      compute_empirical_risk(Z, dat$Y.hat - dat$C.hat, dat$W, dat$W.hat, dat$separate.hat) -
        compute_empirical_risk(Z, dat$mu0_Y - dat$mu0_C, dat$W, dat$e0, dat$theta),
      
      compute_empirical_risk(Z, dat$Z.hat, dat$W, dat$W.hat, dat$stack.hat) -
        compute_empirical_risk(Z, dat$mu0_Z, dat$W, dat$e0, dat$theta)
    )
    
    results$oracle_full_empr <- oracle_full_empr
  }
  
  return(results)
}


# ------------------------------------------------------------------------------
# Select winning learner
# ------------------------------------------------------------------------------
# Description:
#   Selects the best-performing learner according to a chosen metric.
#
# Arguments:
#   metrics     Data frame returned by compute_metrics().
#   criterion   Character string indicating the metric used for selection.
#               Defaults to "common_empr".
#   decreasing  Logical indicating whether larger values are better.
#               Defaults to FALSE because lower risk is preferred.
#
# Returns:
#   One-row data frame containing the winning learner and its metric value.
# ------------------------------------------------------------------------------

select_winner <- function(metrics,
                          criterion = "common_empr",
                          decreasing = FALSE) {
  
  if (!criterion %in% names(metrics)) {
    stop(sprintf("Selection criterion '%s' not found in metrics.", criterion))
  }
  
  metric_values <- metrics[[criterion]]
  
  if (all(is.na(metric_values))) {
    stop(sprintf("All values for selection criterion '%s' are NA.", criterion))
  }
  
  winner_idx <- if (decreasing) {
    which.max(metric_values)
  } else {
    which.min(metric_values)
  }
  
  winner <- data.frame(
    candidate = metrics$candidate[winner_idx],
    criterion = criterion,
    metric_value = metric_values[winner_idx]
  )
  
  return(winner)
}

# ------------------------------------------------------------------------------
# Extract predictions for winning learner
# ------------------------------------------------------------------------------
# Description:
#   Extracts the prediction vector corresponding to the selected learner.
#
# Arguments:
#   learner_predictions  Data frame of learner predictions.
#   winner_name          Name of the winning learner.
#
# Returns:
#   Numeric vector of predictions for the winning learner.
# ------------------------------------------------------------------------------

extract_winner_prediction <- function(learner_predictions, winner) {
  
  column_map <- c(
    transformed = "transformed.hat",
    joint = "joint.hat",
    separate = "separate.hat",
    stack = "stack.hat"
  )
  
  prediction_column <- column_map[[winner]]
  
  return(learner_predictions[[prediction_column]])
}

