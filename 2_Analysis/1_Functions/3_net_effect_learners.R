# ---------------------------------------------------------------------------- #
# Description:
#   Solves a least squares problem with linear inequality constraints using
#   ridge penalty is added to ensure that the quadratic form is positive definite.
#
# Arguments:
#   design_matrix   Matrix of regressors.
#   response        Response vector.
#   constrained     Logical vector indicating which coefficients are constrained
#                   to be non-negative.
#   lambda          Ridge penalty added to the quadratic form.
#
# Returns:
#   Numeric vector of estimated coefficients.
# ------------------------------------------------------------------------------

solve_nnls <- function(design_matrix, response, constrained, lambda = 1e-6) {
  Dmat <- crossprod(design_matrix)
  
  # Ridge regularization: ensure positive definiteness
  Dmat <- Dmat + lambda * diag(ncol(design_matrix))
  
  dvec <- crossprod(design_matrix, response)
  
  Amat <- matrix(0, nrow = ncol(design_matrix), ncol = sum(constrained))
  cons <- which(constrained)
  
  for (iter in seq_along(cons)) {
    Amat[cons[iter], iter] <- 1
  }
  
  bvec <- rep(0, sum(constrained))
  
  soln <- quadprog::solve.QP(Dmat, as.vector(dvec), Amat, bvec)
  
  return(soln$solution)
}


# for more restrictive optimization
solve_simplex <- function(design_matrix, response, lambda = 1e-4) {
  
  # Euclidean projection onto { w >= 0, sum(w) = 1 }  (Duchi et al. 2008)
  proj_simplex <- function(v) {
    u <- sort(v, decreasing = TRUE)
    cssv <- cumsum(u) - 1
    rho <- max(which(u - cssv / seq_along(u) > 0))
    pmax(v - cssv[rho] / rho, 0)
  }
  
  p <- ncol(design_matrix)
  
  # guard against non-finite inputs (NA/Inf in nuisances or candidate preds)
  ok <- is.finite(response) & is.finite(rowSums(design_matrix))
  if (!all(ok)) {
    warning(sprintf("solve_simplex: dropping %d non-finite rows", sum(!ok)))
    design_matrix <- design_matrix[ok, , drop = FALSE]
    response      <- response[ok]
  }
  
  Dmat <- crossprod(design_matrix)
  d0   <- mean(diag(Dmat))
  dvec <- crossprod(design_matrix, response)
  Amat <- cbind(rep(1, p), diag(p))     # col 1: sum(w)=1 (equality); rest: w_j >= 0
  bvec <- c(1, rep(0, p))
  
  # escalate the ridge until solve.QP is happy
  for (mult in c(1, 10, 100, 1e3, 1e4)) {
    Dr  <- Dmat + lambda * mult * d0 * diag(p)
    sol <- tryCatch(
      quadprog::solve.QP(Dr, as.vector(dvec), Amat, bvec, meq = 1)$solution,
      error = function(e) NULL
    )
    if (!is.null(sol)) return(sol)
  }
  
  # last resort: ridge LS projected onto the simplex
  w_ls <- solve(Dmat + max(lambda, 1e-2) * d0 * diag(p), dvec)
  proj_simplex(as.numeric(w_ls))
}




# ------------------------------------------------------------------------------
# Cross-fitted causal forest predictions
# ------------------------------------------------------------------------------
# Description:
#   Fits a causal forest fold by fold and returns out-of-fold predictions for the
#   training data. If test data is supplied, the function additionally fits a
#   causal forest on the full training sample and predicts on the test sample.
#
# Arguments:
#   X         Covariate matrix for the training data.
#   Y         Outcome vector for the training data.
#   W         Treatment indicator for the training data.
#   Y.hat     Nuisance predictions for E[Y | X] on the training data.
#   W.hat     Nuisance predictions for E[W | X] on the training data.
#   cvidx     Fold index vector for cross-fitting.
#   X.test    Optional covariate matrix for the test data.
#   Y.hat.test Optional nuisance predictions for E[Y | X] on the test data.
#   W.hat.test Optional nuisance predictions for E[W | X] on the test data.
#             Additional arguments passed to grf::causal_forest().
#
# Returns:
#   A list with:
#     - train: out-of-fold predictions for the training data
#     - test:  predictions for the test data, or NULL if X.test is not supplied
# ------------------------------------------------------------------------------

crossfit_causal_forest <- function(X,
                                   Y,
                                   W,
                                   Y.hat,
                                   W.hat,
                                   cvidx,
                                   X.test = NULL) {
  
  # Prepare objects -----

  n <- nrow(X)
  k <- length(unique(cvidx))
  
  train_pred <- numeric(n)
  
  # Cross-fitted predictions for training data -----
  
  for (i in seq_len(k)) {
    train_idx <- cvidx != i
    valid_idx <- cvidx == i
    
    cf_fit <- grf::causal_forest(
      X = X[train_idx, , drop = FALSE],
      Y = Y[train_idx],
      W = W[train_idx],
      Y.hat = Y.hat[train_idx],
      W.hat = W.hat[train_idx]
    )
    
    pred <- predict(
      cf_fit,
      newdata = X[valid_idx, , drop = FALSE],
      estimate.variance = FALSE
    )
    
    train_pred[valid_idx] <- pred$predictions
  }
  
  
  # Optional full-sample predictions for test data -----
  
  test_pred <- NULL
  
  if (!is.null(X.test)) {
    
    cf_fit_full <- grf::causal_forest(
      X = X,
      Y = Y,
      W = W,
      Y.hat = Y.hat,
      W.hat = W.hat
    )
    
    pred_test <- predict(
      cf_fit_full,
      newdata = X.test,
      estimate.variance = FALSE
    )
    
    test_pred <- pred_test$predictions
  }
  
  # Return predictions
  return(list(
    train = train_pred,
    test = test_pred
  ))
}


# ---------------------------------------------------------------------------- #
# Cross-fitted net-effect forest predictions
# ------------------------------------------------------------------------------
# Description:
#   Fits a net-effect forest fold by fold and returns out-of-fold predictions for
#   the training data. If test data is supplied, the function additionally fits
#   the forest on the full training sample and predicts on the test sample.
#
# Arguments:
#   X          Covariate matrix for the training data.
#   Y          Outcome vector for the training data.
#   C          Cost vector for the training data.
#   W          Treatment indicator for the training data.
#   Y.hat      Nuisance predictions for E[Y | X] on the training data.
#   C.hat      Nuisance predictions for E[C | X] on the training data.
#   W.hat      Nuisance predictions for E[W | X] on the training data.
#   cvidx      Fold index vector for cross-fitting.
#   X.test     Optional covariate matrix for the test data.
#
# Returns:
#   A list with:
#     - train: out-of-fold predictions for the training data
#     - test:  predictions for the test data, or NULL if X.test is not supplied
# ------------------------------------------------------------------------------

crossfit_nate_forest <- function(X,
                                 Y,
                                 C,
                                 W,
                                 Y.hat,
                                 C.hat,
                                 W.hat,
                                 cvidx,
                                 X.test = NULL) {
  
 
  # Prepare objects -----
  n <- nrow(X)
  k <- length(unique(cvidx))
  
  train_pred <- numeric(n)
  
  # Cross-fitted predictions for training data -----
  for (i in seq_len(k)) {
    train_idx <- cvidx != i
    valid_idx <- cvidx == i
    
    nate_fit <- nate_forest(
      X = X[train_idx, , drop = FALSE],
      Y = Y[train_idx],
      C = C[train_idx],
      W = W[train_idx],
      Y.hat = Y.hat[train_idx],
      C.hat = C.hat[train_idx],
      W.hat = W.hat[train_idx]
    )
    
    pred <- predict(
      nate_fit,
      newdata = X[valid_idx, , drop = FALSE],
      estimate.variance = FALSE
    )
    
    train_pred[valid_idx] <- pred$predictions
  }
  
  # Optional full-sample predictions for test data ------
  
  test_pred <- NULL
  
  if (!is.null(X.test)) {
    nate_fit_full <- nate_forest(
      X = X,
      Y = Y,
      C = C,
      W = W,
      Y.hat = Y.hat,
      C.hat = C.hat,
      W.hat = W.hat
    )
    
    pred_test <- predict(
      nate_fit_full,
      newdata = X.test,
      estimate.variance = FALSE
    )
    
    test_pred <- pred_test$predictions
  }
  
  # Return predictions
  return(list(
    train = train_pred,
    test = test_pred
  ))
}

# ------------------------------------------------------------------------------
# Fit continuous net-effect super learner
# ------------------------------------------------------------------------------
# Description:
#   Combines candidate learner predictions using constrained least squares.
#   For the training data, stacking is estimated fold by fold to obtain
#   out-of-fold predictions. If test predictions are supplied, final stacking
#   weights are estimated on the full training sample and applied to the test
#   predictions.
#
# Arguments:
#   Z.hat.train            Nuisance predictions for E[Z | X] on the training data.
#   W.train                Treatment indicator for the training data.
#   W.hat.train            Nuisance predictions for E[W | X] on the training data.
#   Z.train                Observed net outcome Z = Y - C on the training data.
#   transformed.train      Transformed learner predictions for the training data.
#   joint.train            Joint learner predictions for the training data.
#   separate.train         Separate learner predictions for the training data.
#   cvidx                  Fold index vector for cross-fitting.
#   transformed.test       Optional transformed learner predictions for the test data.
#   joint.test             Optional joint learner predictions for the test data.
#   separate.test          Optional separate learner predictions for the test data.
#   lambda                 Ridge penalty used in constrained least squares.
#
# Returns:
#   A list with:
#     - train: out-of-fold stacked predictions for the training data
#     - test:  stacked predictions for the test data, or NULL if no test
#              predictions are supplied
#     - weights: final stacking weights estimated on the full training sample
# ------------------------------------------------------------------------------

fit_stacked_learner <- function(Z.train,
                                Z.hat.train,
                                W.train,
                                W.hat.train,
                                transformed.train,
                                joint.train,
                                separate.train,
                                cvidx,
                                transformed.test = NULL,
                                joint.test = NULL,
                                separate.test = NULL,
                                lambda = 1e-6, 
                                solver = "nnls") {
  
  # Prepare objects
  n <- length(Z.train)
  k <- length(unique(cvidx))
  
  stack.train <- numeric(n)
  
  # Cross-fitted stacked predictions for training data -----
  for (i in seq_len(k)) {
    train_idx <- cvidx != i
    valid_idx <- cvidx == i
    
    response_residual <- Z.train[train_idx] - Z.hat.train[train_idx]
    treatment_residual <- W.train[train_idx] - W.hat.train[train_idx]
    
    design_matrix <- cbind(
      intercept = 1,
      treatment = treatment_residual,
      separate = treatment_residual * separate.train[train_idx],
      transformed = treatment_residual * transformed.train[train_idx],
      joint = treatment_residual * joint.train[train_idx]
    )
    
    if(solver == "nnls"){
      
      stack_weights <- solve_nnls(
        design_matrix = design_matrix,
        response = response_residual,
        constrained = c(FALSE, FALSE, TRUE, TRUE, TRUE),
        lambda = lambda
      )

      stack.train[valid_idx] <-
        stack_weights[2] +
        stack_weights[3] * separate.train[valid_idx] +
        stack_weights[4] * transformed.train[valid_idx] +
        stack_weights[5] * joint.train[valid_idx]
      
    } else if(solver == "simplex"){
      
      stack_weights <- solve_simplex(
        design_matrix = design_matrix,
        response = response_residual,
        lambda = lambda
      )
      
      stack.train[valid_idx] <-
        stack_weights[1] * separate.train[valid_idx] +
        stack_weights[2] * transformed.train[valid_idx] +
        stack_weights[3] * joint.train[valid_idx]
      
    } else {
      stop("Choose 'solver' approriately (nnls, simplex).")
    }
    
    
  }
  
  # Final stacking weights on the full training sample ------
  
  response_residual <- Z.train - Z.hat.train
  treatment_residual <- W.train - W.hat.train
  
  design_matrix_full <- cbind(
    intercept = 1,
    treatment = treatment_residual,
    separate = treatment_residual * separate.train,
    transformed = treatment_residual * transformed.train,
    joint = treatment_residual * joint.train
  )
  
  final_weights <- solve_nnls(
    design_matrix = design_matrix_full,
    response = response_residual,
    constrained = c(FALSE, FALSE, TRUE, TRUE, TRUE),
    lambda = lambda
  )
  
  # Optional stacked predictions for test data ------
  
  stack.test <- NULL
  
  if (!is.null(transformed.test) &&
      !is.null(joint.test) &&
      !is.null(separate.test)) {
    
    # stack.test <-
    #   final_weights[2] +
    #   final_weights[3] * separate.test +
    #   final_weights[4] * transformed.test +
    #   final_weights[5] * joint.test
    
    stack.test <-
      final_weights[1] * separate.test +
      final_weights[2] * transformed.test +
      final_weights[3] * joint.test
  }
  
  # Return stacked predictions ------
  return(list(
    train = stack.train,
    test = stack.test,
    weights = final_weights
  ))
}


# ------------------------------------------------------------------------------
# Fit candidate net-effect learners
# ------------------------------------------------------------------------------
# Description:
#   Fits the transformed, joint, separate, and stacked net-effect learners.
#   Returns cross-fitted predictions for the training data and optional
#   predictions for test data.
#
# Arguments:
#   dat         Training data containing covariates, treatment, outcome, and cost.
#   nuisance    List returned by estimate_nuisance().
#   cvidx       Fold index vector for cross-fitting.
#   test_dat    Optional test data containing the same covariates as dat.
#
# Returns:
#   A list with:
#     - train: data frame of learner predictions for the training data
#     - test:  data frame of learner predictions for the test data, or NULL
#     - weights: final stacking weights estimated on the full training sample
# ------------------------------------------------------------------------------

fit_candidate_learners <- function(dat, nuisance, cvidx, test_dat = NULL, stack.solver="nnls") {
  
  # Prepare training and optional test data
  dat <- dat %>%
    dplyr::mutate(Z = Y - C)
  
  if (!is.null(test_dat)) {
    test_dat <- test_dat %>%
      dplyr::mutate(Z = Y - C)
  }
  
  covars <- dat %>%
    dplyr::select(starts_with("X")) %>%
    colnames()
  
  X <- as.matrix(dat[, covars, drop = FALSE])
  X.test <- NULL
  
  if (!is.null(test_dat)) {
    X.test <- as.matrix(test_dat[, covars, drop = FALSE])
  }
  
  nuisance_train <- nuisance$train
  nuisance_test <- nuisance$test
  
  # 1. Transformed learner -------
  transformed_fit <- crossfit_causal_forest(
    X = X,
    Y = dat$Z,
    W = dat$W,
    Y.hat = nuisance_train$Z.hat,
    W.hat = nuisance_train$W.hat,
    cvidx = cvidx,
    X.test = X.test
  )
  
  # 2. Joint learner --------
  joint_fit <- crossfit_nate_forest(
    X = X,
    Y = dat$Y,
    C = dat$C,
    W = dat$W,
    Y.hat = nuisance_train$Y.hat,
    C.hat = nuisance_train$C.hat,
    W.hat = nuisance_train$W.hat,
    cvidx = cvidx,
    X.test = X.test
  )
  
  # 3. Separate learner -----------
  outcome_fit <- crossfit_causal_forest(
    X = X,
    Y = dat$Y,
    W = dat$W,
    Y.hat = nuisance_train$Y.hat,
    W.hat = nuisance_train$W.hat,
    cvidx = cvidx,
    X.test = X.test
  )
  
  cost_fit <- crossfit_causal_forest(
    X = X,
    Y = dat$C,
    W = dat$W,
    Y.hat = nuisance_train$C.hat,
    W.hat = nuisance_train$W.hat,
    cvidx = cvidx,
    X.test = X.test
  )
  
  separate_train <- outcome_fit$train - cost_fit$train
  separate_test <- NULL
  
  if (!is.null(X.test)) {
    separate_test <- outcome_fit$test - cost_fit$test
  }
  
  # 4. Stacked learner-----------
  stack_fit <- fit_stacked_learner(
    Z.train = dat$Z,
    Z.hat.train = nuisance_train$Z.hat,
    W.train = dat$W,
    W.hat.train = nuisance_train$W.hat,
    transformed.train = transformed_fit$train,
    joint.train = joint_fit$train,
    separate.train = separate_train,
    cvidx = cvidx,
    transformed.test = transformed_fit$test,
    joint.test = joint_fit$test,
    separate.test = separate_test, 
    solver=stack.solver
  )
  
  # Collect predictions -------------
  train_results <- data.frame(
    transformed.hat = transformed_fit$train,
    joint.hat = joint_fit$train,
    separate.hat = separate_train,
    stack.hat = stack_fit$train
  )
  
  test_results <- NULL
  
  if (!is.null(X.test)) {
    test_results <- data.frame(
      transformed.hat = transformed_fit$test,
      joint.hat = joint_fit$test,
      separate.hat = separate_test,
      stack.hat = stack_fit$test
    )
  }
  
  # Return learner predictions
  return(list(
    train = train_results,
    test = test_results,
    weights = stack_fit$weights
  ))
}

