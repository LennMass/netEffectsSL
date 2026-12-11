# Functions for building SuperLearner models based on ml3 learners


# ---------------------------------------------------------------------------- #
# MLfunc: function for training the Superlearner model
#
# Function that trains a superlearner ensemble based on several base-learners
# ---------------------------------------------------------------------------- #
# input arguments
#  - "task": object that defines data with outcome variable and covariates
#  - "family": distribution of outcome variable either "gaussian" or "binomial"
#
# returns
#  - trained sl object
# ---------------------------------------------------------------------------- #
  
MLfunct <- function(task, family = "binomial") {
  
  learners <- list(
    Lrnr_mean$new(),
    Lrnr_glmnet$new(
      alpha = 1,
      family = family,
      nfolds = 3,
      nlambda = 30
    ),
    Lrnr_ranger$new(
      num.trees = 100
    )
  )
  
  sl <- Lrnr_sl$new(
    learners = learners
  )
  
  sl_mod <- sl$train(task)
  return(sl_mod)
}




