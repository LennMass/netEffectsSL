#' Simulate data for four comparison scenarios
#'
#' @param scenario Integer 1, 2, 3, 5. #
#' Overview of similarities:
#' effects:   Scenarios 1 with non-linear, complex taus, linear, simple psi
#' nuisances: Scenarios 2, 3, 5 same -> divergent
#' errors:    Scenarios 1, 2, 5 same independent errors for Y and C -> N(0, 0.5)
#' #' Overview of scenarios:
#'   1 = effects: non-linear tau_Y, tau_C nearly cancel to a simple, linear psi
#'       nuisances: mu_Z is simple (aligned nuisance); mu_Y, mu_C non-linear
#'       errors: independent, N(0, 0.5)
#'   2 = effects: tau_Y, tau_C orthogonal; each simple, psi harder; needs p_tau = 2. 
#'       nuisances: mu_Z is complex (divergent nuisance); mu_Y, mu_C non-linear
#'       errors: independent, N(0, 0.5)
#'   3 = effects: Linear tau_Y, tau_C, and psi 
#'       nuisances: mu_Z is complex (divergent nuisance)
#'       errors: correlated (rho=0.8), N(0, 0.5)
#'   5 = effects: non-linear tau_Y, tau_C, constant psi(x) 
#'       nuisances: mu_Z is complex (divergent nuisance).
#'       errors: independent, N(0, 0.5)
#' @param n Sample size (default 500 for all scenarios).
#' @param p_tau Integer 1 or 2. Number of covariates entering tau_Y, tau_C.
#'   Default: 1 for scenarios 1, 3, 4, 5, 6; forced to 2 for scenario 2.
#' @param p_nuisance Integer 1 to 4. Number of covariates entering mu_Y, mu_C.
#'   Default: 1. Must be >= 2 for scenario 4,7 (orthogonal nuisance).
#' @param p_irr Number of irrelevant noise covariates to append (default 0).
#' @param confounding Numeric in [0, 1]. 0 (default) = RCT; 1 = full
#'   observational confounding; values in between interpolate.
#' @param rho Numeric in [0, 1) (scenarios 3 and 6 only). Correlation between
#'   eps_Y and eps_C. Default: 0.8 for scenario 3, 0.7 for scenario 6.
#' @param sd_Y Numeric > 0. Noise standard deviation for Y.
#'   Default: 0.5 for scenarios 1 to 5; 0.25 for scenario 6.
#' @param sd_C Numeric > 0. Noise standard deviation for C.
#'   Default: 0.5 for scenarios 1 to 5; 1.0 for scenario 6.
#' @param seed Optional RNG seed.
#' @return A list with:
#'   \item{data}{data.frame: covariate columns, W, Y, C}
#'   \item{truth}{data.frame: covariates, e, mu_Y, mu_C, tau_Y, tau_C, psi}
#'   \item{scenario, n, p_tau, p_nuisance, p_irr, confounding, shift}
#'   \item{rho, sd_Y, sd_C}{noise parameters}
#'   \item{x_cols}{ALL covariate names (signal + noise)}
#'   \item{x_signal}{signal covariate names only}
simulate_data <- function(scenario,
													n          = 500L,
													p_tau      = NULL,
													p_nuisance = 1L,
													p_irr      = 0L,
													confounding = 0,
													rho        = NULL,
													sd_Y       = NULL,
													sd_C       = NULL,
													seed       = NULL) {
	
	# ------------------------------------------------------------------
	# Input validation
	# ------------------------------------------------------------------
	stopifnot(scenario %in% c(1, 2, 3, 5))
	p_nuisance <- as.integer(p_nuisance)
	p_irr      <- as.integer(p_irr)
	stopifnot(p_nuisance %in% 1:4, p_irr >= 0)
	stopifnot(is.numeric(confounding), length(confounding) == 1L,
						confounding >= 0, confounding <= 1)
	
	# --- scenario-specific p_tau defaults and constraints ---
	if (is.null(p_tau)) {
		p_tau <- if (scenario == 2) 2L else 1L
	}
	p_tau <- as.integer(p_tau)
	stopifnot(p_tau %in% 1:2)
	if (scenario == 2 && p_tau < 2) {
		stop("Scenario 2 requires p_tau = 2 (orthogonal effect subspaces).")
	}
	if (scenario == 4 && p_nuisance < 2) {
		stop("Scenario 4 requires p_nuisance >= 2 (orthogonal nuisance split).")
	}
	
	# --- noise defaults ---
	correlated_scenarios <- c(3, 6)
	if (is.null(rho))  rho  <- if (scenario == 3) 0.8 else if (scenario == 6) 0.7 else 0
	if (is.null(sd_Y)) sd_Y <- if (scenario == 6) 0.25 else 0.5
	if (is.null(sd_C)) sd_C <- if (scenario == 6) 1.0  else 0.5
	stopifnot(is.numeric(sd_Y), length(sd_Y) == 1L, sd_Y > 0)
	stopifnot(is.numeric(sd_C), length(sd_C) == 1L, sd_C > 0)
	if (scenario %in% correlated_scenarios) {
		stopifnot(is.numeric(rho), length(rho) == 1L, rho >= 0, rho < 1)
	} else {
		rho <- 0
	}
	
	if (!is.null(seed)) set.seed(seed)
	
	# ------------------------------------------------------------------
	# Shared helpers
	# ------------------------------------------------------------------
	blend_propensity <- function(e_obs) {
		0.5 + confounding * (e_obs - 0.5)
	}
	
	compute_shift <- function(mu_Y_g, mu_C_g, tau_Y_g, tau_C_g,
														sd_max, buffer_sds = 3) {
		worst <- min(c(mu_Y_g, mu_Y_g + tau_Y_g,
									 mu_C_g, mu_C_g + tau_C_g))
		max(0, -worst + buffer_sds * sd_max)
	}
	
	make_grid <- function(p) {
		if (p == 1) {
			matrix(seq(0, 1, length.out = 10001), ncol = 1)
		} else if (p == 2) {
			xg <- seq(0, 1, length.out = 201)
			as.matrix(expand.grid(x1 = xg, x2 = xg))
		} else {
			rng_state <- get(".Random.seed", envir = globalenv())
			on.exit(assign(".Random.seed", rng_state, envir = globalenv()))
			set.seed(12345L)
			matrix(runif(50000 * p), ncol = p)
		}
	}
	
	# ==================================================================
	# NUISANCE BASIS BANKS
	#
	# ALIGNED (Scenario 1 only): mu_Y and mu_C share the SAME nonlinear
	#   basis per covariate. mu_Y adds a linear term.
	#   => mu_Z = mu_Y - mu_C is just linear in each covariate.
	#   This keeps Strategy I's first stage easy (key to Scenario 1).
	#
	# DIVERGENT (Scenarios 2, 3, 5, 6): mu_Y and mu_C use DIFFERENT
	#   nonlinear basis functions per covariate.
	#   => mu_Z = mu_Y - mu_C is a complex nonlinear function.
	#   For Scenario 2 this is the fair baseline: the only advantage
	#   of Strategy III should come from orthogonal tau subspaces,
	#   not from an easy mu_Z helping Strategy I compete.
	#
	# ORTHOGONAL (Scenario 4): mu_Y and mu_C depend on DISJOINT subsets
	#   of covariates via divergent bases.
	#   => mu_Z spans all nuisance covariates.
	# ==================================================================
	
	basis_shared <- list(
		function(x) sin(2 * pi * x),
		function(x) x^2 - 0.5 * x,
		function(x) cos(pi * x),
		function(x) x^3 - x
	)
	coef_shared <- c(3, 2, 1.5, 1)
	coef_linear <- c(1.5, -1, 0.8, -0.5)
	
	eval_mu_aligned <- function(Xmat) {
		nr <- nrow(Xmat)
		my <- numeric(nr)
		mc <- numeric(nr)
		for (k in seq_len(p_nuisance)) {
			shared_k <- coef_shared[k] * basis_shared[[k]](Xmat[, k])
			mc <- mc + shared_k
			my <- my + shared_k + coef_linear[k] * Xmat[, k]
		}
		list(mu_Y = my, mu_C = mc)
	}
	
	basis_Y_div <- list(
		function(x) 5 * sin(2 * pi * x),
		function(x) 2 * x^2 - x,
		function(x) 3 * cos(pi * x),
		function(x) x^3 - 0.5 * x
	)
	basis_C_div <- list(
		function(x) 3 * x^3 - 2 * x,
		function(x) cos(2 * pi * x),
		function(x) sin(pi * x),
		function(x) 2 * x^2 + x - 1
	)
	
	eval_mu_divergent <- function(Xmat) {
		nr <- nrow(Xmat)
		my <- numeric(nr)
		mc <- numeric(nr)
		for (k in seq_len(p_nuisance)) {
			my <- my + basis_Y_div[[k]](Xmat[, k])
			mc <- mc + basis_C_div[[k]](Xmat[, k])
		}
		list(mu_Y = my, mu_C = mc)
	}
	
	eval_mu_orthogonal <- function(Xmat) {
		idx_Y <- seq(1, p_nuisance, by = 2)
		idx_C <- seq(2, p_nuisance, by = 2)
		nr    <- nrow(Xmat)
		my    <- numeric(nr)
		mc    <- numeric(nr)
		for (k in seq_along(idx_Y)) {
			my <- my + basis_Y_div[[k]](Xmat[, idx_Y[k]])
		}
		for (k in seq_along(idx_C)) {
			mc <- mc + basis_C_div[[k]](Xmat[, idx_C[k]])
		}
		list(mu_Y = my, mu_C = mc)
	}
	
	eval_mu <- switch(as.character(scenario),
										"1" = eval_mu_aligned,
										"2" = eval_mu_divergent,
										"3" = eval_mu_divergent,
										"4" = eval_mu_orthogonal,
										"5" = eval_mu_divergent,
										"6" = eval_mu_divergent,
										"7" = eval_mu_divergent
	)
	
	# ==================================================================
	# Generate covariates and propensity
	# ==================================================================
	p_signal <- max(p_tau, p_nuisance)
	x_signal <- paste0("X", seq_len(p_signal))
	X <- matrix(runif(n * p_signal), nrow = n, ncol = p_signal)
	colnames(X) <- x_signal
	
	e_lin <- rowMeans(X[, seq_len(min(p_nuisance, 2)), drop = FALSE])
	e_obs <- plogis(2 * (e_lin - 0.5))
	e     <- blend_propensity(e_obs)
	
	# ==================================================================
	# Scenario-specific treatment effects
	# ==================================================================
	
	# ----------------------------------------------------------------
	# Scenario 1
	#   Complex tau_Y, tau_C that nearly cancel to simple psi.
	#   Aligned nuisance => mu_Z is linear.
	# ----------------------------------------------------------------
	if (scenario == 1) {
		if (p_tau == 1) {
			tau_Y <- 3 * sin(6 * X[, 1]) + 2 * X[, 1]^2
			tau_C <- 3 * sin(6 * X[, 1]) + 2 * X[, 1]^2 - X[, 1] + 0.3
		} else {
			tau_Y <- 3 * sin(6 * X[, 1]) + 2 * X[, 1]^2 +
				2 * cos(4 * X[, 2]) + X[, 2]^2
			tau_C <- 3 * sin(6 * X[, 1]) + 2 * X[, 1]^2 +
				2 * cos(4 * X[, 2]) + X[, 2]^2 -
				0.5 * (X[, 1] + X[, 2]) + 0.3
		}
		psi <- tau_Y - tau_C
	}
	
	# ----------------------------------------------------------------
	# Scenario 2
	#   tau_Y on X1, tau_C on X2 (orthogonal subspaces). p_tau = 2.
	#   Divergent nuisance => mu_Z is complex (penalizes I, neutral
	#   for III). The sole mechanism driving III's advantage is the
	#   orthogonal decomposition of treatment effects.
	# ----------------------------------------------------------------
	if (scenario == 2) {
		tau_Y <- 1.5 + 2 * as.numeric(X[, 1] > 0.5)
		tau_C <- 3 * as.numeric(X[, 2] > 0.5)
		psi   <- tau_Y - tau_C
	}
	
	# ----------------------------------------------------------------
	# Scenario 3
	#   Tau_Y, Tau_C, psi have roughly same linear form
	#   Divergent nuisance => mu_Z complex (hurts I).
	#   Correlated (eps_Y, eps_C) => joint residual lower variance (hurts III).
	# ----------------------------------------------------------------
	if (scenario == 3) {
		if (p_tau == 1) {
			tau_Y <- 1 + 2 * X[, 1]
			tau_C <- 1.3 + X[, 1]
		} else {
			tau_Y <- 1 + X[, 1] + X[, 2]
			tau_C <- 1.3 + 0.5 * X[, 1] + 0.5 * X[, 2]
		}
		psi <- tau_Y - tau_C
	}
	
	
	# ----------------------------------------------------------------
	# Scenario 5  
	#   homogeneous net effect
	#   psi = constant; tau_Y, tau_C complex. Divergent nuisance.
	#   NOTE: psi > 0 for all units.
	# ----------------------------------------------------------------
	if (scenario == 5) {
		psi_const <- 0.3
		if (p_tau == 1) {
			tau_Y <- 3 * sin(6 * X[, 1]) + 2 * X[, 1]^2
		} else {
			tau_Y <- 2 * sin(4 * X[, 1]) +
				1.5 * cos(3 * X[, 2]) +
				X[, 1] * X[, 2]
		}
		tau_C <- tau_Y - psi_const
		psi   <- rep(psi_const, n)
	}
	
	# ==================================================================
	# Nuisance evaluation on observed data
	# ==================================================================
	mu_vals <- eval_mu(X)
	
	# ==================================================================
	# Shift for non-negativity
	# Same constant to both mu_Y and mu_C => mu_Z unchanged.
	# Buffer uses max(sd_Y, sd_C) for worst-case noise absorption.
	# ==================================================================
	eval_tau_grid <- function(Xg) {
		nr <- nrow(Xg)
		if (scenario == 1 || scenario == 6) {
			if (p_tau == 1) {
				ty <- 3 * sin(6 * Xg[, 1]) + 2 * Xg[, 1]^2
				tc <- ty - Xg[, 1] + 0.3
			} else {
				ty <- 3 * sin(6 * Xg[, 1]) + 2 * Xg[, 1]^2 +
					2 * cos(4 * Xg[, 2]) + Xg[, 2]^2
				tc <- ty - 0.5 * (Xg[, 1] + Xg[, 2]) + 0.3
			}
		} else if (scenario == 2) {
			ty <- 1.5 + 2 * as.numeric(Xg[, 1] > 0.5)
			tc <- 3 * as.numeric(Xg[, 2] > 0.5)
		} else if (scenario %in% c(3, 4)) {
			if (p_tau == 1) {
				ty <- 1 + 2 * Xg[, 1]
				tc <- 1.3 + Xg[, 1]
			} else {
				ty <- 1 + Xg[, 1] + Xg[, 2]
				tc <- 1.3 + 0.5 * Xg[, 1] + 0.5 * Xg[, 2]
			}
		} else {
			if (p_tau == 1) {
				ty <- 3 * sin(6 * Xg[, 1]) + 2 * Xg[, 1]^2
			} else {
				ty <- 2 * sin(4 * Xg[, 1]) +
					1.5 * cos(3 * Xg[, 2]) +
					Xg[, 1] * Xg[, 2]
			}
			tc <- ty - 0.3
		}
		list(tau_Y = ty, tau_C = tc)
	}
	
	sd_max <- max(sd_Y, sd_C)
	Xg     <- make_grid(p_signal)
	mu_g   <- eval_mu(Xg)
	tau_g  <- eval_tau_grid(Xg)
	shift  <- compute_shift(mu_g$mu_Y, mu_g$mu_C,
													tau_g$tau_Y, tau_g$tau_C, sd_max)
	
	mu_Y <- mu_vals$mu_Y + shift
	mu_C <- mu_vals$mu_C + shift
	
	# ==================================================================
	# Generate noise and outcomes
	# ==================================================================
	if (scenario %in% correlated_scenarios) {
		# Bivariate normal with possibly asymmetric marginal sds
		#   eps_Y = sd_Y * u
		#   eps_C = sd_C * (rho * u + sqrt(1 - rho^2) * v)
		# => Cor(eps_Y, eps_C) = rho, Var(eps_Y) = sd_Y^2, Var(eps_C) = sd_C^2
		u     <- rnorm(n)
		v     <- rnorm(n)
		eps_Y <- sd_Y * u
		eps_C <- sd_C * (rho * u + sqrt(1 - rho^2) * v)
	} else {
		eps_Y <- rnorm(n, sd = sd_Y)
		eps_C <- rnorm(n, sd = sd_C)
	}
	
	W <- rbinom(n, 1, e)
	Y <- mu_Y + W * tau_Y + eps_Y
	C <- mu_C + W * tau_C + eps_C
	Z <- Y - C
	
	# ==================================================================
	# Append irrelevant covariates
	# ==================================================================
	data  <- as.data.frame(X)
	truth <- cbind(as.data.frame(X),
								 data.frame(e = e, mu_Y = mu_Y, mu_C = mu_C,
								 					 tau_Y = tau_Y, tau_C = tau_C, psi = psi))
	
	noise_names <- character(0)
	if (p_irr > 0) {
		noise_idx   <- seq(p_signal + 1, p_signal + p_irr)
		noise_names <- paste0("X", noise_idx)
		noise_mat   <- matrix(runif(n * p_irr), nrow = n, ncol = p_irr)
		colnames(noise_mat) <- noise_names
		data  <- cbind(data,  as.data.frame(noise_mat))
		truth <- cbind(truth, as.data.frame(noise_mat))
	}
	
	x_cols  <- c(x_signal, noise_names)
	data$W  <- W
	data$Y  <- Y
	data$C  <- C
	#data$Z  <- Z
	
	list(
		data        = data,
		truth       = truth,
		scenario    = scenario,
		n           = n,
		p_tau       = p_tau,
		p_nuisance  = p_nuisance,
		p_irr       = p_irr,
		confounding = confounding,
		shift       = shift,
		rho         = rho,
		sd_Y        = sd_Y,
		sd_C        = sd_C,
		x_cols      = x_cols,
		x_signal    = x_signal
	)
}


