# ============================================================================ #
# 7. RAND HIE  net health-vs-cost effect (CNATE).  NULL-CONTROL application.
#    Mirrors the pledge evaluation; Y is priced into dollars via omega so the
#    framework's net  Y - C  is a net monetary benefit ($1991/yr).
#    Run prepare_RAND_data.R first (writes rand_cnate.rds into app_dir).
# ============================================================================ #
rm(list = objects()); gc()
source(here::here("0_config.R"))
suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(tidyr)
  library(grf); library(GGally); library(sl3); library(latex2exp); library(xtable)
})
source(file.path(fun_dir, "2_nuisance_learners.R"))
source(file.path(fun_dir, "3_net_effect_learners.R"))
source(file.path(fun_dir, "4_select_winner.R"))
source(file.path(fun_dir, "utils", "MLfunc.R"))
set.seed(12345)

# --------------------------------- config ----------------------------------- #
app_dir  <- file.path(data_mgmt_dir, "4_RAND")
fig_dir  <- file.path(here::here("3_Figures/5_RAND"))
tab_dir  <- file.path(here::here("4_Tables/5_RAND"))
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

OMEGA         <- 500      # HEADLINE price ($/GHI pt = $50k/QALY). Sensitivity = CEAC grid.
#  NB: do not tune omega to find signal; report the grid.
WINSOR_C      <- 0.99     # cost-tail cap (headline). 0.90 is a robustness row, not headline.
CLUSTER_FOLDS <- TRUE     # whole families to one fold (cluster-robust cross-fitting)
ATTRITION_WT  <- FALSE    # IPW-for-attrition in the evaluation forests (robustness)
OMEGA_GRID    <- seq(0, 1500, by = 25)   # $0 to $150k/QALY: the defensible price range
k             <- 5
SEED          <- 12345
# ---------------------------------------------------------------------------- #

# --------------------------------- helpers ---------------------------------- #
save_fig <- function(p, name, w = 6, h = 4)
  ggsave(file.path(fig_dir, paste0(name, ".pdf")), p, width = w, height = h)

cluster_se_mean <- function(x, cl) {                 # cluster-robust SE of a mean
  g <- tapply(x - mean(x), cl, sum); sqrt(sum(g^2)) / length(x)
}
coeftab <- function(m, side) data.frame(             # tidy a coeftest/BLP matrix
  side = side, term = rownames(m),
  estimate = m[, 1], std.err = m[, 2], t = m[, 3], p = m[, 4])

make_prediction_histogram <- function(dat, col = "winner_hat") {
  ggplot(dat, aes(.data[[col]], colour = factor(W), fill = factor(W))) +
    geom_histogram(position = "identity", alpha = 0.35, bins = 30) +
    geom_vline(xintercept = 0, linetype = "dashed", linewidth = 1) +
    theme_minimal() +
    theme(legend.position = "none", axis.title = element_blank(),
          panel.grid = element_blank(),
          panel.border = element_rect(colour = "black", fill = NA))
}
# ---------------------------------------------------------------------------- #

## 0. load prepared cross-section --------------------------------------------
rds_path <- file.path(app_dir, "rand_cnate.rds")
if (!file.exists(rds_path)) stop("run prepare_RAND_data.R first: ", rds_path)
prep    <- readRDS(rds_path)
dat_raw <- prep$dat
Xmat    <- prep$X
clust   <- as.integer(factor(dat_raw$fam_id))

# ONE winsorized cost, used everywhere (estimation AND evaluation, consistently)
Cw <- dat_raw$C
if (!is.na(WINSOR_C)) Cw <- pmin(Cw, quantile(Cw, WINSOR_C, na.rm = TRUE))

Xvars <- as.data.frame(Xmat); colnames(Xvars) <- paste0("X_", colnames(Xvars))
dat <- data.frame(Y = OMEGA * dat_raw$Y, C = Cw, W = dat_raw$W, Xvars)

## 1. cross-fitting folds (family-clustered) ---------------------------------
if (CLUSTER_FOLDS) {
  ufam     <- unique(dat_raw$fam_id)
  fam_fold <- setNames(sample(rep(seq_len(k), length.out = length(ufam))), ufam)
  cvidx    <- unname(fam_fold[dat_raw$fam_id])
} else cvidx <- sample(rep(seq_len(k), length.out = nrow(dat)))

## 2. nuisances, candidate learners, selection -------------------------------
nuisance_fit <- estimate_nuisance(dat = dat, cvidx = cvidx, test_dat = NULL)
learner_fit  <- fit_candidate_learners(dat = dat, nuisance = nuisance_fit,
                                       cvidx = cvidx, test_dat = NULL,stack.solver = "simplex")

eval_dat    <- cbind(dat, nuisance_fit$train, learner_fit$train)
metrics_app <- compute_metrics(eval_dat)
winner_app  <- select_winner(metrics = metrics_app, criterion = "common_empr")
selected_prediction <- extract_winner_prediction(learner_fit$train, winner_app$candidate)

application_predictions <- data.frame(
  Y_health = dat_raw$Y, C = Cw, W = dat_raw$W,
  nuisance_fit$train, learner_fit$train, winner_hat = selected_prediction)

write.csv(application_predictions, file.path(tab_dir, "application_predictions.csv"), row.names = FALSE)
write.csv(metrics_app,             file.path(tab_dir, "candidate_metrics.csv"),       row.names = FALSE)
write.csv(data.frame(criterion = winner_app$criterion, winner = winner_app$candidate,
                     metric_value = winner_app$metric_value, omega = OMEGA,
                     winsor = WINSOR_C),
          file.path(tab_dir, "winner_summary.csv"), row.names = FALSE)

## 3. candidate-agreement diagnostics (estimator behaviour on real data) -----
preds <- application_predictions %>% dplyr::select(transformed.hat, joint.hat, separate.hat, winner_hat)

# lower-panel: colour points by sign-flip between the two estimators in that panel
flip_lower <- function(data, mapping, ...) {
  x <- GGally::eval_data_col(data, mapping$x)
  y <- GGally::eval_data_col(data, mapping$y)
  data$.flip <- factor((x > 0) != (y > 0), levels = c(FALSE, TRUE),
                       labels = c("agree", "flip"))
  flr <- mean((x > 0) != (y > 0), na.rm = TRUE)          # flip rate for this pair
  # inside flip_lower: fade points near the margin so only consequential flips pop
  data$.mag <- pmin(abs(x), abs(y))
  
  # plotting
  ggplot(data = data, mapping = mapping) +
    geom_hline(yintercept = 0, linetype = 2, colour = "grey55", linewidth = 0.3) +
    geom_vline(xintercept = 0, linetype = 2, colour = "grey55", linewidth = 0.3) +
    #geom_point(aes(colour = .flip), alpha = 0.45, size = 0.6) +
    geom_point(aes(colour = .flip, alpha = .mag), size = 0.6) +
    scale_alpha(range = c(0.2, 0.7), guide = "none")+
    scale_colour_manual(values = c(agree = "grey75", flip = "firebrick"), drop = FALSE) +
    annotate("text", x = -Inf, y = Inf, hjust = -0.12, vjust = 1.4,
             label = sprintf("Share of flips: %.0f%%", 100 * flr), colour = "firebrick", size = 3)
}

save_fig(GGally::ggpairs(preds,
                         columnLabels = c("Transformed", "Joint", "Separate", "Stacking (Discrete SL)"),
                         lower = list(continuous = flip_lower),
                         diag  = list(continuous = "densityDiag"),
                         upper = list(continuous = GGally::wrap("cor", size = 5))) +
           theme_bw() + theme(legend.position = "none"),
         "candidate_pairs", 9, 9)

dense_dat <- preds %>%
  pivot_longer(everything(), names_to = "Estimator", values_to = "CATE") %>%
  mutate(Estimator = factor(Estimator,
                            levels = c("transformed.hat","joint.hat","separate.hat","winner_hat"),
                            labels = c("Transformed","Joint","Separate","Stacking (Discrete SL)")))

qx <- quantile(dense_dat$CATE, c(0.001, 0.999), na.rm = TRUE)
save_fig(dense_dat %>%
           ggplot(aes(CATE, colour = Estimator)) +
           geom_line(stat = "density", linewidth = 0.7) +
           geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.8) +
           scale_colour_brewer(palette = "Dark2", name = NULL) +
           coord_cartesian(xlim = qx) +
           labs(x = TeX("CNATE estimates (\\$)"), y = "Density") +
           theme_minimal() + theme(legend.position = "bottom", panel.grid = element_blank(),
                                   panel.border = element_rect(colour = "black", fill = NA)),
         "candidate_densities")


## 4. evaluation forests (fit ONCE; raw health, winsorized cost, net) --------
sw     <- if (ATTRITION_WT) dat_raw$w_attr else NULL
cf_Y   <- causal_forest(Xmat, dat_raw$Y, dat_raw$W, clusters = clust, sample.weights = sw, seed = SEED)
cf_C   <- causal_forest(Xmat, Cw,        dat_raw$W, clusters = clust, sample.weights = sw, seed = SEED)
Znet   <- OMEGA * dat_raw$Y - Cw
cf_net <- causal_forest(Xmat, Znet,      dat_raw$W, clusters = clust, sample.weights = sw, seed = SEED)
tauY   <- predict(cf_Y)$predictions
tauC   <- predict(cf_C)$predictions

# Average effects
ate_estims <- data.frame("ATE_Y" = average_treatment_effect(cf_Y), 
                         "ATE_C" = average_treatment_effect(cf_C))
write.csv(ate_estims,
          file.path(tab_dir, "ate_estims.csv"), row.names = FALSE)

## 5. acceptability curve (omega-sweep) --------------------

acc <- prep$acceptability(tauY, tauC, OMEGA_GRID)
ceac_df <- data.frame(omega = acc$omega_grid, share_positive = acc$ceac, mean_nmb = acc$nmb_bar)
write.csv(ceac_df, file.path(tab_dir, "ceac.csv"), row.names = FALSE)
save_fig(ggplot(ceac_df, aes(omega, share_positive)) +
           geom_line(linewidth = 1) + geom_vline(xintercept = OMEGA, linetype = "dashed") +
           labs(x = TeX("\\omega (\\$ per GHI point)"), y = "Share of units with positive CNATE") + theme_minimal(),
         "ceac")

## 6. inference battery ------------------------------------------------------
# 6a. omnibus heterogeneity test (Chernozhukov-Demirer-Duflo-Fernandez-Val)
calib_df <- rbind(coeftab(grf::test_calibration(cf_net),  "net"),
                  coeftab(grf::test_calibration(cf_Y),    "health"),
                  coeftab(grf::test_calibration(cf_C),    "cost"))
write.csv(calib_df, file.path(tab_dir, "calibration.csv"), row.names = FALSE)

# 6b. best linear projection (where does heterogeneity live)
blp_df <- rbind(coeftab(grf::best_linear_projection(cf_net, Xmat), "net"),
                coeftab(grf::best_linear_projection(cf_Y,   Xmat), "health"),
                coeftab(grf::best_linear_projection(cf_C,   Xmat), "cost"))
write.csv(blp_df, file.path(tab_dir, "blp.csv"), row.names = FALSE)

# 6c. RATE (AUTOC) on the net, winner priorities  + per-candidate + side split
rate_res <- grf::rank_average_treatment_effect(cf_net, selected_prediction, target = "AUTOC")
write.csv(data.frame(winner = winner_app$candidate, RATE = rate_res$estimate, se = rate_res$std.err,
                     lower = rate_res$estimate - 1.96*rate_res$std.err,
                     upper = rate_res$estimate + 1.96*rate_res$std.err),
          file.path(tab_dir, "rate_summary.csv"), row.names = FALSE)

cand_rate <- do.call(rbind, lapply(c("transformed.hat","joint.hat","separate.hat","stack.hat"), function(nm){
  r <- grf::rank_average_treatment_effect(cf_net, learner_fit$train[[nm]], target = "AUTOC")
  data.frame(candidate = nm, RATE = r$estimate, se = r$std.err) }))
write.csv(cand_rate, file.path(tab_dir, "rate_by_candidate.csv"), row.names = FALSE)
print(xtable(read.csv(file.path(tab_dir, "rate_by_candidate.csv")), digits = 3),
      booktabs = TRUE, include.rownames = FALSE,
      file = file.path(tab_dir, "rate_by_candidate.tex"))

RATE_Y <- grf::rank_average_treatment_effect(cf_Y, selected_prediction, target="AUTOC")
RATE_C <- grf::rank_average_treatment_effect(cf_C, selected_prediction, target="AUTOC")

side_rate <- rbind(
  data.frame(side = "health",
             RATE = RATE_Y$estimate,
             RATE_stderr = RATE_Y$std.err),
  data.frame(side = "cost",
             RATE = RATE_C$estimate,
             RATE_stderr = RATE_C$std.err))
write.csv(side_rate, file.path(tab_dir, "rate_by_side.csv"), row.names = FALSE)

# 6d. TOC curve (80% + 95% pointwise bands)
toc_res <- grf::rank_average_treatment_effect(cf_net, selected_prediction, target = "AUTOC",
                                              q = seq(0.1, 1, by = 0.05))
toc_dat <- data.frame(q = toc_res$TOC[,"q"], toc = toc_res$TOC[,"estimate"], se = toc_res$TOC[,"std.err"]) %>%
  mutate(lo95 = toc - 1.96*se, hi95 = toc + 1.96*se,
         lo80 = toc - 1.2816*se, hi80 = toc + 1.2816*se)
write.csv(toc_dat, file.path(tab_dir, "toc.csv"), row.names = FALSE)
save_fig(ggplot(toc_dat, aes(q, toc)) +
           geom_hline(yintercept = 0, linetype = "dotted", colour = "grey50") +
           geom_ribbon(aes(ymin = lo95, ymax = hi95), fill = "grey78", alpha = .35) +
           geom_ribbon(aes(ymin = lo80, ymax = hi80), fill = "grey55", alpha = .55) +
           geom_line(linewidth = .9) +
           labs(x = "Treated fraction", y = "Effect on net benefit") +
                #caption = "Bands: 80% (inner), 95% (outer), pointwise") +
           theme_minimal() + theme(panel.grid = element_blank(),
                                   panel.border = element_rect(colour = "black", fill = NA)),
         "toc")

# 6e. policy value of the sign rule (treat if psi_hat > 0)
Gamma <- grf::get_scores(cf_net); pol <- as.integer(selected_prediction > 0)
policy_summary <- data.frame(
  contrast = c("treat-all vs none","rule vs treat-none","rule vs treat-all"),
  estimate = c(mean(Gamma), mean(pol*Gamma), mean((pol-1)*Gamma)),
  std.err  = c(cluster_se_mean(Gamma, clust), cluster_se_mean(pol*Gamma, clust),
               cluster_se_mean((pol-1)*Gamma, clust)),
  share_treated = c(1, mean(pol), mean(pol)))
policy_summary <- transform(policy_summary, lower = estimate - 1.96*std.err, upper = estimate + 1.96*std.err)
write.csv(policy_summary, file.path(tab_dir, "policy_value.csv"), row.names = FALSE)

## 7. console summary --------------------------------------------------------
getp <- function(s) calib_df$p[calib_df$side == s & calib_df$term == "differential.forest.prediction"]
cat(sprintf("\n[RAND] winner=%s | omega=$%.0f/pt | winsor=%s | n=%d\n",
            winner_app$candidate, OMEGA, WINSOR_C, nrow(dat)))
cat(sprintf("RATE(net, AUTOC) = %.1f (se %.1f); 95%% CI [%.1f, %.1f]\n",
            rate_res$estimate, rate_res$std.err,
            rate_res$estimate - 1.96*rate_res$std.err, rate_res$estimate + 1.96*rate_res$std.err))
cat(sprintf("calibration diff-forest-pred p:  net=%.3f  health=%.3f  cost=%.3f\n",
            getp("net"), getp("health"), getp("cost")))
cat(sprintf("policy 'rule vs treat-all': %.1f  (95%% CI %.1f, %.1f)\n",
            policy_summary$estimate[3], policy_summary$lower[3], policy_summary$upper[3]))
cat(sprintf("figures -> %s   tables -> %s\n", fig_dir, tab_dir))



writeLines(capture.output(sessionInfo()), file.path(tab_dir, "sessionInfo_evaluate_RAND.txt"))
