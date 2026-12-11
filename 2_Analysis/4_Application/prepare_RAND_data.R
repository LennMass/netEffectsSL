# =====================================================================
#  prepare_rand_cnate.R
#  RAND HIE  ->  cross-section {Y, C, W, X}  for CNATE / net treatment effects
#
#  Estimand, net monetary benefit (NMB) form, per person-year, in 1991 USD:
#     psi(x; omega) = omega * E[Y(1)-Y(0)|X=x]  -  E[C(1)-C(0)|X=x]
#  where Y = exit general-health index (0-100 pts, higher = better health),
#        C = annualised covered medical spend (real 1991 $),
#        omega = price of one GHI point in dollars (willingness-to-pay).
#
#  (1) NET target E[(Y(1)-Y(0)) - (C(1)-C(0))/omega ... ]  <=> run estimator on
#      Z = omega*Y - C  at the reference omega.
#  (2) SEPARATE: estimate tau_Y(x) and tau_C(x) once; psi(x;omega)=omega*tauY-tauC
#      is then available at EVERY omega for free (whole acceptability surface).
#  With true nuisances (1)==(2); they diverge only at plug-in (tf/joint vs separate).
#
#  Data: masteringmetrics (jrnold). Install once:
#     remotes::install_github("jrnold/masteringmetrics", subdir = "masteringmetrics")
#
#  Verified against the package data: rand_sample 3,957 persons / 1,983 families;
#  exit outcome ghindxx NA 11%; cost meddol complete; time in (0.08,1].
#  Naive preview (any_ins vs catastrophic, exit-health sample n=3,515):
#     tauY ~ -0.36 pts, tauC ~ +$168/yr(1991) -> avg NMB < 0 at all omega
#     (matches RAND's ~null average health effect; heterogeneity is the point).
# =====================================================================

suppressPackageStartupMessages({ library(dplyr); library(tidyr) ; library(tidyverse); library(xtable)})

# ------------------------------- toggles -----------------------------
OUTCOME       <- "ghindxx"   # exit health: "ghindxx" (general) or "mhix" (mental)
TREAT         <- "any_ins"   # "any_ins" = insured vs Catastrophic ; "free" = Free vs rest
USE_PHYSIO    <- FALSE        # add cholest/systol/diastol to X (~43% missing)

# ---- price of health (omega), main-paper calibration ----
# omega = WTP_per_QALY * QALY_per_GHIpoint.  1991-USD costs pair with the
# period-appropriate $50k/QALY; 1 GHI pt ~ 0.01 utility valued over one year.
WTP_QALY       <- 50000                       # $/QALY reference (1991 USD)
QALY_PER_POINT <- 0.01                         # 1 GHI point ~ 0.01 QALY-year
OMEGA_REF      <- WTP_QALY * QALY_PER_POINT     # => $500 per GHI point
WTP_GRID       <- c(0, 25000, 50000, 100000, 150000)   # $/QALY anchors
OMEGA_GRID     <- seq(0, 1500, by = 25)         # fine grid ($/point) for the CEAC

TRIM      <- 0.01     # overlap trimming bound on the estimated propensity
SMD_FLAG  <- 0.10     # warn on |SMD| above this
OUT_DIR   <- here::here("1_Data_Management/4_RAND")
fig_dir  <- file.path(here::here("3_Figures/5_RAND"))
tab_dir <- file.path(here::here("4_Tables/5_RAND"))
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
SEED      <- 1L
# ---------------------------------------------------------------------
set.seed(SEED)

## ---- helpers --------------------------------------------------------
impute_median_flag <- function(df, vars) {
  for (v in vars) {
    x <- df[[v]]; m <- is.na(x)
    if (any(m)) { df[[paste0(v, "_miss")]] <- as.integer(m)
    df[[v]][m] <- stats::median(x, na.rm = TRUE) }
  }
  df
}
smd <- function(x, w) {
  a <- x[w == 1]; b <- x[w == 0]
  s <- sqrt((stats::var(a, na.rm = TRUE) + stats::var(b, na.rm = TRUE)) / 2)
  if (is.na(s) || s == 0) return(NA_real_)
  (mean(a, na.rm = TRUE) - mean(b, na.rm = TRUE)) / s
}
trt_fun <- function(pt) if (TREAT == "any_ins")
  as.integer(as.character(pt) != "Catastrophic") else
    as.integer(as.character(pt) == "Free")

# Post-estimation: net-benefit acceptability from separately estimated CATEs.
# tauY, tauC : length-n vectors of tau_Y(x_i), tau_C(x_i) from your estimators.
cnate_acceptability <- function(tauY, tauC, omega_grid = OMEGA_GRID, weights = NULL) {
  stopifnot(length(tauY) == length(tauC))
  n <- length(tauY)
  w <- if (is.null(weights)) rep(1/n, n) else weights / sum(weights)
  psi        <- outer(tauY, omega_grid) - tauC          # n x G : omega*tauY - tauC
  omega_star <- ifelse(tauY > 0, tauC / tauY, NA_real_) # per-x break-even (cond. ICER)
  ceac       <- as.numeric(crossprod(w, (psi > 0)))     # share net-beneficial vs omega
  nmb_bar    <- as.numeric(crossprod(w, psi))           # mean NMB vs omega
  list(omega_grid = omega_grid, psi = psi, omega_star = omega_star,
       ceac = ceac, nmb_bar = nmb_bar)
}

## 1. load ------------------------------------------------------------
data("rand_sample",       package = "masteringmetrics")
data("rand_person_spend", package = "masteringmetrics")

## 2. person-level REAL cost (1991 USD), annualised by exposure -------
# Deflate nominal meddol to 1991 dollars using the documented CPI series,
# keyed on calendar year = indv_start_year + study year - 1 (jrnold convention).
cpi_1991 <- c(`1973`=3.07,`1974`=2.76,`1975`=2.53,`1976`=2.39,`1977`=2.24,
              `1978`=2.09,`1979`=1.88,`1980`=1.65,`1981`=1.5,`1982`=1.41,
              `1983`=1.37,`1984`=1.31,`1985`=1.27)
stopifnot(all(c("person","meddol","time","indv_start_year","year")
              %in% names(rand_person_spend)))
cost <- rand_person_spend %>%
  transmute(person,
            year_cal = pmin(pmax(as.numeric(indv_start_year) + as.numeric(year) - 1,
                                 1973), 1985),
            meddol = as.numeric(meddol),
            time   = as.numeric(time)) %>%
  mutate(cost_real = meddol * cpi_1991[as.character(year_cal)]) %>%
  group_by(person) %>%
  summarise(C_tot = sum(cost_real, na.rm = TRUE),
            t_tot = sum(time,      na.rm = TRUE), .groups = "drop") %>%
  mutate(C = C_tot / pmax(t_tot, 0.01))          # $1991 per eligible year

## 3. treatment, outcome, covariates ----------------------------------
base_health <- if (OUTCOME == "ghindxx") c("ghindx","mhi") else c("mhi","ghindx")
phys        <- if (USE_PHYSIO) c("cholest","systol","diastol") else character(0)
X_NUM       <- c("age","female","blackhisp","educper","income1cpi",
                 "hosp", base_health, phys)       # numeric covariates
# `site` (six study sites) kept as a factor.

core <- rand_sample %>%
  transmute(person,
            fam_id = as.character(fam_identifier),
            W      = trt_fun(plantype),
            Y      = as.numeric(.data[[OUTCOME]]),
            site   = factor(site),
            across(all_of(X_NUM), ~ suppressWarnings(as.numeric(.x)))) %>%
  inner_join(select(cost, person, C), by = "person")

stopifnot(!anyDuplicated(core$person), all(core$C >= 0))   # cross-section, C >= 0

## 4. impute X (median + missing flag); NOT complete-case -------------
core      <- impute_median_flag(core, X_NUM)
miss_flag <- grep("_miss$", names(core), value = TRUE)
X_COLS    <- c(X_NUM, miss_flag, "site")

## 5. outcome attrition: test + optional IPW weight -------------------
core$obsY <- as.integer(!is.na(core$Y))
rhs       <- paste(X_COLS, collapse = " + ")
att_marg  <- glm(obsY ~ W, data = core, family = binomial())
att_full  <- glm(as.formula(paste("obsY ~ W +", rhs)), data = core, family = binomial())
core$p_obs  <- predict(att_full, type = "response")
core$w_attr <- ifelse(core$obsY == 1, mean(core$obsY) / core$p_obs, NA_real_)

## 6. analysis sample + dollar-denominated net at reference omega -----
dat <- filter(core, obsY == 1)
dat$Z <- OMEGA_REF * dat$Y - dat$C               # NMB, $1991/yr, at omega = OMEGA_REF
dat$Y_omega <- OMEGA_REF * dat$Y              # NMB, $1991/yr, at omega = OMEGA_REF


## 7. overlap / propensity (RCT => tight band) ------------------------
ps_fit <- glm(as.formula(paste("W ~", rhs)), data = dat, family = binomial())
dat$ehat <- predict(ps_fit, type = "response")
dat$keep_overlap <- as.integer(dat$ehat > TRIM & dat$ehat < 1 - TRIM)

E_LO <- 0.05; E_HI <- 0.95                          # Crump et al. (2009) region
ovl <- data.frame(W.hat_full = dat$ehat,
                  W = factor(dat$W, c(0, 1), c("Control", "Treated")))
p_overlap <- ggplot(ovl, aes(W.hat_full, fill = W, colour = W)) +
  geom_density(alpha = 0.3) +
  geom_vline(xintercept = c(E_LO, E_HI), linetype = 2) +
  labs(x = "Estimated propensity", y = "Density", fill = NULL, colour = NULL) +
  theme_minimal() + theme(panel.grid = element_blank(),
                          panel.border = element_rect(colour = "black", fill = NA))
ggsave(file.path(fig_dir, "overlap.pdf"), p_overlap, width = 5, height = 4)


## 8. balance ---------------------------------------------------------
bal <- tibble(covariate = X_NUM,
              smd = vapply(X_NUM, function(v) smd(dat[[v]], dat$W), numeric(1))) %>%
  arrange(desc(abs(smd)))

## 9. CHECK REPORT ----------------------------------------------------
tauY0 <- mean(dat$Y[dat$W==1]) - mean(dat$Y[dat$W==0])
tauC0 <- mean(dat$C[dat$W==1]) - mean(dat$C[dat$W==0])
n_arm <- table(dat$W)
cat("\n================ RAND CNATE prep : checks ================\n")
cat(sprintf("outcome=%s  treatment=%s  cost=real $1991/yr\n", OUTCOME, TREAT))
cat(sprintf("persons=%d  families=%d  treated/control=%d/%d (share %.3f)\n",
            nrow(dat), dplyr::n_distinct(dat$fam_id),
            n_arm["1"], n_arm["0"], mean(dat$W)))
cat(sprintf("attrition on Y: overall %.3f | control %.3f vs treated %.3f | (obsY~W) W-coef %+.3f (p=%.3g)\n",
            mean(core$obsY==0), mean(core$obsY[core$W==0]==0),
            mean(core$obsY[core$W==1]==0),
            coef(att_marg)["W"], summary(att_marg)$coefficients["W",4]))
cat(sprintf("overlap e(x) range [%.3f, %.3f]; outside band: %d rows\n",
            min(dat$ehat), max(dat$ehat), sum(dat$keep_overlap==0)))
cat(sprintf("naive tauY=%+.3f pts  tauC=%+.1f $/yr  |  equal-sd omega=%.0f $/pt\n",
            tauY0, tauC0, sd(dat$C)/sd(dat$Y)))
cat(sprintf("REFERENCE omega=%.0f $/pt  (= $%d/QALY x %.2f)\n",
            OMEGA_REF, WTP_QALY, QALY_PER_POINT))
cat("avg NMB preview across WTP/QALY anchors ($1991/yr):\n")
for (wq in WTP_GRID) { om <- wq*QALY_PER_POINT
cat(sprintf("   WTP/QALY=$%-7d -> omega=$%-5.0f/pt -> avg NMB=%+8.1f\n",
            wq, om, om*tauY0 - tauC0)) }
cat("Y summary: "); print(round(summary(dat$Y),1))
cat("C summary: "); print(round(summary(dat$C),1))
cat("Z summary (@omega_ref): "); print(round(summary(dat$Z),1))
cat(sprintf("balance (|SMD| flag > %.2f):\n", SMD_FLAG))
print(bal %>% mutate(flag = ifelse(abs(smd) > SMD_FLAG, " <-- CHECK","")), n = Inf)

stopifnot(!anyNA(dat[, c("W","Y","C","Z", X_COLS)]))
cat("\nNA audit on {W,Y,C,Z,X}: PASS\n")

## 10. assemble hand-off & save --------------------------------------
keep <- c("person","fam_id","W","Y", "Y_omega", "C","Z","ehat","w_attr","keep_overlap", X_COLS)
dat  <- dat[, keep]
X    <- model.matrix(~ . - 1, data = dat[, X_COLS])
meta <- list(outcome=OUTCOME, treatment=TREAT, cost="real_1991usd",
             omega_ref=OMEGA_REF, wtp_qaly=WTP_QALY, qaly_per_point=QALY_PER_POINT,
             omega_grid=OMEGA_GRID, x_cols=X_COLS,
             n=nrow(dat), n_fam=dplyr::n_distinct(dat$fam_id))

saveRDS(list(dat=dat, X=X, meta=meta, acceptability=cnate_acceptability),
        file.path(OUT_DIR,"rand_cnate.rds"))
write.csv(dat, file.path(OUT_DIR,"rand_cnate.csv"), row.names = FALSE)
cat(sprintf("\nsaved rand_cnate.rds / .csv  (n=%d, %d covariate cols, omega_ref=$%.0f/pt)\n",
            nrow(dat), ncol(X), OMEGA_REF))

# =====================================================================
#  HAND-OFF: dat has W, Y, C, Z (net @omega_ref), X (+ fam_id, ehat, w_attr)
#
#  (1) NET  (single fit at omega_ref):
#        psi_ref <- your_rlearner(y = dat$Z, w = dat$W, X = X, cluster = dat$fam_id)
#
#  (2) SEPARATE (fit once, sweep omega for free -> acceptability surface):
#        fitY <- your_rlearner(y = dat$Y, w = dat$W, X = X, cluster = dat$fam_id)
#        fitC <- your_rlearner(y = dat$C, w = dat$W, X = X, cluster = dat$fam_id)
#        acc  <- cnate_acceptability(predict(fitY), predict(fitC))  # uses OMEGA_GRID
#        # headline surface at reference price:
#        psi_ref_sep <- OMEGA_REF * predict(fitY) - predict(fitC)
#        # conditional CEAC:            plot(acc$omega_grid, acc$ceac, type="l")
#        # per-x break-even price:      acc$omega_star   (cond. ICER, tauY>0 only)
#
#  Notes:
#   * fam_id -> assign whole families to folds for cluster-robust cross-fitting.
#   * w_attr -> optional IPW-for-attrition; multiply into the R-loss as robustness.
#   * omega is a stipulated shadow price (GHI rescaled to utility; 0 not death-
#     anchored; one year valued).
# =====================================================================

# ---------------------------------------------------------------------------- #
# Descriptive tables for the appendix: RAND
# Raw units from dat: Y = exit health index (pts), C = medical spend ($1991).
# Describes the analysis sample (exit-health, post-attrition).
# ---------------------------------------------------------------------------- #


d    <- dat
covs <- setdiff(names(d),
                c("person","fam_id","W","Y","C","N","ehat","w_attr","keep_overlap"))
num_covs <- covs[sapply(d[covs], is.numeric)]     # site (factor) handled separately

## (i) covariate balance: means by arm + standardized mean difference ---------
smd <- function(x, w) {
  a <- x[w == 1]; b <- x[w == 0]
  (mean(a) - mean(b)) / sqrt((var(a) + var(b)) / 2)
}
balance <- data.frame(
  covariate    = num_covs,
  mean_treated = sapply(num_covs, function(v) mean(d[[v]][d$W == 1])),
  mean_control = sapply(num_covs, function(v) mean(d[[v]][d$W == 0])),
  sd_pooled    = sapply(num_covs, function(v) sd(d[[v]])),
  smd          = sapply(num_covs, function(v) smd(d[[v]], d$W))
)
balance$flag <- ifelse(abs(balance$smd) > 0.3, "*", "")   # imbalance marker
write.csv(balance, file.path(tab_dir, "balance.csv"), row.names = FALSE)

print(xtable(read.csv(file.path(tab_dir, "balance.csv")), digits = 3),
      booktabs = TRUE, include.rownames = FALSE,
      file = file.path(tab_dir, "balance.tex"))

## (ii) outcome & cost distribution by arm -----------------------------------
outcost <- d %>%
  dplyr::select(W, Y, C) %>%
  tidyr::pivot_longer(c(Y, C), names_to = "variable", values_to = "value") %>%
  dplyr::group_by(variable, W) %>%
  dplyr::summarise(mean = mean(value), sd = sd(value), median = median(value),
                   p90 = quantile(value, .90), p99 = quantile(value, .99),
                   max = max(value), n = dplyr::n(), .groups = "drop") %>%
  dplyr::arrange(variable, W)
write.csv(outcost, file.path(tab_dir, "outcome_cost_by_arm.csv"), row.names = FALSE)

print(xtable(read.csv(file.path(tab_dir, "outcome_cost_by_arm.csv")), digits = 3),
      booktabs = TRUE, include.rownames = FALSE,
      file = file.path(tab_dir, "outcome_cost_by_arm.tex"))

## (iii) naive differences (descriptive scale check) -------------------------
naive <- data.frame(
  quantity = c("tau_Y (health pts)", "tau_C ($1991)"),
  treated  = c(mean(d$Y[d$W == 1]), mean(d$C[d$W == 1])),
  control  = c(mean(d$Y[d$W == 0]), mean(d$C[d$W == 0])),
  diff     = c(mean(d$Y[d$W == 1]) - mean(d$Y[d$W == 0]),
               mean(d$C[d$W == 1]) - mean(d$C[d$W == 0]))
)
write.csv(naive, file.path(tab_dir, "naive_differences.csv"), row.names = FALSE)

## (iv) sample composition ---------------------------------------------------
composition <- data.frame(
  statistic = c("people", "families", "share treated",
                "mean family size", "mean Y (pts)", "mean C ($1991)"),
  value = c(nrow(d), dplyr::n_distinct(d$fam_id), mean(d$W),
            nrow(d) / dplyr::n_distinct(d$fam_id), mean(d$Y), mean(d$C))
)
write.csv(composition, file.path(tab_dir, "sample_composition.csv"), row.names = FALSE)

## (v) site distribution by arm (the one categorical covariate) --------------
if ("site" %in% covs) {
  site_tab <- as.data.frame.matrix(round(prop.table(table(d$site, d$W), 2), 3))
  names(site_tab) <- c("Control", "Treated")
  site_tab$site <- rownames(site_tab)
  write.csv(site_tab[, c("site","Control","Treated")],
            file.path(tab_dir, "site_by_arm.csv"), row.names = FALSE)
}

print(xtable(read.csv(file.path(tab_dir, "site_by_arm.csv")), digits = 3),
      booktabs = TRUE, include.rownames = FALSE,
      file = file.path(tab_dir, "site_by_arm.tex"))

cat(sprintf("[RAND descriptives] n=%d  families=%d  share treated=%.3f\n",
            nrow(d), dplyr::n_distinct(d$fam_id), mean(d$W)))


