# ============================================================
# POSTER: Transformed vs Separate R-Learner - Simple Version
# ============================================================

source(here::here("0_config.R"))

library(ggplot2)
library(grf)
library(patchwork)
library(dplyr)
library(tikzDevice)

set.seed(42)

# load functions
source(file.path(fun_dir, "1_dgp.R"))
source(file.path(fun_dir, "2_nuisance_learners.R"))
source(file.path(fun_dir, "3_net_effect_learners.R"))
source(file.path(fun_dir, "4_select_winner.R"))
source(file.path(fun_dir, "utils", "MLfunc.R"))

plot_dir <- file.path(fig_dir, "4_Motivation")
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

# Helper: save a patchwork figure as PDF and TikZ -----------------------------
save_plot <- function(plot, name, width = 12, height = 4.5) {
  
  # PDF (quick preview)
  ggplot2::ggsave(
    file.path(plot_dir, paste0(name, ".pdf")),
    plot, width = width, height = height
  )
  
  # TikZ
  tikzDevice::tikz(
    file       = file.path(plot_dir, paste0(name, ".tex")),
    width      = width,
    height     = height,
    standAlone = FALSE
  )
  print(plot)
  dev.off()
}

# --- DGP helpers -------------------------------------------------------------

rX <- function(n) runif(n, min = -pi, max = pi)

simulate_dataA <- function(n, omega_c, omega_y0, omega_y1,
                           delta_c, delta_y0, delta_y1,
                           beta_c, beta_y0, beta_y1,
                           gamma_y0, gamma_y1,
                           sigma_eps_y, sigma_eps_c, p_treat = 0.5) {
  x   <- rX(n)
  w   <- rbinom(n, 1, p_treat)
  c0  <- 0
  c1  <- sin(delta_c  + omega_c  * x) + beta_c
  mu0 <- beta_y0 + gamma_y0 * sin(delta_y0 + omega_y0 * x)
  mu1 <- beta_y1 + gamma_y1 * sin(delta_y1 + omega_y1 * x)
  c   <- ifelse(w == 1, c1, c0) + rnorm(n, sd = sigma_eps_c)
  y   <- ifelse(w == 1, mu1, mu0) + rnorm(n, sd = sigma_eps_y)
  data.frame(X = x, W = w, Y = y, C = c,
             mu0 = mu0, mu1 = mu1, c0 = c0, c1 = c1,
             tauC = c1 - c0, tauY = mu1 - mu0,
             tauNet = (mu1 - mu0) - (c1 - c0))
}

simulate_dataB <- function(n, sigma_eps_y, sigma_eps_c, p_treat = 0.5) {
  x  <- rX(n)
  x1 <- rX(n)
  w  <- rbinom(n, 1, p_treat)
  c0 <- 0.1 + sin(2 * x1)
  c1 <- 3 * ifelse(x1 > 1, 1, 0)
  mu0 <- sin(x)
  mu1 <- 1.5 + 2 * ifelse(x > -1, sin(x), 0)
  c   <- ifelse(w == 1, c1, c0) + rnorm(n, sd = sigma_eps_c)
  y   <- ifelse(w == 1, mu1, mu0) + rnorm(n, sd = sigma_eps_y)
  data.frame(X = x, X1 = x1, W = w, Y = y, C = c,
             mu0 = mu0, mu1 = mu1, c0 = c0, c1 = c1,
             tauC = c1 - c0, tauY = mu1 - mu0,
             tauNet = (mu1 - mu0) - (c1 - c0))
}

# --- Shared settings ---------------------------------------------------------

n           <- 2000
p_treat     <- 0.5
sigma_eps_y <- 0.2
sigma_eps_c <- 0.2
k           <- 5

# --- Scenario A --------------------------------------------------------------

datA     <- simulate_dataA(n = n,
                           omega_c = 3, omega_y0 = 3, omega_y1 = 3,
                           delta_c = 0, delta_y0 = 0, delta_y1 = 0,
                           beta_c  = 0, beta_y0  = 1, beta_y1  = 1.5,
                           gamma_y0 = -0.5, gamma_y1 = 0.5,
                           sigma_eps_y = sigma_eps_y, sigma_eps_c = sigma_eps_c,
                           p_treat = p_treat)
datA$X2  <- rX(n)

testdatA <- simulate_dataA(n = n,
                           omega_c = 3, omega_y0 = 3, omega_y1 = 3,
                           delta_c = 0, delta_y0 = 0, delta_y1 = 0,
                           beta_c  = 0, beta_y0  = 1, beta_y1  = 1.5,
                           gamma_y0 = -0.5, gamma_y1 = 0.5,
                           sigma_eps_y = sigma_eps_y, sigma_eps_c = sigma_eps_c,
                           p_treat = p_treat)
testdatA$X2 <- rX(n)

cvidx        <- sample(rep(seq_len(k), length.out = nrow(datA)))
nuisance_fit <- estimate_nuisance(dat = datA, cvidx = cvidx, test_dat = testdatA)
learner_fit  <- fit_candidate_learners(dat = datA, nuisance = nuisance_fit,
                                       cvidx = cvidx, test_dat = testdatA)

testdatA <- data.frame(testdatA,
                       transformed = learner_fit$test$transformed.hat,
                       separate    = learner_fit$test$separate.hat)

# --- Scenario B --------------------------------------------------------------

datB     <- simulate_dataB(n = n, sigma_eps_y = sigma_eps_y,
                           sigma_eps_c = sigma_eps_c, p_treat = p_treat)
datB$X2  <- rX(n)

testdatB <- simulate_dataB(n = n, sigma_eps_y = sigma_eps_y,
                           sigma_eps_c = sigma_eps_c, p_treat = p_treat)
testdatB$X2 <- rX(n)

cvidx        <- sample(rep(seq_len(k), length.out = nrow(datB)))
nuisance_fit <- estimate_nuisance(dat = datB, cvidx = cvidx, test_dat = testdatB)
learner_fit  <- fit_candidate_learners(dat = datB, nuisance = nuisance_fit,
                                       cvidx = cvidx, test_dat = testdatB)

testdatB <- data.frame(testdatB,
                       transformed = learner_fit$test$transformed.hat,
                       separate    = learner_fit$test$separate.hat)

# --- Plot theme and colours --------------------------------------------------

th <- theme_classic(base_size = 14) +
  theme(
    panel.border     = element_rect(colour = "black", fill = NA),
    legend.position  = "bottom",
    legend.key.width = unit(1.5, "cm"),
    legend.text      = element_text(size = 13),
    plot.title       = element_text(face = "bold", size = 14),
    axis.title.x     = element_blank(),
    axis.title.y     = element_blank(),
    axis.text        = element_text(size = 12)
  )

cols_point <- c(
  "True"        = "black",
  "Transformed" = "#E69F00",
  "Separate"    = "#56B4E9"
)

# --- Plot functions ----------------------------------------------------------

make_plot_point_A <- function(dat, title) {
  dat %>%
    arrange(X) %>%
    ggplot(aes(x = X)) +
    geom_point(aes(y = transformed, color = "Transformed"), alpha = 0.2,  size = 1) +
    geom_point(aes(y = separate,    color = "Separate"),    alpha = 0.2,  size = 1) +
    geom_smooth(aes(y = transformed, color = "Transformed"),
                method = "loess", span = 0.1, se = FALSE, linewidth = 1) +
    geom_smooth(aes(y = separate,    color = "Separate"),
                method = "loess", span = 0.1, se = FALSE, linewidth = 1) +
    geom_smooth(aes(y = tauNet,      color = "True"),
                method = "loess", span = 0.3, se = FALSE, linewidth = 1) +
    scale_color_manual(values = cols_point, name = NULL) +
    labs(title = title, x = "$x$", y = "$\\hat{\\psi}(x)$") +
    th +
    theme(
      axis.title.x = element_text(),
      axis.title.y = element_text(angle = 90)
    )
}

make_plot_facet_B <- function(dat, title) {
  dat %>%
    mutate(X1_group = cut(X1,
                          breaks = quantile(X1, c(0, 0.66, 1)),
                          labels = c("low $X_1$", "high $X_1$"),
                          include.lowest = TRUE)) %>%
    ggplot(aes(x = X)) +
    geom_point(aes(y = transformed, color = "Transformed"), alpha = 0.20, size = 1) +
    geom_point(aes(y = separate,    color = "Separate"),    alpha = 0.20, size = 1) +
    geom_smooth(aes(y = transformed, color = "Transformed"),
                method = "loess", span = 0.3, se = FALSE, linewidth = 1.0) +
    geom_smooth(aes(y = separate,    color = "Separate"),
                method = "loess", span = 0.3, se = FALSE, linewidth = 1.0) +
    stat_smooth(aes(y = tauNet,      color = "True"),
                method = "loess", span = 0.3, se = FALSE, linewidth = 1.0, alpha = 0.5) +
    facet_wrap(~ X1_group) +
    scale_color_manual(values = cols_point, name = NULL) +
    labs(title = title, x = "$x$", y = "$\\hat{\\psi}(x)$") +
    th +
    theme(
      strip.text   = element_text(face = "bold", size = 9),
      axis.title.x = element_text(),   # re-enable titles overridden by th
      axis.title.y = element_text()
    )
}

# --- Build and save ----------------------------------------------------------

pA <- make_plot_point_A(testdatA[1:1000, ], "A: Constant net effect")
pB <- make_plot_facet_B(testdatB[1:1000, ], "B: Complex net effect")

# Split pB into two separate single-facet plots so all three panels are equal width
testdatB_low  <- testdatB[1:1000, ] %>%
  filter(X1 <= quantile(X1, 0.66))
testdatB_high <- testdatB[1:1000, ] %>%
  filter(X1 >  quantile(X1, 0.66))

make_plot_single <- function(dat, title) {
  ggplot(dat, aes(x = X)) +
    geom_point(aes(y = transformed, color = "Transformed"), alpha = 0.20, size = 1) +
    geom_point(aes(y = separate,    color = "Separate"),    alpha = 0.20, size = 1) +
    geom_smooth(aes(y = transformed, color = "Transformed"),
                method = "loess", span = 0.3, se = FALSE, linewidth = 1.0) +
    geom_smooth(aes(y = separate,    color = "Separate"),
                method = "loess", span = 0.3, se = FALSE, linewidth = 1.0) +
    stat_smooth(aes(y = tauNet,      color = "True"),
                method = "loess", span = 0.3, se = FALSE, linewidth = 1.0) +
    scale_color_manual(values = cols_point, name = NULL) +
    labs(title = title, x = "$x$", y = "$\\hat{\\psi}(x)$") +
    th +
    theme(
      axis.title.x = element_text(),
      axis.title.y = element_text()
    )
}

pB_low <- make_plot_single(testdatB_low, "B: Complex net effect (low $X_1$)")

fig <- pA + pB_low +
  plot_layout(ncol = 2, guides = "collect") &
  theme(legend.position = "bottom")

save_plot(fig, "ncate_motivating_example", width = 12, height = 4.5)