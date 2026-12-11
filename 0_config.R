## 0-config.R

# Load packages
library(here)

# Root directory
root_dir <- here::here()

# Define some paths
data_mgmt_dir <- file.path(root_dir, "1_Data_Management")
analysis_dir  <- file.path(root_dir, "2_Analysis")
scripts_dir   <- file.path(analysis_dir, "3_Simulation")
fun_dir       <- file.path(analysis_dir, "1_Functions")
fig_dir       <- file.path(root_dir, "3_Figures")
tables_dir    <- file.path(root_dir, "4_Tables")

# Global seed
set.seed(123)

# Packages
library(sl3)
library(grf)
library(ggplot2)
library(dplyr)
library(patchwork)
library(tidyverse)

# The joint learner needs the grf fork (nate_forest), not the CRAN version
if (!exists("nate_forest", envir = asNamespace("grf"))) {
  stop("The grf fork is not installed (nate_forest() missing). See README.")
}


