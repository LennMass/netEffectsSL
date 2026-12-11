# netEffectsSL

Replication code for *A super learner for heterogeneous net treatment effects*.

The paper targets the conditional net treatment effect, the effect of a treatment on an outcome $Y$ net of its effect on a cost $C$. Four forest-based candidate learners are compared, and the code selects among them by cross-validated R-loss.

## Repository structure

```
0_config.R               paths, global seed, packages
1_Data_Management/       simulation output and prepared RAND data (created on run)
2_Analysis/
  0_Packages/grf_fork/   modified grf 2.4.0 with a net-effect forest
  1_Functions/           DGPs, nuisance learners, candidate learners, selection
  2_Motivation/          motivating example
  3_Simulation/          simulation study (Section 5)
  4_Application/         RAND Health Insurance Experiment application
3_Figures/, 4_Tables/    output
```

## Requirements

- R (tested with 4.3.3)
- A C++ compiler to build the grf fork: Rtools on Windows, the Xcode command-line tools on macOS
- A LaTeX installation for the TikZ figure of the motivating example

```r
install.packages(c("here", "dplyr", "tidyr", "purrr", "stringr", "tibble",
                   "ggplot2", "patchwork", "scales", "knitr", "xtable",
                   "latex2exp", "GGally", "tikzDevice", "tidyverse",
                   "quadprog", "glmnet", "ranger", "remotes"))
remotes::install_github("tlverse/sl3")
remotes::install_github("jrnold/masteringmetrics", subdir = "masteringmetrics")

# modified grf 2.4.0 with nate_forest(); replaces the CRAN version of grf
remotes::install_github("LennMass/netEffectsSL",
                        subdir = "2_Analysis/0_Packages/grf_fork/grf")
```

The fork keeps the package name `grf`, so reinstalling `grf` from CRAN removes `nate_forest()` again.

## Reproducing the results

Run each script in a fresh R session, from the repository root or from the script's own folder.

**Simulation study (Section 5).** All settings are in `2_Analysis/3_Simulation/settings.R`. Scenario 5 in the code is S4 in the paper.

1. `run_experiment.R` writes the results to `1_Data_Management/1_Simulation/`.
2. `evaluate_main_figures.R` produces the main-text figures and tables.
3. `evaluate_nuisance_quality.R` and `evaluate_experiment.R` produce the appendix figures.

**RAND application.** The data come from the `masteringmetrics` package.

4. `prepare_RAND_data.R` builds the analysis sample.
5. `evaluate_RAND_data.R` fits the learners and writes the figures and tables.

**Fundraising campaign.** The code and data for the second empirical application, the fundraising campaign, are not included in this repository because the data are subject to data protection restrictions.

**Motivating example.** `inductive_bias_poster.R` draws the introductory figure.

The simulation takes most of the time, about 17 hours for the baseline design on two cores and several days for the full design grid. All other scripts finish within a few minutes.

## Licence

GPL-3.0. The bundled `grf` fork is GPL-3.0, as is the original package.
