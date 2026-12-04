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
 
## Reproducing the results
 
Install the modified `grf` from the bundled source (this replaces the CRAN version):
 
```r
install.packages("2_Analysis/0_Packages/grf_fork/grf_2.4.0.tar.gz",
                 repos = NULL, type = "source")
```
 
Then run, from the repository root,
 
1. `2_Analysis/3_Simulation/run_experiment.R`
2. `2_Analysis/3_Simulation/evaluate_main_figures.R`
3. `2_Analysis/4_Application/prepare_RAND_data.R`, then `evaluate_RAND_data.R`
 
## Licence
 
<LICENCE>. The bundled `grf` fork is GPL-3, as is the original package.

