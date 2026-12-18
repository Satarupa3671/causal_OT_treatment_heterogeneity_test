# causal_OT_treatment_heterogeneity_test

Reproduction code for **A Test for Distributional Treatment Effects under Changes-in-Changes** by Satarupa Bhattacharjee, Bing Li and Lingzhou Xue. The paper proposes a kernel test of whether the treated follow-up distribution differs from its Changes-in-Changes counterfactual, with critical values from a weighted chi-square law that accounts for the estimated transport map. The code runs the simulation studies of Section 4 and Appendix F, the starting-wage application of Section 5 and Appendix G, and rebuilds every figure and table computed from them.

The repository contains the R code, one Slurm launcher, the summary files of the runs reported in the paper, small smoke-run examples and this README. It does not contain the wage data (see [`data_analysis/data/README.md`](data_analysis/data/README.md)), the raw replicate-level simulation output or the manuscript sources.

## Start here

Run commands from the repository root, where this README is located. There are four entry scripts:

```text
causal_OT_treatment_heterogeneity_test/
├── README.md
├── run_simulations.R        # Run the seven simulation stages, or one selected stage
├── run_slurm.sh             # Submit the seven full stages to Slurm
├── run_data_analysis.R      # Run the starting-wage application (needs the data)
├── reproduce_figures.R      # Build the paper's figures and tables from completed results
├── simulation/              # Four simulation packages, each with its own tests
├── data_analysis/           # Wage application code; data/ holds instructions only
├── reporting/               # Figure and table scripts called by reproduce_figures.R
├── paper_results/           # Summary files of the runs reported in the paper
└── smoke_outputs/           # Small example outputs and the R session information
```

For a first check:

```bash
Rscript --vanilla -e 'install.packages(c("ggplot2", "data.table", "patchwork", "foreign"), repos = "https://cloud.r-project.org")'
SIM_CORES=2 Rscript --vanilla run_simulations.R smoke
Rscript --vanilla reproduce_figures.R
```

The last command rebuilds the paper's simulation figures and tables from `paper_results/` in about a minute, without new simulation.

## Simulation protocols

All studies generate a control and a treated group, each observed before and after treatment. A latent Gaussian copula with correlation `rho` links the two outcomes of each unit, so `rho` measures how strongly the two periods are paired. The control follow-up law is fixed; the treated follow-up law changes by one of three polynomial perturbations of a common baseline density, at intensity `t` in {0, 0.25, 0.5, 0.75}:

| Mechanism `k` in the output | Change in the treated follow-up law |
|---|---|
| 2 | dispersion |
| 3 | skewness, with mean and variance unchanged |
| 4 | fourth moment, with mean and variance unchanged |

Intensity `t = 0` is the null hypothesis. The proposed test uses the estimated map `F_1^{-1} ∘ F_0` with order-statistic quantiles and the default Gaussian kernel of the paper. Its competitors evaluate the same Changes-in-Changes counterfactual:

| Name in the output | Procedure in the paper |
|---|---|
| `proposed` | proposed kernel test |
| `cdf` | distribution-function maximum |
| `qte` | quantile maximum |
| `cdf_l2` | integrated squared comparison |
| `did` | mean (difference-in-differences) test |
| `joint_quantile_wald` | paired joint-quantile Wald test at five quantile levels |
| `energy`, `cvm_normal`, `cvm_obs`, `laplace` | energy distance, Cramér–von Mises with fixed and plug-in weights, Laplace kernel |
| `known_map`, `omit_control` | proposed statistic with the true map, and with the control part of the covariance omitted |
| `boot_ks`, `boot_cvm` | bootstrap uniform band for the quantile-effect process and its integrated version |

The seven stages of `run_simulations.R`:

| Stage | Study | Settings | Replications | Package |
|---|---|---|---|---|
| 1 | main study (Section 4, Appendix F) | n in {100, 300, 600}, m/n in {1, 6}, rho in {0.5, 0.9, 0.99}, three mechanisms, four intensities: 216 settings | 2,000 | `simulation/main_study` |
| 2 | additive and nonlinear transport (Table 1) | additive map `3 + x` and nonlinear map `3 + x + 0.1 x^3`, n = 300, rho = 0.99, m/n in {1, 6}, t in {0, 0.5}: 8 settings | 2,000 | `simulation/transport_check` |
| 3 | whole-line statistics (Table F.3) | the 216 main settings, re-run with the energy, Cramér–von Mises and Laplace statistics | 2,000 | `simulation/additional_studies`, study A |
| 4 | stronger pairing (Appendix F) | rho in {0.995, 0.999}: 144 settings | 2,000 | `simulation/additional_studies`, study B |
| 5 | interval and band coverage (Appendix F) | rho in {0.9, 0.99}: 144 settings | 2,000 | `simulation/additional_studies`, study C |
| 6 | joint-quantile Wald test and matched null rates | the stage-1 datasets | 2,000 | `reporting/` |
| 7 | bootstrap uniform band (Table F.1) | the stage-2 datasets | 2,000, with 999 bootstrap samples each | `simulation/bootstrap_band` |

Stage 6 recomputes the joint-quantile test on the stored stage-1 datasets and sets matched thresholds from separate null runs. Stage 7 regenerates the stage-2 datasets from their recorded random-number streams, checks that the proposed test reproduces its stored decisions, and then applies the bootstrap band. All random-number seeds are fixed in the design files of each package.

## Which script does what?

| Script | Responsibility |
|---|---|
| [`run_simulations.R`](run_simulations.R) | Selects `smoke` or `full`, validates each package, runs stages 1–7 and collects their summaries under `results/<mode>/`. |
| [`run_slurm.sh`](run_slurm.sh) | Runs the seven full stages as a Slurm array, one stage at a time. |
| [`run_data_analysis.R`](run_data_analysis.R) | Checks the data files and runs the wage application. |
| [`reproduce_figures.R`](reproduce_figures.R) | Reads completed results, from `paper_results/` or `results/full/`, and writes the paper's figures and tables to `publication/`. It does not simulate. |

Each package in `simulation/` has a `run_*.R` driver, an `R/` folder with the methods and data generation, a `tests/validate_package.R` script that checks the code before every run, and a `workflow/` folder that collects results. The drivers checkpoint each chunk of replications, so an interrupted run resumes when the same command is repeated.

### Paper displays and their scripts

| Display in the paper | Script | Input |
|---|---|---|
| Figure 1 (motivating example) | `reporting/make_fig_motivation.R` | exact densities; rates from stages 2 and 7 |
| Figure 2 (transport diagram) | none; a drawing, not computed | |
| Figure 3 (population changes) | `reporting/redraw_supplement_figures.R` | exact densities of the design |
| Figure 4 (power at `t = 0.5`) | `reporting/redraw_supplement_figures.R` | stage 1 |
| Table 1 (additive and nonlinear transport) | `reporting/make_tables.R` | stage 2 |
| Figure 5 (skewness across intensities) | `reporting/redraw_skewness_intensity.R` | stage 1 |
| Figure 6 (wage null distribution and separation) | `data_analysis/wage_checks.R` | wage application |
| Table F.1 (transport check and bootstrap band) | `reporting/make_tables.R` | stages 2 and 7 |
| Table F.2 (pooled null rejection) | `reporting/make_tables.R` | stage 1 |
| Figure F.1 (power with `rho = 0.99`, `m = 6n`) | `reporting/redraw_supplement_figures.R` | stage 1 |
| Table F.3 (whole-line statistics) | `reporting/make_tables.R` | stages 1 and 3 |
| Table G.1 (ownership by state) | `data_analysis/run_application.R` | wage application |
| Simulation numbers quoted in Section 4 and Appendix F | `reporting/make_tables.R` (written to `simulation_numbers.txt`) | stages 1–7 |
| Wage numbers quoted in Section 5 | `data_analysis/wage_checks.R` | wage application |
| Wage interval and witness band (Section 5, Appendix G.2) | `data_analysis/run_effect_size.R` (copies in `paper_results/wage_application/effect_size_*.csv`) | wage application |

## Steps to reproduce the full outcome

### 1. Obtain the code and prepare R

```bash
git clone https://github.com/Satarupa3671/causal_OT_treatment_heterogeneity_test.git
cd causal_OT_treatment_heterogeneity_test
```

The code needs R (version 4.4.2 was used for the paper) and the packages ggplot2, data.table, patchwork and foreign. No script installs packages. On HiPerGator, load R first and install the packages once with the same R that the batch jobs use:

```bash
module load R
Rscript --vanilla -e 'install.packages(c("ggplot2", "data.table", "patchwork", "foreign"), repos = "https://cloud.r-project.org")'
```

### 2. Run the smoke check

```bash
SIM_CORES=2 Rscript --vanilla run_simulations.R smoke
```

This validates the four packages and runs stages 1–5 with small samples (n = 40) and a few replications, writing to `results/smoke/`. Stages 6 and 7 read the full output of earlier stages (stage 6 that of stage 1; stage 7 that of stages 1, 2, 4 and 6), so the smoke run skips them with a message. A successful run prints `Finished stage 1.` through `Finished stage 5.` and exits with status zero. The smoke rejection frequencies are software checks, not estimates of size or power.

### 3. Run the seven full stages

On Slurm:

```bash
sbatch run_slurm.sh
```

The launcher requests 40 CPUs, 160 GB and two days per array task and runs one task at a time (`--array=1-7%1`), because stages 6 and 7 read the output of earlier stages. Add the account and partition options of your site; `R_MODULE` selects a different R module. To run one stage, for example stage 3:

```bash
sbatch --array=3 run_slurm.sh
```

Measured CPU time of the paper runs:

| Stage | CPU hours | Wall time on 40 cores |
|---|---|---|
| 1 | 51 | about 1.5 hours |
| 2 | 3 | under 10 minutes |
| 3 | 417 | about 11 hours |
| 4 | 117 | about 3 hours |
| 5 | 39 | about 1 hour |
| 6, 7 | under 5 | under 30 minutes |

Without Slurm, on a machine with enough cores:

```bash
SIM_CORES=40 Rscript --vanilla run_simulations.R full
SIM_CORES=40 Rscript --vanilla run_simulations.R full 3     # one stage only
```

Stage 7 runs the band for the eight settings of Table F.1. The package can also apply the band to the main study and to `rho = 0.999`; set `BOOT_STUDIES=r2,confirm,rho999` to include them. These two runs are not reported in the paper.

### 4. Confirm completion and resume

Each stage ends with `Finished stage N.`; Slurm logs are `cic_JOBID_STAGE.log` and `.err`. Every package writes `summary.csv` with the completed and failed replications of each setting, and `failures.csv`, which is empty for the paper runs. To resume an interrupted stage, submit the same stage again; finished chunks are kept.

### 5. Build the figures and tables

```bash
Rscript --vanilla reproduce_figures.R results/full
```

Without an argument, the script reads the stored summaries in `paper_results/` instead.

### 6. Run the wage application

Place the data files as described in [`data_analysis/data/README.md`](data_analysis/data/README.md), then run

```bash
Rscript --vanilla run_data_analysis.R
```

The application takes a few seconds. It computes the proposed test for the starting wages of franchise-owned (control) and company-owned (treated) restaurants, the difference-in-differences comparison and the sensitivity analyses, and writes Figure 6 to `data_analysis/figures/`. Run `reproduce_figures.R` afterwards to copy Figure 6 into `publication/figures/`.

## Where to find the results

| Output | Location |
|---|---|
| full simulation results | `results/full/<stage>/` |
| smoke results | `results/smoke/<stage>/` |
| paper figures and tables | `publication/figures/`, `publication/tables/` |
| list of displays and files | `publication/display_index.csv` |
| wage application | `data_analysis/results/`, `data_analysis/results/checks/`, `data_analysis/figures/` |

`paper_results/` holds the summary files of the runs reported in the paper: rejection frequencies, paired differences and design files for each stage, and the aggregate wage results. It contains no replicate-level simulation output beyond the bootstrap-band decisions of stage 7, and nothing at the level of individual restaurants.

## Saved smoke examples and reproducibility

`smoke_outputs/` contains selected summaries of a smoke run, the figures and tables built from `paper_results/`, and `sessionInfo.txt` from the machine that produced them. Rebuilding from `paper_results/` reproduces Figures 1, 3, 4, 5 and F.1 pixel for pixel and Tables 1, F.1, F.2 and F.3 to the four digits printed in the paper. With the data files in place, `run_data_analysis.R` reproduces Figure 6 and the wage numbers of Section 5 exactly.

The simulations fix all seeds and use one numerical thread per worker, so a full run with the same R version gives the same summaries. A different R version or BLAS library can change the last digits of some kernel computations.
