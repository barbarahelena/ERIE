# ERIE fructose kinetics

Pharmacokinetic (PK) modeling of plasma fructose kinetics from the ERIE trial's fructose challenge tests (FCT).

## Installation

Dependencies are managed with [pixi](https://pixi.sh). Install pixi, clone the repository and create the environment:

```
curl -fsSL https://pixi.sh/install.sh | sh      # macOS and Linux; restart the shell afterwards
git clone https://github.com/barbarahelena/ERIE.git
cd ERIE
pixi install                                    # R and the packages below, from conda-forge
```

We ran the analysis on macOS (Apple silicon, `osx-arm64`). `pixi.toml` also lists `linux-64`, so the same environment installs on Linux.

Without pixi, install these versions (from `pixi.toml`) in any R setup:

| Software | Version |
|---|---|
| R | >= 4.5.3, < 4.6 |
| tidyverse | >= 2.0.0, < 3 |
| readxl | >= 1.5.0, < 2 |
| deSolve | >= 1.42, < 2 |
| ggthemes | >= 6.0.0, < 7 |
| ggpubr | >= 1.0.0, < 2 |
| nlme | >= 3.1, < 4 |

Then run the scripts with `Rscript` from the repository root, in the order of the tasks under "Running the pipeline".

## Sample dataset

The ERIE data are not public. `sample/data/` holds a synthetic dataset of 10 made-up subjects (5 per diet arm, two visits each, 12C and 13C6 curves at the ERIE sampling times), generated from the model with parameters near the ERIE fits. The high-fructose arm has a 30% higher `ka` at the intervention visit. To run scripts 02 to 05 on it:

```
pixi run sample                          # sample/data/ -> sample/results/
ERIE_N_CORES=4 pixi run sample           # the same on 4 cores
pixi run sample-data                     # regenerate sample/data/ (fixed seed, same files)
```

The sample run writes only to `sample/results/` and leaves `data/` and `results/` alone. Its output has the layout described under "Expected output".

The sample files are in the tidy format that `01_clean_data.R` writes, so they also show what your own data need to look like to skip step 01:

| File | Columns |
|---|---|
| `erie_concentrations.csv` | `subject_id`, `visit` (`baseline` or `intervention`), `isotope` (`12C` or `13C6`), `time_min`, `conc_umol_L` |
| `erie_covariates.csv` | one row per subject x visit: `bw_kg`, `sex`, `age_years`, `diet` (`low_fructose` or `high_fructose`), `height_cm`, `ecw_l`, `ecw_source`, `vd_L`, `dose_12C_mg`, `dose_13C6_umol`, `dose_13C6_mg` |
| `erie_constants.csv` | `constant`, `value`, `unit`: the 13C6 dose and the molecular weights of 12C and 13C6 fructose |

`ERIE_DATA_DIR` and `ERIE_RESULTS_DIR` set where scripts 02 to 05 read and write (defaults `data/processed` and `results`).

## Running the pipeline

The task names carry the number of their script:

```
pixi run 01-clean-data               # data/ -> data/processed/
pixi run 02-fit-shared-kel           # data/processed/ -> results/01_shared_kel/
pixi run 03-diet-summary-shared-kel  # results/01_shared_kel/ -> diet-arm plots and statistics
pixi run pipeline                    # 01, 02 and 03 in order
pixi run 04-fit-13C6                 # results/01_shared_kel/ -> results/03_13C6_fixed_rates/
pixi run 05-diet-summary-13C6        # results/03_13C6_fixed_rates/ -> diet-arm plots and statistics
pixi run sim-01-ka-kel-recovery      # simulations (01, 02 and 04 take hours; noise level from the 02 output)
pixi run sim-02-shared-kel
pixi run sim-03-plot                 # figure from the saved replicates of simulations 01 and 02
pixi run sim-04-structure-selection
pixi run sim-05-plot-structure-examples  # about 3 min
pixi run test-engine                 # regression tests for the assets
```

`01-clean-data`, `02-fit-shared-kel` and `04-fit-13C6` list their inputs and outputs in `pixi.toml`, so pixi skips them when their script, `scripts/assets/` and the files they read are unchanged and their outputs exist. Running 03, 05 or a simulation therefore reuses the existing fit and refits only after a change. The first run after a fresh checkout always runs them.

Two environment variables help while iterating:

```
ERIE_SIM_REPS=10 pixi run sim-01-ka-kel-recovery   # replicates per scenario (default 50 for 01, 20 for 04)
ERIE_N_CORES=4 pixi run 02-fit-shared-kel          # number of cores (default 1 for 02 and 04, all but two for the simulations)
```

### Run time

On one core of an Apple M4, the sample run takes about 13 minutes: 2 min for the 12C fit (02), 10 min for the 13C6 fit (04) and under a minute for the two summaries. Fit time grows with the number of curves, so the full ERIE dataset (33 completers) takes roughly three times as long. `ERIE_N_CORES` splits 02 and 04 over subjects or curves. The simulations take hours.

## Expected output

| Folder | Written by | Contents |
|---|---|---|
| `data/processed/` | 01 | `erie_concentrations.csv`, `erie_covariates.csv`, `erie_constants.csv` (tidy data) |
| `results/01_shared_kel/` | 02 | `visit_fits.csv` (stage 1, per subject x visit), `shared_kel_fits.csv` (stage 2, per subject: one `kel`, `ka` and `F` per visit, wave structure, R²), `shared_kel_wilcoxon.csv`, `plots_individual/` (one PDF per subject) |
| `results/01_shared_kel/diet_summary/` | 03 | diet-arm tables (`diet_parameter_*.csv`, `diet_curve_metrics_*.csv`, `diet_two_wave_*.csv`) with paired Wilcoxon and mixed-model tests, boxplots for `ka`, `F`, Cmax, Tmax, AUC, R² and `Vd`, and mean and median curves per arm |
| `results/03_13C6_fixed_rates/` | 04 | `fits_13C6.csv` (per subject x visit: the 13C6 mechanism, `F_13C6`, R² and the AIC of each candidate), `plots_individual/` (both isotopes at both visits) |
| `results/03_13C6_fixed_rates/diet_summary/` | 05 | diet-arm tables and boxplots for `F_13C6`, `F_13C6 / F_12C`, Cmax, Tmax and AUC, the mechanism count per arm (`diet_mechanism_rate.csv`) and mean and median curves |
| `results/02_diagnostics_ka_kel/` | simulations | recovery of `ka` and `kel` in simulated studies, and the structure-selection simulation |

Every column is described in `docs/pk-model.md`, "Output files".

## Project layout

Scripts are numbered in the order of the pipeline. Results sit in one folder per stage.

```
data/                         raw data (untouched by any script)
data/processed/               cleaned, tidy data (generated by 01_clean_data.R)
sample/
  data/                       synthetic sample dataset in the tidy format
  make_sample_data.R          generates sample/data/
  results/                    git-ignored: output of pixi run sample
scripts/
  01_clean_data.R             raw -> tidy data cleaning, ERIE-specific
  02_fit_shared_kel.R         12C fitted with one kel per subject across both visits (conditional on a stable kel), wave structure per visit included
  03_diet_summary_shared_kel.R   diet-arm tables and plots for the shared-kel fit
  04_fit_13C6.R               13C6 tracer fitted with ka and kel held at the shared-kel 12C estimates
  05_diet_summary_13C6.R      diet-arm tables and plots for the 13C6 fit
  simulations/
    01_ka_kel_recovery.R      simulation of the study design with each visit fitted alone
    02_shared_kel.R           the same simulation with a simplified (single-wave) shared-kel fit
    03_plot.R                 supplementary figure comparing 01 and 02
    04_structure_selection.R  the full 02 procedure on simulated single- and two-wave curves, comparing structure rules
    05_plot_structure_examples.R  example simulated curves for each outcome of the structure choice
  assets/                     code the numbered scripts load (see "Shared code" below)
results/                      git-ignored
  01_shared_kel/              output of 02 and 03
  02_diagnostics_ka_kel/      output of the simulations
  03_13C6_fixed_rates/        output of 04 and 05
docs/
  methods.md                  methods text for the manuscript
  pk-model.md                 model specification, rationale, caveats and output files
  problems-and-fixes.md       history of problems found and how each was fixed
```

### Raw inputs

`01_clean_data.R` reads these files from `data/` and writes `erie_concentrations.csv`, `erie_covariates.csv` and `erie_constants.csv` to `data/processed/`:

| File | Contents |
|---|---|
| `ERIE_fructose_12C.csv`, `ERIE_fructose_13C.csv` | plasma concentration-time data per isotope |
| `weight_height_data_ERIE.csv` | weight and height per visit |
| `ERIE_metadata_sex.csv`, `Age_df.csv` | sex and age |
| `ECW_ERIE.csv` | measured extracellular water per visit, used as `Vd` |
| `ERIE_Diets.xlsx` | diet arm per subject |
| `ERIE_constants.xlsx` | doses and molecular weights |

## Shared code

The numbered scripts read data, run a model and write tables and plots. The models and the code they share are in `scripts/assets/`. Each asset file loads the asset files it needs, so a script only loads the model it runs.

| File | Contents | Loaded by |
|---|---|---|
| `pk_equations.R` | PK equations: Bateman curve, lagged second dose, delayed release | the model files, 03, simulations 01 and 02, `sample/make_sample_data.R` |
| `optimizer.R` | `build_objective()`, `fit_multistart()`, starting seeds, penalty settings (`MIN_TMAX`, `CMAX_TOL`, ...), `r_squared()`, `aic_rss()` | the model files, simulations 01 and 02 |
| `curve_checks.R` | checks on the raw observations for a second wave or an onset lag | the model files |
| `model_12C.R` | the 12C model: bounds and settings, `fit_alone()` (stage 1), `fit_shared()` (stage 2) | 02, simulation 04 |
| `model_13C6.R` | the 13C6 model: bounds, `pred_13C6()`, `fit_13C6()` | 04, 05 |
| `stats.R` | linear mixed model for the diet summaries | 03, 05 |
| `paths.R` | `DATA_DIR` and `RESULTS_DIR`, from `ERIE_DATA_DIR` and `ERIE_RESULTS_DIR` | 02 to 05 |
| `theme_publication.R` | ggplot theme | scripts that plot |
| `tests.R` | regression tests for the files above | `pixi run test-engine` |

The shared-kel fit uses only `data/processed/` and runs in two stages: stage 1 fits each visit alone and chooses its structure (`single_wave` or `two_wave`), and stage 2 fits one `kel` per subject with that structure. `STRUCTURE_RULE` in `model_12C.R` sets how stage 1 chooses (`tail_limit`, the default; `gated`; `always_try`; see "Choosing between single_wave and two_wave" in `docs/pk-model.md`).

## License

MIT; see `LICENSE`.
