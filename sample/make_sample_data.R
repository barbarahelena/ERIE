# =============================================================================
# make_sample_data.R - synthetic sample dataset in the tidy format that scripts 02-05 read.
# 10 made-up subjects (5 per diet arm), two visits each, 12C and 13C6 curves at the ERIE sampling times.
# Curves come from the model in scripts/assets/pk_equations.R with parameters near the ERIE fits, plus noise.
# The high-fructose arm gets a 30% higher ka at the intervention visit, so the diet summaries have something to show.
# No real subject's data are used. Run from the repository root: pixi run sample-data
# Output (sample/data/): erie_concentrations.csv, erie_covariates.csv, erie_constants.csv
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(readr); library(purrr) })
source("scripts/assets/pk_equations.R")

OUT_DIR <- "sample/data"; dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
set.seed(2026)

N_SUBJ   <- 10
TIMES    <- c(0, 30, 60, 90, 120, 150, 180, 240, 360)   # min, as in ERIE
MW_12C   <- 180.16; MW_13C6 <- 186.11                    # g/mol
DOSE_13C6_MG <- 120
SD_12C   <- 4.3     # mg/L, median residual SD of the ERIE 12C fits
SD_13C6  <- 0.014   # mg/L, median residual SD of the ERIE 13C6 fits

constants <- tribble(
  ~constant,                ~value,                        ~unit,
  "tracer_13C6_dose_mg",    DOSE_13C6_MG,                  "mg",
  "tracer_13C6_dose_umol",  DOSE_13C6_MG / MW_13C6 * 1000, "umol",
  "MW_13C6",                MW_13C6,                       "g/mol",
  "MW_12C",                 MW_12C,                        "g/mol",
  "dose_12C_per_kg",        1000,                          "mg/kg"
)

subjects <- tibble(
  subject_id = sprintf("SM%02d", seq_len(N_SUBJ)),
  diet       = rep(c("low_fructose", "high_fructose"), length.out = N_SUBJ),
  sex        = sample(c("Male", "Female"), N_SUBJ, replace = TRUE),
  age_years  = round(runif(N_SUBJ, 48, 70)),
  height_cm  = round(rnorm(N_SUBJ, 175, 9)),
  bw0        = round(rnorm(N_SUBJ, 88, 14)),
  ecw0       = round(rnorm(N_SUBJ, 20, 3.5), 2),
  kel        = 0.025 * exp(rnorm(N_SUBJ, 0, 0.25)),   # one kel per subject, as the model assumes
  fasting    = runif(N_SUBJ, 10, 35)                   # fasting 12C, umol/L
)

covariates <- subjects %>%
  crossing(visit = c("baseline", "intervention")) %>%
  mutate(bw_kg = round(bw0 + if_else(visit == "intervention", rnorm(n(), 0, 1), 0), 1),
         ecw_l = round(ecw0 + if_else(visit == "intervention", rnorm(n(), 0, 0.5), 0), 2),
         ecw_source = "measured", vd_L = ecw_l,
         dose_12C_mg = 1000 * bw_kg,
         dose_13C6_umol = DOSE_13C6_MG / MW_13C6 * 1000, dose_13C6_mg = DOSE_13C6_MG)

# Per visit: ka, F and the wave structure. two_wave visits get a lagged second dose fraction.
truth <- covariates %>%
  mutate(ka        = 0.028 * exp(rnorm(n(), 0, 0.25)) * if_else(diet == "high_fructose" & visit == "intervention", 1.3, 1),
         F         = 0.07 * exp(rnorm(n(), 0, 0.3)),
         F_13C6    = F * exp(rnorm(n(), 0, 0.2)),
         two_wave  = runif(n()) < 0.6,
         f_delayed = if_else(two_wave, runif(n(), 0.2, 0.45), 0),
         t_lag     = if_else(two_wave, runif(n(), 50, 100), 0))

curve_mgL <- function(ka, kel, F, dose, Vd, f_delayed, t_lag) {
  bolus <- function(tt, dose) bateman_conc(tt, ka, kel, F, dose, Vd)
  simulate_lagged_dose(bolus, TIMES, dose, f_delayed, t_lag)
}

concentrations <- truth %>%
  mutate(c12 = pmap(list(ka, kel, F, dose_12C_mg, vd_L, f_delayed, t_lag), curve_mgL),
         c13 = pmap(list(ka, kel, F_13C6, dose_13C6_mg, vd_L, f_delayed, t_lag), curve_mgL)) %>%
  select(subject_id, visit, fasting, c12, c13) %>%
  unnest(c(c12, c13)) %>%
  mutate(time_min = rep(TIMES, n() / length(TIMES)),
         `12C`  = pmax(fasting + (c12 + rnorm(n(), 0, SD_12C)) * 1000 / MW_12C, 0),
         `13C6` = if_else(time_min == 0, 0, pmax((c13 + rnorm(n(), 0, SD_13C6)) * 1000 / MW_13C6, 0))) %>%
  select(subject_id, visit, time_min, `12C`, `13C6`) %>%
  pivot_longer(c(`12C`, `13C6`), names_to = "isotope", values_to = "conc_umol_L") %>%
  mutate(conc_umol_L = signif(conc_umol_L, 6)) %>%
  select(subject_id, visit, isotope, time_min, conc_umol_L) %>%
  arrange(subject_id, visit, isotope, time_min)

write_csv(concentrations, file.path(OUT_DIR, "erie_concentrations.csv"))
write_csv(covariates %>% select(subject_id, visit, bw_kg, sex, age_years, diet, height_cm, ecw_l, ecw_source,
                                vd_L, dose_12C_mg, dose_13C6_umol, dose_13C6_mg),
          file.path(OUT_DIR, "erie_covariates.csv"))
write_csv(constants, file.path(OUT_DIR, "erie_constants.csv"))
cat("Wrote", nrow(concentrations), "concentrations for", N_SUBJ, "subjects to", OUT_DIR, "\n")
