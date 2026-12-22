# =============================================================================
# paths.R - where scripts 02-05 read the tidy data and write their results.
# ERIE_DATA_DIR and ERIE_RESULTS_DIR override the defaults; `pixi run sample` points them at sample/.
# =============================================================================
DATA_DIR    <- Sys.getenv("ERIE_DATA_DIR", unset = "data/processed")
RESULTS_DIR <- Sys.getenv("ERIE_RESULTS_DIR", unset = "results")
