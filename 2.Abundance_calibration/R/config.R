# Shared settings. Scripts are run from the 2.Abundance_calibration folder:
#   Rscript R/01_extract.R  (needs the full SeaFlow stat table, see README)
#   Rscript R/02_bead_location.R
#   Rscript R/03_influx_free.R
#   Rscript R/04_hot_laser.R
#   Rscript -e 'rmarkdown::render("README.Rmd")'
suppressPackageStartupMessages(library(data.table))

# Full SeaFlow stat table (one row per 3-min file x population x bead strategy).
# Too large for the repository; set SEAFLOW_STAT to its location if it is not in
# the default (git-ignored) data folder at the root of the repository.
SEAFLOW_STAT <- Sys.getenv("SEAFLOW_STAT",
  "../seaflow-virtualcore-data/hourly-filtering-results/2026-12-04/seaflow-stat.parquet")

DATA    <- "data"            # small inputs, committed
DERIVED <- "data/derived"    # compact tables extracted from the stat table, committed
OUT     <- "output"          # results
FIG     <- "figures"

FP_OLD <- "orig"             # fixed bead location (one per cruise)
FP_NEW <- "smoothed_7h"      # time-varying bead location, 7-h smoothing

POPS    <- c("prochloro", "synecho", "picoeuk")
POP_LAB <- c(prochloro = "Prochlorococcus", synecho = "Synechococcus", picoeuk = "Picoeukaryotes")
POP_COL <- c(Prochlorococcus = "#2a78d6", Synechococcus = "#eb6834", Picoeukaryotes = "#1baf7a")
SER_COL <- c(`130` = "#2a78d6", `740` = "#eb6834", `751` = "#1baf7a", `989` = "#6250d6")

W_MIN       <- 30    # +/- minutes of SeaFlow around each Influx sample
MAX_DEPTH   <- 15    # m; SeaFlow samples the ~5 m underway intake
MAX_DIST_KM <- 5     # Influx sample within 5 km of the ship track
MIN_FILES   <- 3     # SeaFlow files needed in a matchup window
MIN_N       <- 3     # matchups for a cruise to enter the fit and the scoring
EXP_INST    <- c("130", "740")   # instruments with enough cruises to fit the OPP/EVT exponent

ALOHA   <- c(lat = 22.75, lon = -158)
R_ALOHA <- 15        # km

dist_km <- function(lat, lon, lat0 = ALOHA[["lat"]], lon0 = ALOHA[["lon"]]) {
  r <- pi / 180
  6371 * acos(pmin(1, sin(lat * r) * sin(lat0 * r) + cos(lat * r) * cos(lat0 * r) * cos((lon - lon0) * r)))
}
for (d in c(DERIVED, OUT, FIG)) dir.create(d, showWarnings = FALSE, recursive = TRUE)
