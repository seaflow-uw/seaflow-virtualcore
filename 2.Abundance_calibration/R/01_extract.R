# =============================================================================
# 01_extract.R
# Reduce the full SeaFlow stat table to the compact tables used by the analysis
# (fixed bead location "orig" and time-varying "smoothed_7h" only).
#
# Input : SEAFLOW_STAT (see config.R), data/influx-cruise.parquet,
#         data/abundance-calibration-popcycle-old.csv (instrument of non-matchup cruises)
# Output: data/derived/cruises.csv    one row per cruise
#         data/derived/matchups.csv   one row per Influx sample x population x bead strategy
#         data/derived/beads.csv      bead diameter stability per cruise x bead strategy
#         data/derived/hot_aloha.csv.gz  smoothed_7h files at Station ALOHA on HOT cruises
# =============================================================================
source("R/config.R")
suppressPackageStartupMessages(library(arrow))
if (!file.exists(SEAFLOW_STAT)) stop("SeaFlow stat table not found: ", SEAFLOW_STAT, " (set SEAFLOW_STAT)")

# ---- SeaFlow files ------------------------------------------------------------------
sf <- as.data.table(open_dataset(SEAFLOW_STAT) |>
  dplyr::filter(fp_set %in% c(FP_OLD, FP_NEW)) |>
  dplyr::select(cruise, fp_set, time, pop, n_count, abundance, opp_evt_ratio, diam_mid_med, lat, lon) |>
  dplyr::collect())
sf[, `:=`(cruise = as.character(cruise), fp_set = as.character(fp_set), pop = as.character(pop))]

# popcycle's stat table gives abundance = n / (OPP/EVT_cruise * volume) for every population
# except Prochlorococcus (n / (OPP/EVT_file * volume)). The median over populations of
# n / (abundance * OPP/EVT_file) is therefore vol = volume * OPP/EVT_cruise / OPP/EVT_file, and
# vc_file * vol = volume * OPP/EVT_cruise: the SeaFlow abundance used throughout the analysis is
# n / (OPP/EVT_cruise * volume) for all populations (the cruise-median virtual core).
vol <- sf[n_count > 0 & abundance > 0, .(vol = median(n_count / (abundance * opp_evt_ratio))), by = .(cruise, time)]
sf <- vol[sf, on = .(cruise, time)][is.finite(vol)]
sf[, vc_file := opp_evt_ratio]                                   # per-file OPP/EVT ratio
sf[, vc_cruise := median(unique(.SD, by = "time")$vc_file), by = .(cruise, fp_set)]

# ---- instrument -----------------------------------------------------------------------
ic  <- as.data.table(read_parquet(file.path(DATA, "influx-cruise.parquet")))
old <- fread(file.path(DATA, "abundance-calibration-popcycle-old.csv"))
inst <- unique(rbind(unique(ic[!is.na(cruise), .(cruise, serial = as.character(serial))]),
                     unique(old[, .(cruise, serial = as.character(inst))])))[!duplicated(cruise)]

# ---- cruises --------------------------------------------------------------------------
files <- unique(sf[, .(cruise, fp_set, time, vol, vc_file, vc_cruise)])
cr <- dcast(files[, .(n_files = .N, vc_cruise = vc_cruise[1], date = median(time)), by = .(cruise, fp_set)],
            cruise ~ fp_set, value.var = c("n_files", "vc_cruise", "date"))
setnames(cr, gsub(FP_NEW, "new", gsub(FP_OLD, "old", names(cr))))
cr <- merge(cr, inst, by = "cruise", all.x = TRUE)
cr[, `:=`(date = as.numeric(date_new) / 86400 / 365.25 + 1970, date_new = NULL, date_old = NULL)]
fwrite(cr, file.path(DERIVED, "cruises.csv"))

# ---- beads ----------------------------------------------------------------------------
bd <- sf[pop == "beads" & n_count > 0,
         .(bead_diam_med = median(diam_mid_med, na.rm = TRUE),
           bead_diam_rcv = mad(diam_mid_med, na.rm = TRUE) / median(diam_mid_med, na.rm = TRUE)),
         by = .(cruise, fp_set)]
fwrite(bd, file.path(DERIVED, "beads.csv"))

# ---- Influx matchups ------------------------------------------------------------------
inf <- ic[!is.na(cruise) & depth <= MAX_DEPTH & dist_km <= MAX_DIST_KM,
          .(sample_id = paste(influx_sample, cruise, sep = "_"), cruise, serial = as.character(serial), time,
            prochloro_abund = abundance_prochloro, synecho_abund = abundance_synecho, picoeuk_abund = abundance_picoeuk,
            prochloro_diam = diameter_prochloro, synecho_diam = diameter_synecho, picoeuk_diam = diameter_picoeuk)]
inf <- melt(inf, measure.vars = measure(pop, value.name, pattern = "^(.*)_(abund|diam)$"))
setnames(inf, c("abund", "diam"), c("inf_abund", "inf_diam"))
inf[, `:=`(lo = time - W_MIN * 60, hi = time + W_MIN * 60)]
sp <- sf[pop %in% POPS, .(cruise, fp_set, pop, t1 = time, t2 = time, n_count, vol, vc_file, vc_cruise, diam_mid_med)]
mu <- sp[inf, on = .(cruise, pop, t1 >= lo, t2 <= hi), nomatch = 0, allow.cartesian = TRUE,
         .(sample_id, cruise, serial, pop, fp_set, time = i.time, inf_abund, inf_diam,
           n_count, vol, vc_file, vc_cruise, diam_mid_med)]
mu <- mu[, .(n_files = .N, n_cells = sum(n_count),
             sf_abund = sum(n_count) / sum(vc_file * vol),
             sf_diam = if (sum(n_count) > 0) weighted.mean(diam_mid_med, n_count, na.rm = TRUE) else NA_real_,
             oe_window = sum(vc_file * vol) / sum(vol), vc_cruise = vc_cruise[1]),
         by = .(sample_id, cruise, serial, pop, fp_set, time, inf_abund, inf_diam)]
fwrite(mu, file.path(DERIVED, "matchups.csv"))

# ---- HOT cruises at Station ALOHA (for the laser correction) ------------------------------
hot <- sf[fp_set == FP_NEW & grepl("^HOT", cruise) & pop %in% POPS & !is.na(lat)]
hot <- hot[dist_km(lat, lon) < R_ALOHA, .(cruise, time, pop, n_count, vol, vc_file, vc_cruise)]
fwrite(hot, file.path(DERIVED, "hot_aloha.csv.gz"))

cat("cruises:", nrow(cr), " matchup rows:", nrow(mu), " HOT ALOHA rows:", nrow(hot), "\n")
