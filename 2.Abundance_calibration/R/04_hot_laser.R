# =============================================================================
# 04_hot_laser.R
# HOT cruises 2017-2021 (instrument 740): the laser was failing, so the dim
# surface Prochlorococcus at Station ALOHA fell partly below detection. These
# cruises are calibrated against the HOT program's own Influx record (HOT_raw.csv,
# one surface sample per cruise at ALOHA) on top of the Influx-free rule.
#
#   1. SeaFlow at ALOHA (< 15 km) during the HOT_raw station window, corrected as in
#      production (smoothed_7h, cruise-median VC, OPP/EVT exponent b); ALOHA files within
#      +/- 36 h when the window holds < 10 files
#   2. residual from the Influx-free rule, r = log10(SeaFlow/HOT_raw) - B_model
#   3. Syn and picoeukaryotes are unaffected by the laser: their mean residual is what
#      the three populations share (the single sample, volume, station), so the
#      laser deficit is D = r_pro - mean(r_syn, r_euk)
#   4. per-cruise D (HOT_raw and on-cruise Influx averaged), shrunk toward the HOT
#      median; the HOT median for cruises without a usable match
#   5. Prochlorococcus on HOT cruises: B = B_model + D
#
# Input : data/HOT_raw.csv, data/derived/hot_aloha.csv.gz, output/influx_free.rds
# Output: output/hot_laser.rds, output/abundance-calibration.csv (all cruises),
#         output/hot-laser.csv (HOT range and median deficit, for HOT cruises not in the table)
# =============================================================================
source("R/config.R")
MIN_W   <- 10      # files needed in the station window
WIDEN_H <- 36      # otherwise ALOHA files within +/- 36 h
MAX_REF <- 0.5     # Syn and picoeukaryote residuals must agree within this (log10)

X <- readRDS(file.path(OUT, "influx_free.rds"))
b740 <- X$b[grepl(" 740$", grp), .(pop = sub(" .*", "", grp), b)]
model <- X$final[, .(cruise, pop, B_model)]

# ---- HOT_raw (Influx, cells/mL; HST times) ----------------------------------------------
h <- fread(file.path(DATA, "HOT_raw.csv"), skip = 2, header = FALSE, fill = TRUE)[, 1:10]
setnames(h, c("crn", "date", "stime", "etime", "itype", "depth", "prochloro", "hbact", "synecho", "picoeuk"))
for (v in POPS) set(h, which(h[[v]] < 0), v, NA)
h[, `:=`(cruise = ifelse(crn == 294, "HOT-294", paste0("HOT", crn)),
         t0 = as.POSIXct(sprintf("%06d %04d", date, stime), format = "%y%m%d %H%M", tz = "UTC") + 10 * 3600,
         t1 = as.POSIXct(sprintf("%06d %04d", date, etime), format = "%y%m%d %H%M", tz = "UTC") + 10 * 3600)]
fl <- fread(file.path(DERIVED, "hot_aloha.csv.gz"))
h <- h[cruise %in% fl$cruise][!duplicated(cruise)]
hl <- melt(h[, .(cruise, prochloro, synecho, picoeuk)], id.vars = "cruise", variable.name = "pop",
           value.name = "hot", variable.factor = FALSE)[, hot := hot / 1000]          # cells/uL

# ---- SeaFlow in the station window ------------------------------------------------------
fl <- merge(fl, b740, by = "pop")[, n_adj := n_count / (vc_file / vc_cruise)^b]
fl <- merge(fl, h[, .(cruise, t0, t1)], by = "cruise")
win <- function(z, widen) {
  a <- z[time >= t0 - widen * 3600 & time <= t1 + widen * 3600]
  list(sf = sum(a$n_adj) / sum(a$vc_file * a$vol), n_files = uniqueN(a$time))
}
sf <- fl[, { a <- win(.SD, 0); w <- "station window"
             if (a$n_files < MIN_W) { a <- win(.SD, WIDEN_H); w <- sprintf("ALOHA +/- %d h", WIDEN_H) }
             c(a, window = w) }, by = .(cruise, pop)]

m <- merge(merge(sf, hl, by = c("cruise", "pop")), model, by = c("cruise", "pop"))
m[, r := log10(sf / hot) - B_model]
w <- dcast(m, cruise ~ pop, value.var = c("r", "n_files"))
setnames(w, gsub("prochloro", "pro", gsub("synecho", "syn", gsub("picoeuk", "euk", names(w)))))
w <- merge(w, m[pop == "synecho", .(cruise, window)], by = "cruise")
w[, `:=`(common = rowMeans(cbind(r_syn, r_euk), na.rm = TRUE))][, D := r_pro - common]
w[, usable := pmin(n_files_pro, n_files_syn, n_files_euk) >= MIN_W & !is.na(D) & abs(r_syn - r_euk) <= MAX_REF]

# same quantity from the on-cruise Influx matchups (independent check)
im <- merge(X$d[grepl("^HOT", cruise)], b740, by = "pop")[, .(B = median(lr - b * l_oer)), by = .(cruise, pop)]
im <- merge(im, model, by = c("cruise", "pop"))[, r := B - B_model]
wi <- dcast(im, cruise ~ pop, value.var = "r"); setnames(wi, c("cruise", "r_euk", "r_pro", "r_syn"))
wi[, D := r_pro - rowMeans(cbind(r_syn, r_euk), na.rm = TRUE)]
agree <- merge(w[usable == TRUE, .(cruise, D_hotraw = D)], wi[, .(cruise, D_influx = D)], by = "cruise")

# ---- per-cruise deficit, shrunk toward the HOT median ---------------------------------------
# one-sample error of D from the spread of r_syn - r_euk (both unaffected by the laser)
sigma <- mad(w[usable == TRUE, r_syn - r_euk]) / sqrt(2) * sqrt(1.5)
est <- rbind(w[usable == TRUE, .(cruise, D)], wi[!is.na(D), .(cruise, D)])
k_c <- est[, .(k = .N, D_obs = mean(D)), by = cruise]
D_hot <- median(k_c$D_obs)
tau2 <- max(0, mad(k_c$D_obs)^2 - mean(sigma^2 / k_c$k))
k_c[, `:=`(D_est = D_hot + tau2 / (tau2 + sigma^2 / k) * (D_obs - D_hot), D_se = sqrt(1 / (1 / tau2 + k / sigma^2)))]
hd <- X$final[pop == "prochloro", .(cruise, date)]
k_c <- merge(k_c, hd, by = "cruise")[order(date)]
k_c[, `:=`(loo_const = sapply(seq_len(.N), function(i) median(D_obs[-i])),
           loo_near  = sapply(seq_len(.N), function(i) D_obs[setdiff(order(abs(date - date[i])), i)[1]]))]
loo <- k_c[, .(one_hot_factor = mean(abs(D_obs - loo_const)), nearest_hot_cruise = mean(abs(D_obs - loo_near)),
               expected_per_cruise = sqrt(mean(sigma^2 / k)),
               expected_one_factor = sqrt(max(0, mean((D_obs - loo_const)^2) - mean(sigma^2 / k))))]

# non-HOT 740 cruises: the same deficit from their own Influx matchups (should be ~0)
o7 <- merge(X$cruise_offsets[serial == "740" & !grepl("^HOT", cruise) & n >= MIN_N], model, by = c("cruise", "pop"))
o7 <- dcast(o7[, r := B - B_model], cruise + date ~ pop, value.var = "r")
o7[, D := prochloro - rowMeans(cbind(synecho, picoeuk))]

hot_all <- X$final[grepl("^HOT", cruise) & pop == "prochloro", .(cruise, date, B_model)]
hot_all <- merge(hot_all, k_c[, .(cruise, k, D_obs, D_est, D_se)], by = "cruise", all.x = TRUE)
hot_all[, `:=`(how = fifelse(is.na(D_est), "HOT median (no usable match)", "per cruise"),
               D = fifelse(is.na(D_est), D_hot, D_est),
               D_se = fifelse(is.na(D_se), sqrt(tau2 + var(k_c$D_obs) / nrow(k_c)), D_se))]
hot_all[, factor := 10^-(B_model + D)]
hot_all <- merge(hot_all, w[, .(cruise, files_at_aloha = n_files_pro)], by = "cruise", all.x = TRUE)[order(date)]

# ---- final calibration table: every cruise x population -------------------------------------
fin <- merge(X$final, hot_all[, .(cruise, pop = "prochloro", hot_laser_D = D, how)], by = c("cruise", "pop"), all.x = TRUE)
fin[is.na(hot_laser_D), `:=`(hot_laser_D = 0, how = "")]
fin[, B := B_model + hot_laser_D]
ex <- fin[, .(cruise, inst = serial, pop, log10_oe_cruise = round(l_oe_c, 3), B_model = round(B_model, 3),
              hot_laser_D = round(hot_laser_D, 3), B = round(B, 3), a = round(10^-B, 3),
              oe_outside_fitted_range = oe_outside, n_influx_matchups = n_influx, hot_laser = how)]
setorder(ex, cruise, pop)
fwrite(ex, file.path(OUT, "abundance-calibration.csv"))

# HOT cruises of the laser period that are not in the table get the HOT median deficit
hot_n <- as.integer(sub("^HOT-?", "", hot_all$cruise))
fwrite(data.table(pop = "prochloro", inst = "740", first_hot = min(hot_n), last_hot = max(hot_n),
                  D = round(D_hot, 3)), file.path(OUT, "hot-laser.csv"))

saveRDS(list(w = w, wi = wi, agree = agree, k_c = k_c, sigma = sigma, tau = sqrt(tau2), D_hot = D_hot,
             loo = loo, other740 = o7, hot_all = hot_all, final = fin),
        file.path(OUT, "hot_laser.rds"))
print(w[, .(cruise, window, n = n_files_pro, usable, r_pro, r_syn, r_euk, D)], digits = 2)
print(agree, digits = 2); print(loo, digits = 3); print(o7, digits = 2)
cat("sigma", sigma, " tau", sqrt(tau2), " D_hot", D_hot, "\n")
print(hot_all[, .(cruise, how, D = round(D, 2), factor = round(factor, 2))])
