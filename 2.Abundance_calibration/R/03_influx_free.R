# =============================================================================
# 03_influx_free.R
# Abundance correction that needs no Influx sample from the cruise.
#
#   corrected = SeaFlow / 10^B / (OPP/EVT_file / OPP/EVT_cruise)^b
#
#   b : within-cruise OPP/EVT exponent, per population (instruments 130 and 740;
#       b = 0 for instruments with too few cruises)
#   B : cruise offset predicted from the cruise-median OPP/EVT ratio
#       (Prochlorococcus, picoeukaryotes) or a constant (Synechococcus),
#       fitted once on all matchup cruises, one vote per cruise
#
# Validated leave-one-cruise-out against the alternatives (no correction,
# population x instrument factor, the old fallback = nearest cruise's offset) and
# against per-cruise calibration with k Influx samples (the old method).
#
# Input : data/derived/matchups.csv, data/derived/cruises.csv,
#         data/abundance-calibration-popcycle-old.csv
# Output: output/influx_free.rds, output/opp-evt-exponent.csv,
#         output/abundance-calibration-model.csv (B for cruises not in the calibration table)
# =============================================================================
source("R/config.R")
set.seed(7)

cr <- fread(file.path(DERIVED, "cruises.csv"), colClasses = list(character = "serial"))
cr[, l_oe_c := log10(vc_cruise_new)]
old <- fread(file.path(DATA, "abundance-calibration-popcycle-old.csv"))

# ---- matchups (time-varying beads, cruise-median VC; see 01_extract.R) ---------------
d <- fread(file.path(DERIVED, "matchups.csv"), colClasses = list(character = "serial"))[
  fp_set == FP_NEW & n_files >= MIN_FILES & sf_abund > 0 & inf_abund > 0]
d[, `:=`(lr = log10(sf_abund / inf_abund), l_oer = log10(oe_window / vc_cruise))]
d <- merge(d, cr[, .(cruise, l_oe_c, date)], by = "cruise")
d[, grp := ifelse(serial %in% EXP_INST, paste(pop, serial), "none")]
d[, n := .N, by = .(cruise, pop)]

# ---- within-cruise exponent b ------------------------------------------------------
fit_b <- function(tr) {
  tr <- copy(tr)[grp != "none"]
  tr[, `:=`(y = lr - median(lr), x = l_oer - median(l_oer)), by = .(cruise, pop)]
  tr[, .(b = coef(MASS::rlm(y ~ 0 + x, maxit = 100))[1]), by = grp]
}
apply_b <- function(te, bt) {
  te <- merge(te, bt, by = "grp", all.x = TRUE)
  te[is.na(b), b := 0][, lr_w := lr - b * l_oer]
}
cruise_tab <- function(x) x[, .(B = median(lr_w), n = .N, serial = serial[1], l_oe_c = l_oe_c[1], date = date[1]),
                            by = .(cruise, pop)]

# ---- cruise-level models -------------------------------------------------------------
REC_BY_POP <- c(prochloro = "OPP/EVT", synecho = "constant", picoeuk = "OPP/EVT")
oe_model <- function(tr, te) {            # cruise OPP/EVT clamped to the fitted range
  m <- MASS::rlm(B ~ l_oe_c, tr, maxit = 100)
  predict(m, data.frame(l_oe_c = pmin(pmax(te$l_oe_c, min(tr$l_oe_c)), max(tr$l_oe_c))))
}
inst_model <- function(tr, te) {          # instrument median (>= 3 cruises), else overall median
  im <- tr[, .(m = median(B), k = .N), by = serial][k >= 3]
  ifelse(te$serial %in% im$serial, im$m[match(te$serial, im$serial)], median(tr$B))
}
nearest <- function(tr, te) sapply(seq_len(nrow(te)), function(i) {
  s <- tr[serial == te$serial[i]]; if (!nrow(s)) s <- tr
  s$B[which.min(abs(s$date - te$date[i]))]
})
MODELS <- list(
  `No correction`                     = function(tr, te) rep(0, nrow(te)),
  `Old fallback: nearest cruise`      = nearest,
  `Population x instrument factor`    = inst_model,
  `Influx-free rule`                  = function(tr, te)
    if (REC_BY_POP[tr$pop[1]] == "OPP/EVT") oe_model(tr, te) else rep(median(tr$B), nrow(te)))
REC <- "Influx-free rule"

# ---- leave-one-cruise-out ------------------------------------------------------------------
fit_set <- d[n >= MIN_N]
loco <- rbindlist(lapply(unique(fit_set$cruise), function(cc) {
  tr <- fit_set[cruise != cc]; te <- d[cruise == cc]
  bt <- fit_b(tr)
  trw <- cruise_tab(apply_b(tr, bt)); tew <- cruise_tab(apply_b(te, bt))
  rbindlist(lapply(POPS, function(p) {
    a <- trw[pop == p]; b <- tew[pop == p]
    if (!nrow(b)) return(NULL)
    rbindlist(lapply(names(MODELS), function(mn)
      data.table(cruise = cc, pop = p, model = mn, serial = b$serial, n = b$n, B = b$B, pred = MODELS[[mn]](a, b))))
  }))
}))[n >= MIN_N]
loco[, err := B - pred]
loco_tab <- loco[, .(mean_abs = mean(abs(err)), median_abs = median(abs(err)), rms = sqrt(mean(err^2)),
                     within_25pct = mean(abs(err) <= log10(1.25)), n_cruises = .N), by = .(model, pop)]

# ---- per-cruise calibration from k Influx samples (the old method) ----------------------------
bt_all <- fit_b(fit_set)
lw_all <- apply_b(d, bt_all)
setorder(lw_all, cruise, pop, time)
KS <- c(1, 2, 3, 5, 10, 20)
kcal <- rbindlist(lapply(split(lw_all[n >= 25], by = c("cruise", "pop")), function(z) {
  y <- z$lr_w; N <- length(y)
  rbindlist(lapply(KS[KS < N - 4], function(k) {
    rnd <- replicate(400, { i <- sample.int(N, k); abs(median(y[-i]) - median(y[i])) })
    blk <- sapply(seq_len(N - k + 1), function(s) { i <- s:(s + k - 1); abs(median(y[-i]) - median(y[i])) })
    data.table(cruise = z$cruise[1], pop = z$pop[1], k = k, random = mean(rnd), block = mean(blk))
  }))
}))
kcal_tab <- kcal[, .(random = mean(random), block = mean(block), n_cruises = .N), by = .(pop, k)]

# ---- final fit and offsets for every cruise ---------------------------------------------------
cw_all <- cruise_tab(apply_b(fit_set, bt_all))
oe_rng <- range(cw_all$l_oe_c)
cov_all <- CJ(cruise = cr[!is.na(serial)]$cruise, pop = POPS)
cov_all <- merge(cov_all, cr[, .(cruise, serial, l_oe_c, date)], by = "cruise")
final <- rbindlist(lapply(POPS, function(p) {
  b <- cov_all[pop == p]
  b[, B_model := MODELS[[REC]](cw_all[pop == p], b)]
}))
final[, oe_outside := l_oe_c < oe_rng[1] | l_oe_c > oe_rng[2]]
final <- merge(final, d[, .(n_influx = .N), by = .(cruise, pop)], by = c("cruise", "pop"), all.x = TRUE)
final[is.na(n_influx), n_influx := 0L]

coefs <- rbindlist(lapply(POPS, function(p) {
  tr <- cw_all[pop == p]
  if (REC_BY_POP[p] == "OPP/EVT") {
    sm <- summary(MASS::rlm(B ~ l_oe_c, tr, maxit = 100))$coef
    data.table(pop = p, form = "B = a + c * log10(cruise OPP/EVT)", a = sm[1, 1], c = sm[2, 1], c_se = sm[2, 2])
  } else data.table(pop = p, form = "B = a", a = median(tr$B), c = 0, c_se = NA_real_)
}))
unc <- loco[model == REC, .(rms = sqrt(mean(err^2))), by = pop]

bx <- bt_all[, .(pop = sub(" .*", "", grp), instrument = sub(".* ", "", grp), b = round(b, 3))]
fwrite(bx, file.path(OUT, "opp-evt-exponent.csv"))

# cruise-level model, for cruises without an entry in abundance-calibration.csv:
#   B = intercept + slope * log10(cruise OPP/EVT), log10(cruise OPP/EVT) clamped to [log10_oe_min, log10_oe_max]
mx <- merge(coefs[, .(pop, intercept = round(a, 4), slope = round(c, 4))],
            unc[, .(pop, rms_log10 = round(rms, 3))], by = "pop")
mx[, `:=`(log10_oe_min = round(oe_rng[1], 3), log10_oe_max = round(oe_rng[2], 3))]
fwrite(mx[, .(pop, intercept, slope, log10_oe_min, log10_oe_max, rms_log10)],
       file.path(OUT, "abundance-calibration-model.csv"))

saveRDS(list(d = d, loco = loco, loco_tab = loco_tab, kcal_tab = kcal_tab, b = bt_all, cruise_offsets = cw_all,
             final = final, coefs = coefs, unc = unc, oe_rng = oe_rng, rec = REC, min_n = MIN_N, old = old),
        file.path(OUT, "influx_free.rds"))

print(dcast(loco_tab, model ~ pop, value.var = c("mean_abs", "within_25pct")), digits = 3)
print(bt_all, digits = 3); print(coefs, digits = 3); print(unc, digits = 3)
print(dcast(kcal_tab, k ~ pop, value.var = c("random", "block")), digits = 3)
