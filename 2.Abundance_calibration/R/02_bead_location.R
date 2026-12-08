# =============================================================================
# 02_bead_location.R
# Fixed (orig) vs time-varying bead location (smoothed_7h) for OPP filtering:
# agreement of SeaFlow abundance and diameter with Influx, cruise by cruise.
#
# Scatter = MAD of log10(SeaFlow/Influx) within a cruise: how well SeaFlow follows
# Influx along the cruise, independent of any cruise-level offset (which the
# abundance correction of 03 removes). Both strategies are scored on exactly the
# same Influx samples. HOT cruises (one sample each) are pooled into one group.
#
# Input : data/derived/matchups.csv, data/derived/beads.csv, data/derived/cruises.csv
# Output: output/bead_location.rds
# =============================================================================
source("R/config.R")
set.seed(42)
MIN_SCORE <- 5     # matchups for a cruise x population to be scored

mu <- fread(file.path(DERIVED, "matchups.csv"))
mu <- mu[n_files >= MIN_FILES & sf_abund > 0 & inf_abund > 0]
mu[, `:=`(lr = log10(sf_abund / inf_abund), ld = log10(sf_diam / inf_diam),
          group = ifelse(grepl("^HOT", cruise), "HOT", cruise))]
both <- mu[, .N, by = .(sample_id, pop)][N == 2, .(sample_id, pop)]   # sample present for both strategies
mu <- mu[both, on = .(sample_id, pop)]
mu[, strategy := factor(fifelse(fp_set == FP_OLD, "fixed", "time-varying"), c("fixed", "time-varying"))]

# ---- per cruise x population x strategy --------------------------------------------
score <- function(x) list(n = sum(is.finite(x)), bias = median(x, na.rm = TRUE), scatter = mad(x, na.rm = TRUE))
ca <- mu[, score(lr), by = .(group, serial, pop, strategy)][n >= MIN_SCORE]
cd <- mu[is.finite(ld), score(ld), by = .(group, serial, pop, strategy)][n >= MIN_SCORE]
ratio <- function(x) {
  w <- dcast(x, group + serial + pop ~ strategy, value.var = "scatter")[is.finite(fixed) & is.finite(`time-varying`)]
  w[, r := `time-varying` / fixed]
}
ra <- ratio(ca); rd <- ratio(cd)

# geometric-mean scatter ratio over cruises, with a cruise bootstrap
boot <- function(w) w[, {
  est <- exp(mean(log(r)))
  bs <- replicate(2000, exp(mean(log(sample(r, replace = TRUE)))))
  list(n_cruises = .N, ratio = est, lo = quantile(bs, 0.025), hi = quantile(bs, 0.975), better = mean(r < 1))
}, by = pop]
sum_a <- boot(ra)[, what := "abundance"]
sum_d <- boot(rd)[, what := "diameter"]

# paired per-sample test: |deviation from the cruise median|, time-varying - fixed
mu[, dev := abs(lr - median(lr)), by = .(group, pop, strategy)]
mu[is.finite(ld), devd := abs(ld - median(ld)), by = .(group, pop, strategy)]
pt <- function(v) {
  w <- dcast(mu, sample_id + pop ~ strategy, value.var = v)[is.finite(fixed) & is.finite(`time-varying`)]
  w[, .(n = .N, median_diff = median(`time-varying` - fixed),
        p = wilcox.test(`time-varying` - fixed)$p.value), by = pop]
}
paired <- rbind(pt("dev")[, what := "abundance"], pt("devd")[, what := "diameter"])

# ---- Influx-independent diagnostics ---------------------------------------------------
bd <- fread(file.path(DERIVED, "beads.csv"))
bd <- dcast(bd, cruise ~ fp_set, value.var = "bead_diam_rcv")
setnames(bd, c(FP_OLD, FP_NEW), c("fixed", "time_varying"))
cr <- fread(file.path(DERIVED, "cruises.csv"))
cov <- cr[, .(cruise, serial, coverage = n_files_new / n_files_old)]

saveRDS(list(mu = mu, ca = ca, cd = cd, ra = ra, rd = rd, summary = rbind(sum_a, sum_d), paired = paired,
             beads = bd, coverage = cov, n_samples = uniqueN(mu$sample_id), n_groups = uniqueN(ca$group)),
        file.path(OUT, "bead_location.rds"))
print(rbind(sum_a, sum_d), digits = 3); print(paired, digits = 3)
cat("bead diameter rCV, median over cruises: fixed", median(bd$fixed, na.rm = TRUE),
    " time-varying", median(bd$time_varying, na.rm = TRUE), "\n")
print(summary(cov$coverage))
