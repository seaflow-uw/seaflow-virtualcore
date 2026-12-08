#####################################################################
### Flow rate vs stream pressure                                   ###
#####################################################################
# Run from the flow_rate_calibration folder.
#
# Flow rate (mL/min) = 60 * (weight - tare) / time, from seawater collected at the
# outlet for a known time at several stream pressures. Fitted as a power law:
#   log10(flow rate) = log10(coeff) + expo * log10(pressure)
#
# Measured on instrument 740. The other instruments (751, 130, 989) share the same
# pressure sensor and are assumed to have the same response.
#
# Input : 740-streampressure.csv (tare, weight in g; time in s; measured pressure in psi)
# Output: seaflow_flowrate.csv (expo, coeff and their 95 % intervals),
#         lm_740 (fitted model, save()), 740-flowrate.png
#####################################################################

# correction for a pressure sensor that was not zeroed (1 = none)
ZERO <- c(`740` = 1)

FLOW <- NULL
for (inst in names(ZERO)) {
  fr <- read.csv(paste0(inst, "-streampressure.csv"))
  fr$fr <- ZERO[[inst]] * 60 * (fr$weight - fr$tare) / fr$time   # mL/min

  reg <- lm(fr ~ poly(measured.pressure, 1, raw = T), data = log(fr[, c("fr", "measured.pressure")], 10))
  save(reg, file = paste0("lm_", inst))
  ci <- confint(reg)
  FLOW <- rbind(FLOW, data.frame(inst = as.integer(inst),
                                 expo = coef(reg)[[2]], `expo_97.5` = ci[2, 2], `expo_2.5` = ci[2, 1],
                                 coeff = 10^coef(reg)[[1]], `coeff_97.5` = 10^ci[1, 2], `coeff_2.5` = 10^ci[1, 1],
                                 check.names = FALSE))

  png(paste0(inst, "-flowrate.png"), width = 12, height = 12, unit = 'in', res = 100)
  par(mfrow = c(1, 1), cex = 1.4)
  plot(fr$measured.pressure, fr$fr, bg = adjustcolor('red3', 0.4), pch = 21, cex = 2,
       xlab = 'pressure (psi)', ylab = "Flow Rate (ml/min)", log = 'xy', main = paste("#", inst))
  par(new = T)
  plot(log10(fr$measured.pressure), log10(fr$fr), yaxt = 'n', xaxt = 'n', xlab = NA, ylab = NA, pch = NA, bty = 'n')
  p <- predict(reg, newdata = data.frame(measured.pressure = log10(fr$measured.pressure)), interval = 'predict')
  lines(x = log10(fr$measured.pressure), p[, "fit"], col = 'red3', lwd = 2)
  lines(x = log10(fr$measured.pressure), p[, "lwr"], col = 'grey', lwd = 2)
  lines(x = log10(fr$measured.pressure), p[, "upr"], col = 'grey', lwd = 2)
  legend("bottomright", legend = bquote(paste("FR=", .(round(10^reg$coefficients[1], 3)), "(psi"^{.(round(reg$coefficients[2], 3))}, ")")),
         bty = 'n', cex = 2)
  p12 <- predict(reg, newdata = data.frame(measured.pressure = log10(12)), interval = 'predict')
  abline(v = log10(12), col = 'green')
  abline(h = p12[, "fit"], col = 'green')
  legend('top', paste(round(10^p12, 1)), bty = 'n', text.font = c(1, 2, 1))
  dev.off()
}

write.csv(FLOW, "seaflow_flowrate.csv", row.names = FALSE)
