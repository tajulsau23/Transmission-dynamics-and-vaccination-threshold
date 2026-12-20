# ---------------------------------------------------------------------------
# 1. Data, SEIRD model and likelihood
# ---------------------------------------------------------------------------

dates  <- c("19 Mar", "20 Mar", "21 Mar", "22 Mar", "23 Mar", "24 Mar",
            "25 Mar", "26 Mar", "27 Mar", "28 Mar", "29 Mar", "30 Mar",
            "31 Mar", "1 Apr", "2 Apr", "3 Apr", "4 Apr")
cases  <- c(1, 0, 0, 2, 5, 10, 8, 5, 10, 2, 3, 0, 4, 0, 1, 0, 0)
deaths <- c(0, 0, 0, 1, 1, 1, 1, 1, 2, 2, 3, 4, 2, 1, 0, 0, 0)
stopifnot(sum(cases) == 51, sum(deaths) == 19)

n_days  <- length(cases)
day1    <- 2
n_young <- 63
n_adult <- 137
latent  <- 2
infect  <- 3
cfr     <- 19 / 51
h       <- 0.01

seird <- function(beta, days, lat = latent, inf = infect,
                  lam = 0, adults = 0, vacc = 0) {
  sigma <- 1 / lat
  gamma <- 1 / inf
  V <- 62 * vacc
  deriv <- function(x) {
    N   <- sum(x[1:4]) + V + adults
    foi <- (beta * x[3] / N + lam) * x[1]
    c(-foi,
      foi - sigma * x[2],
      sigma * x[2] - gamma * x[3],
      (1 - cfr) * gamma * x[3],
      cfr * gamma * x[3],
      sigma * x[2])
  }
  x <- c(62 - V, 1, 0, 0, 0, 0)
  out <- matrix(NA, days + 1, 6, dimnames = list(NULL, c("S", "E", "I", "R", "D", "C")))
  out[1, ] <- x
  for (d in 1:days) {
    for (k in 1:round(1 / h)) {
      k1 <- deriv(x)
      k2 <- deriv(x + h / 2 * k1)
      k3 <- deriv(x + h / 2 * k2)
      k4 <- deriv(x + h * k3)
      x  <- x + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    }
    out[d + 1, ] <- x
  }
  out
}

expected <- function(beta, ...) {
  sim  <- seird(beta, day1 + n_days, ...)
  keep <- (day1 + 1):(day1 + n_days)
  list(mu   = pmax(diff(sim[, "C"])[keep], 1e-12),
       mu_d = diff(sim[, "D"])[keep])
}

pois_nll <- function(mu, y = cases) sum(mu - y * log(mu) + lgamma(y + 1))
nll      <- function(beta, ...) pois_nll(expected(beta, ...)$mu)

write.csv(data.frame(date = dates, model_day = paste0(2:18, "-", 3:19),
                     cases = cases, cum_cases = cumsum(cases),
                     deaths = deaths, cum_deaths = cumsum(deaths)),
          "TableS1_data.csv", row.names = FALSE)

# ---------------------------------------------------------------------------
# 2. Estimation: transmission rate, R0 and fit checks  (Sections 3.1-3.2)
# ---------------------------------------------------------------------------

fit      <- optimize(nll, c(0.5, 5), tol = 1e-7)
beta_hat <- fit$minimum
nll_min  <- fit$objective
R0       <- beta_hat * infect

ex   <- expected(beta_hat)
mu   <- ex$mu
mu_d <- ex$mu_d

phi       <- sum((cases - mu)^2 / mu) / (n_days - 1)
cut_qp    <- nll_min + max(phi, 1) * qchisq(0.95, 1) / 2
cut_p     <- nll_min + qchisq(0.95, 1) / 2
ci_beta   <- function(cut) c(uniroot(function(b) nll(b) - cut, c(0.8, beta_hat), tol = 1e-8)$root,
                             uniroot(function(b) nll(b) - cut, c(beta_hat, 4), tol = 1e-8)$root)
beta_ci   <- ci_beta(cut_qp)
beta_ci_p <- ci_beta(cut_p)

pi_low   <- qpois(0.025, mu)
pi_high  <- qpois(0.975, mu)
pearson  <- (cases - mu) / sqrt(mu)
n_inside <- sum(cases >= pi_low & cases <= pi_high)

r_growth <- uniroot(function(r) (1 + r * latent) * (1 + r * infect) - R0, c(1e-6, 10), tol = 1e-10)$root
attack   <- 51 / 63
r0_size  <- -log(1 - attack) / attack

r0_size_deaths <- cfr * log(12 / 62) / log(44 / 63)
course <- seird(beta_hat, 150)

cat("\n== 2. Estimation and fit ==\n")
cat(sprintf("beta = %.4f /day, R0 = %.2f (95%% CI %.2f-%.2f; Poisson %.2f-%.2f)\n",
            beta_hat, R0, beta_ci[1] * infect, beta_ci[2] * infect,
            beta_ci_p[1] * infect, beta_ci_p[2] * infect))
cat(sprintf("phi = %.3f, days inside 95%% PI = %d/%d, max |residual| = %.2f\n",
            phi, n_inside, n_days, max(abs(pearson))))
cat(sprintf("expected by 4 April: %.1f cases, %.1f deaths (observed 51, 19)\n", sum(mu), sum(mu_d)))
cat(sprintf("r = %.3f /day, doubling time = %.2f days\n", r_growth, log(2) / r_growth))
cat(sprintf("R0 from final size: %.2f without deaths, %.2f with deaths\n", r0_size, r0_size_deaths))
cat(sprintf("peak I = %.1f on day %d; final cases = %.1f, deaths = %.1f\n",
            max(course[, "I"]), which.max(course[, "I"]) - 1, course[151, "C"], course[151, "D"]))

write.csv(data.frame(date = dates, cases = cases, expected = round(mu, 2),
                     pi_low = pi_low, pi_high = pi_high, pearson = round(pearson, 2),
                     deaths = deaths, expected_deaths = round(mu_d, 2)),
          "TableS2_observed_expected.csv", row.names = FALSE)

# ---------------------------------------------------------------------------
# 3. Model comparison: the role of adults  (Section 3.3)
# ---------------------------------------------------------------------------

fit_beta <- function(adults = 0) {
  o <- optimize(function(b) nll(b, adults = adults), c(0.5, 12), tol = 1e-7)
  list(beta = o$minimum, lam = 0, nll = o$objective, k = 1, adults = adults)
}
fit_beta_lam <- function(adults = 0) {
  start <- c(fit_beta(adults)$beta, 1e-4)
  obj   <- function(p) if (any(p < 0)) 1e9 else nll(p[1], lam = p[2], adults = adults)
  o     <- optim(start, obj, control = list(reltol = 1e-12, maxit = 2000))
  list(beta = o$par[1], lam = o$par[2], nll = o$value, k = 2, adults = adults)
}
fit_lam <- function() {
  o <- optimize(function(l) nll(0, lam = l), c(1e-4, 1), tol = 1e-7)
  list(beta = 0, lam = o$minimum, nll = o$objective, k = 1, adults = 0)
}

models <- list(M1 = fit_beta(), M2 = fit_beta(n_adult), M3 = fit_beta_lam(),
               M4 = fit_beta_lam(n_adult), M5 = fit_lam())

table2 <- do.call(rbind, lapply(names(models), function(id) {
  m   <- models[[id]]
  aic <- 2 * m$nll + 2 * m$k
  data.frame(model = id, k = m$k, beta = round(m$beta, 3), lambda = round(m$lam, 4),
             R0_young = if (m$beta > 0) round(m$beta * infect * n_young / (n_young + m$adults), 2) else NA,
             neg_logL = round(m$nll, 3), AIC = aic,
             AICc = aic + 2 * m$k * (m$k + 1) / (n_days - m$k - 1))
}))
table2$dAIC <- table2$AIC - min(table2$AIC)
table2[, c("AIC", "AICc", "dAIC")] <- round(table2[, c("AIC", "AICc", "dAIC")], 2)
write.csv(table2, "Table2_model_comparison.csv", row.names = FALSE)

nll_pre    <- function(b) pois_nll(expected(b)$mu[1:9], cases[1:9])
pre        <- optimize(nll_pre, c(0.5, 5), tol = 1e-7)
mu_pre     <- expected(pre$minimum)$mu[1:9]
later_pred <- sum(expected(pre$minimum)$mu[10:17])
cut_pre    <- pre$objective + max(1, sum((cases[1:9] - mu_pre)^2 / mu_pre) / 8) * qchisq(0.95, 1) / 2
pre_ci     <- c(uniroot(function(b) nll_pre(b) - cut_pre, c(0.5, pre$minimum))$root,
                uniroot(function(b) nll_pre(b) - cut_pre, c(pre$minimum, 5))$root)

prof_lam <- function(l) optimize(function(b) nll(b, lam = l), c(0.3, 5), tol = 1e-6)$objective
lam_up   <- uniroot(function(l) prof_lam(l) - nll_min - max(phi, 1) * qchisq(0.90, 1) / 2,
                    c(1e-5, 0.1))$root

cat("\n== 3. Model comparison ==\n")
print(table2, row.names = FALSE)
cat(sprintf("fit to 19-27 March: R0 = %.2f (95%% CI %.2f-%.2f)\n",
            pre$minimum * infect, pre_ci[1] * infect, pre_ci[2] * infect))
cat(sprintf("  projected cases 28 March - 4 April: %.1f (observed %d)\n", later_pred, sum(cases[10:17])))
cat(sprintf("M3: one-sided upper 95%% limit for lambda = %.4f /day\n", lam_up))

# ---------------------------------------------------------------------------
# 4. Sensitivity to the fixed latent and infectious periods  (Section 3.5)
# ---------------------------------------------------------------------------

sens <- expand.grid(lat = 1:3, inf = 2:5)
sens <- sens[order(sens$inf, sens$lat), c("inf", "lat")]
sens_fit <- t(mapply(function(lat, inf) {
  o <- optimize(function(b) nll(b, lat = lat, inf = inf), c(0.3, 8), tol = 1e-7)
  c(beta = o$minimum, neg_logL = o$objective)
}, sens$lat, sens$inf))
sens$beta     <- sens_fit[, "beta"]
sens$R0       <- sens$beta * sens$inf
sens$pc       <- 1 - 1 / sens$R0
sens$neg_logL <- sens_fit[, "neg_logL"]
sens$AIC      <- 2 * sens$neg_logL + 2

tableS3 <- transform(sens, beta = round(beta, 2), R0 = round(R0, 1), pc = round(100 * pc),
                     neg_logL = round(neg_logL, 3), AIC = round(AIC, 2))
write.csv(tableS3, "TableS3_sensitivity.csv", row.names = FALSE)

cat("\n== 4. Sensitivity ==\n")
print(tableS3, row.names = FALSE)

# ---------------------------------------------------------------------------
# 5. Vaccination threshold and coverage  (Section 3.4)
# ---------------------------------------------------------------------------

pc    <- 1 - 1 / R0
pc_ci <- 1 - 1 / (beta_ci * infect)

final_size <- function(beta, p) seird(beta, 150, vacc = p)[151, "C"]
coverage   <- c(0, 0.5, 0.7, pc, 0.9)
table3 <- do.call(rbind, lapply(coverage, function(p) {
  fs <- sapply(c(beta_hat, beta_ci), final_size, p = p)
  Re <- R0 * (1 - p)
  data.frame(coverage = round(100 * p), vaccinated_of_62 = round(62 * p),
             cases = round(fs[1], 1), cases_low = round(min(fs[2:3]), 1),
             cases_high = round(max(fs[2:3]), 1), Re = round(Re, 1),
             p_major = if (Re > 1.005) round(1 - 1 / Re, 2) else 0)
}))
write.csv(table3, "Table3_vaccination.csv", row.names = FALSE)

efficacy <- c(1, 0.95, 0.90, 0.85)
tableS4 <- data.frame(efficacy = 100 * efficacy, coverage_needed = round(100 * pc / efficacy),
                      animals_of_63 = round(63 * pc / efficacy))
write.csv(tableS4, "TableS4_efficacy.csv", row.names = FALSE)

cat("\n== 5. Vaccination ==\n")
cat(sprintf("pc = %.1f%% (95%% CI %.1f-%.1f%%), i.e. %.1f of 63 animals\n",
            100 * pc, 100 * pc_ci[1], 100 * pc_ci[2], 63 * pc))
print(table3, row.names = FALSE)
print(tableS4, row.names = FALSE)

# ---------------------------------------------------------------------------
# 6. Figures 1-3 and Figure S1  (300 dpi PNG)
# ---------------------------------------------------------------------------

ink  <- "#222222"
grey <- "#8a8a8a"
png_300 <- function(file, w, h) png(file, width = w, height = h, units = "in", res = 300)

png_300("Figure1_fit_checks.png", 7.5, 3.2)
par(mfrow = c(1, 2), mar = c(4.2, 4.2, 2, 0.8), mgp = c(2.4, 0.7, 0), cex = 0.8, las = 1, bty = "l")
day_lab <- sub(" Mar", "/3", sub(" Apr", "/4", dates))
odd     <- seq(1, n_days, 2)
barplot(pearson, names.arg = ifelse(seq_len(n_days) %in% odd, day_lab, ""),
        col = "#9a9a9a", border = ink, ylim = c(-3, 3), space = 0.3, cex.names = 0.75,
        xlab = "Date (day/month, 2023)", ylab = expression("Pearson residual  " * (y - mu) / sqrt(mu)))
abline(h = 0, col = ink)
abline(h = c(-2, 2), col = grey, lty = 2)
mtext("A  Daily residuals", side = 3, adj = 0, font = 2, line = 0.5, cex = 0.85)
plot(cumsum(mu), type = "l", lwd = 2, col = ink, ylim = c(0, 68), xaxt = "n",
     xlab = "Date (day/month, 2023)", ylab = "Cumulative number")
axis(1, at = odd, labels = day_lab[odd], cex.axis = 0.75)
points(cumsum(cases), pch = 21, bg = "white", col = ink)
lines(cumsum(mu_d), lwd = 1.6, lty = 2, col = ink)
points(cumsum(deaths), pch = 15, col = ink, cex = 0.8)
legend("topleft", c("Model cases", "Observed cases", "Model deaths", "Observed deaths"),
       lty = c(1, NA, 2, NA), pch = c(NA, 21, NA, 15), lwd = c(2, NA, 1.6, NA), bty = "n", cex = 0.8)
mtext("B  Cumulative cases and deaths", side = 3, adj = 0, font = 2, line = 0.5, cex = 0.85)
invisible(dev.off())

phase_path <- function(p, days = 150) {
  V <- 62 * p
  deriv <- function(x) {
    foi <- beta_hat * x[3] / (sum(x) + V) * x[1]
    c(-foi, foi - x[2] / latent, x[2] / latent - x[3] / infect, (1 - cfr) * x[3] / infect)
  }
  x <- c(62 - V, 1, 0, 0)
  S <- x[1]; EI <- x[2]
  for (k in 1:(days / h)) {
    k1 <- deriv(x); k2 <- deriv(x + h / 2 * k1); k3 <- deriv(x + h / 2 * k2); k4 <- deriv(x + h * k3)
    x  <- x + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    if (k %% 10 == 0) { S <- c(S, x[1]); EI <- c(EI, x[2] + x[3]) }
  }
  list(S = S, EI = EI)
}
png_300("Figure2_phase_plane.png", 5.6, 3.9)
par(mar = c(4.2, 4.2, 1, 1), mgp = c(2.4, 0.7, 0), cex = 0.85, las = 1, bty = "l")
plot(NA, xlim = c(0, 64), ylim = c(0, 42), xaxs = "i",
     xlab = "Susceptible young animals, S", ylab = "Infected animals, E + I")
abline(v = n_young / R0, col = grey)
text(n_young / R0 + 0.8, 41, expression(S == N[0] / R[0] %~~% 11), adj = c(0, 1), cex = 0.8, col = "#444444")
text(n_young / R0 + 0.8, 38, "(peak lies just left: deaths reduce N)", adj = c(0, 1), cex = 0.8, col = "#444444")
segments(0, 0, 64, 0, lwd = 3, col = ink)
text(46, 2.6, "line of disease-free equilibria (E = I = 0)", cex = 0.8)
vacc_levels <- c(0, 0.5, 0.7, pc)
vacc_lty    <- c(1, 2, 4, 3)
for (i in seq_along(vacc_levels)) {
  path <- phase_path(vacc_levels[i])
  lines(path$S, path$EI, lty = vacc_lty[i], lwd = 1.8, col = ink)
  points(path$S[1], path$EI[1], pch = 19, col = ink, cex = 0.7)
  if (vacc_levels[i] < 0.8) {
    j <- length(path$S) %/% 25
    arrows(path$S[j], path$EI[j], path$S[j + 3], path$EI[j + 3], length = 0.08, col = ink, lwd = 1.3)
  }
}
legend("topright", c("0% (Bhola outbreak)", "50%", "70%", sprintf("%.0f%% (threshold)", 100 * pc)),
       lty = vacc_lty, lwd = 1.8, title = "Pre-exposure vaccination", bty = "n", cex = 0.85, inset = c(0, 0.02))
invisible(dev.off())

png_300("Figure3_sensitivity.png", 5.4, 3.5)
par(mar = c(4.2, 4.2, 1, 4.2), mgp = c(2.4, 0.7, 0), cex = 0.85, las = 1, bty = "u")
plot(NA, xlim = c(1.8, 5.2), ylim = range(sens$R0) + c(-0.6, 0.6), xaxt = "n",
     xlab = "Infectious period (days)", ylab = expression("Estimated " * R[0]))
axis(1, at = 2:5)
lat_pch <- c(21, 15, 24)
lat_lty <- c(1, 2, 3)
for (l in 1:3) {
  s <- sens[sens$lat == l, ]
  lines(s$inf, s$R0, lty = lat_lty[l], lwd = 1.5, col = ink)
  points(s$inf, s$R0, pch = lat_pch[l], bg = "white", col = ink)
}
points(infect, R0, cex = 2.6, col = ink)
text(3.5, 3.3, "Main analysis", cex = 0.8)
segments(3.07, R0 - 0.3, 3.45, 3.6, col = ink, lwd = 0.6)
legend("topleft", paste("Latent period", 1:3, "d"), lty = lat_lty, pch = lat_pch,
       pt.bg = "white", bty = "n", cex = 0.85)
r0_ticks <- c(3, 5, 8, 12)
axis(4, at = r0_ticks, labels = paste0(round(100 * (1 - 1 / r0_ticks)), "%"))
mtext(expression("Threshold " * p[c] == 1 - 1 / R[0]), side = 4, line = 3, las = 0, cex = 0.85)
invisible(dev.off())

beta_grid <- seq(1.5, 2.45, length.out = 60)
profile   <- sapply(beta_grid, nll)
png_300("FigureS1_profile_likelihood.png", 5.2, 3.6)
par(mar = c(4.2, 4.2, 3.6, 1), mgp = c(2.4, 0.7, 0), cex = 0.85, las = 1, bty = "l")
plot(beta_grid, profile, type = "l", lwd = 2, col = ink, ylim = c(30.4, 36.5), xaxs = "i",
     xlab = expression("Transmission rate " * beta * " (per day)"), ylab = "Negative log-likelihood")
abline(h = cut_qp, col = grey, lty = 2, lwd = 1.3)
abline(h = cut_p, col = grey, lty = 3, lwd = 1.3)
points(beta_hat, nll_min, pch = 19, col = ink)
segments(beta_ci, 30.4, beta_ci, cut_qp, lty = 2, col = ink)
text(beta_ci, 30.6, sprintf("%.2f", beta_ci), pos = c(2, 4), cex = 0.8)
text(beta_hat, 32.45, bquote("MLE " * beta == .(sprintf("%.2f", beta_hat))), cex = 0.85)
text(beta_hat, 32.0, bquote(R[0] == .(sprintf("%.2f", R0))), cex = 0.85)
text(1.97, cut_qp + 0.12, sprintf("quasi-Poisson cut-off %.2f", cut_qp), adj = c(0.5, 0), cex = 0.75, col = "#444444")
text(1.51, cut_p - 0.1, sprintf("Poisson\ncut-off %.2f", cut_p), adj = c(0, 1), cex = 0.75, col = "#444444")
axis(3, at = seq(4.5, 7, 0.5) / infect, labels = seq(4.5, 7, 0.5))
mtext(expression(R[0] == beta / gamma), side = 3, line = 2.2, cex = 0.85)
invisible(dev.off())
cat("\n== 6. Figures written ==\n")

# ---------------------------------------------------------------------------
# 7. Stochastic simulations and Figure 4  (Sections 3.4 and 3.6)
# ---------------------------------------------------------------------------

set.seed(2023)
dt      <- 0.1
t_rec   <- seq(0, 60, by = 0.5)
sd_logb <- diff(log(beta_ci)) / (2 * qnorm(0.975))
draw_beta <- function(k) exp(rnorm(k, log(beta_hat), sd_logb))

stoch_run <- function(beta, V = 0) {
  S <- 62 - V; E <- 1; I <- 0; R <- 0; D <- 0
  out <- matrix(0, length(t_rec), 5, dimnames = list(NULL, c("S", "E", "I", "R", "D")))
  out[1, ] <- c(S, E, I, R, D)
  for (j in 2:length(t_rec)) {
    for (k in 1:5) {
      N     <- S + E + I + R + V
      new_E <- rbinom(1, S, 1 - exp(-beta * I / N * dt))
      new_I <- rbinom(1, E, 1 - exp(-dt / latent))
      leave <- rbinom(1, I, 1 - exp(-dt / infect))
      new_D <- rbinom(1, leave, cfr)
      S <- S - new_E
      E <- E + new_E - new_I
      I <- I + new_I - leave
      R <- R + leave - new_D
      D <- D + new_D
    }
    out[j, ] <- c(S, E, I, R, D)
  }
  out
}

runs      <- lapply(draw_beta(500), stoch_run)
end       <- length(t_rec)
run_cases <- sapply(runs, function(m) 63 - m[end, "S"])
run_dead  <- sapply(runs, function(m) m[end, "D"])
major     <- run_cases >= 10
peak_day  <- sapply(runs[major], function(m) t_rec[which.max(m[, "I"])])

cat("\n== 7. Stochastic simulations ==\n")
cat(sprintf("major outbreaks: %d of 500 (%.0f%%); 1 - 1/R0 = %.2f\n",
            sum(major), 100 * mean(major), 1 - 1 / R0))
cat(sprintf("deaths: %.1f +/- %.1f (95%% range %.0f-%.0f)\n",
            mean(run_dead[major]), sd(run_dead[major]),
            quantile(run_dead[major], 0.025), quantile(run_dead[major], 0.975)))
cat(sprintf("cases: 95%% range %.0f-%.0f; runs with <= 51 cases: %d\n",
            quantile(run_cases[major], 0.025), quantile(run_cases[major], 0.975),
            sum(run_cases[major] <= 51)))
cat(sprintf("peak of I: median day %.1f (IQR %.1f-%.1f)\n",
            median(peak_day), quantile(peak_day, 0.25), quantile(peak_day, 0.75)))
cat(sprintf("mean deaths over all 500 introductions: %.1f; P(>= 5 cases) = %.2f\n",
            mean(run_dead), mean(run_cases >= 5)))

for (p in c(0.5, 0.7, 0.83, 0.9)) {
  V  <- round(62 * p)
  cv <- sapply(draw_beta(2000), function(b) 63 - V - stoch_run(b, V)[end, "S"])
  cat(sprintf("coverage %2.0f%%: P(>= 10 cases) = %.2f, P(>= 5 cases) = %.2f, most cases possible = %d (1 - 1/Re = %.2f)\n",
              100 * p, mean(cv >= 10), mean(cv >= 5), 63 - V, max(0, 1 - 1 / (R0 * (1 - p)))))
}

set.seed(2024)
V83   <- round(62 * 0.83)
fixed <- replicate(2000, 63 - V83 - stoch_run(beta_hat, V83)[end, "S"])
cat(sprintf("83%% coverage, beta fixed: P(>= 10 cases) = %.2f\n", mean(fixed >= 10)))

figure4 <- function() {
  labels <- c("Susceptible", "Exposed", "Infectious", "Recovered", "Dead")
  cols   <- c("#2c3e9e", "#e69500", "#c0392b", "#3a8f3a", "#6c3483")
  par(mar = c(4, 4.2, 0.6, 0.6), las = 1, mgp = c(2.5, 0.6, 0), tcl = -0.25, cex.axis = 0.9)
  plot(NA, xlim = c(0, 40), ylim = c(0, 66), xaxs = "i", yaxs = "i", bty = "n",
       xlab = "Days after 17 March 2023", ylab = "Number of young animals")
  box(bty = "l")
  for (j in c(1, 4, 5, 2, 3))
    for (m in runs[major]) lines(t_rec, m[, j], col = adjustcolor(cols[j], 0.035), lwd = 0.6)
  for (j in 1:5)
    lines(t_rec, rowMeans(sapply(runs[major], function(m) m[, j])), col = cols[j], lwd = 2.2)
  legend(27, 66, labels, col = cols, lwd = 2.2, bty = "n", cex = 0.85, seg.len = 1.6, y.intersp = 1.1)
}
png_300("Figure4_stochastic.png", 6.5, 4); figure4(); invisible(dev.off())
pdf("Figure4_stochastic.pdf", width = 6.5, height = 4); figure4(); invisible(dev.off())

cat("\nOutputs written to", getwd(), "\n")
cat(R.version.string, "\n")
