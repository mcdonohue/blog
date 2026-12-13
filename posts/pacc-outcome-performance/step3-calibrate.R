# Calibrate the tilting weights (theta, called alpha in the code) for each simulation
# scenario so that power for the calibration outcome is roughly 50%, 70%, 80%, and 90%,
# plus theta = 0 (type I error) and theta = 8 (essentially all of the active arm from the
# enriched group). Writes theta-grid.rds, read by step3-sims.R with --grid=calib.
#
# Because the simulated active arm is a mixture of the enriched and non-enriched groups,
# the expected treatment effect is linear in the proportion p of the active arm drawn
# from the enriched group, and the SE changes little with p. Directional power is then
# approximately Phi(c * (p - m) - z_0.975), where m is the enriched share of the
# resampling pool. c is fit by probit regression to the 1,000-trial results at the
# theta values already run (results-3.0-*.rdata), the targets are solved for p, and
# p is converted to theta = log{p (1 - m) / (m (1 - p))}.
#
# The calibration outcome is the PACC spline model, except in cdr_stable, where CDR Global
# progression is by far the most powerful outcome and is used instead (calibrated from
# its single unsaturated point, theta = 0.5); its largest weight is theta = 3 (97.5% of the
# active arm from non-progressors) rather than 8, because at theta = 8 the active arm has
# no CDR Global events and the Cox model is degenerate. When the calibration outcome cannot
# reach about 92% power at the largest weight (placebo_only, ptau_ch_resid), the four
# targets are scaled down in proportion to the maximum reachable power.

suppressMessages(library(tidyverse))
source("eval-pad-functions.R")   # beneficial()

scenarios <- c("ptau_ch_median", "ptau_bl_median", "pacc_stable", "cdr_stable", "placebo_only",
  "no_permute", "ptau_ch_resid", "amyloid_bl", "hippo_ch", "egfr_adj", "drop_postprog",
  "smooth", "smooth_round")
targets <- c(0.5, 0.7, 0.8, 0.9)
theta_max <- 8
z <- qnorm(0.975)

calib <- map_dfr(scenarios, function(s) {
  r <- local({load(sprintf("results-3.0-%s.rdata", gsub("_", "-", s))); sim_results}) %>%
    filter(!is.na(p.value), Method %in% c("Spline", "Cox"), !grepl("change", Outcome))
  m <- r %>% filter(alpha == 0, Outcome == "PACC") %>% pull(prop_mild_active) %>% mean()
  out <- if (s == "cdr_stable") "CDR-G" else "PACC"
  d <- r %>% filter(Outcome == out, alpha > 0) %>% group_by(alpha) %>%
    summarise(p = mean(prop_mild_active),
      k = sum(p.value < 0.05 & beneficial(Outcome, estimate)), n = n(), .groups = "drop")
  if (s == "cdr_stable") d <- d %>% filter(alpha == min(alpha))  # saturated above 0.5
  fit <- glm(cbind(k, n - k) ~ 0 + I(p - m), offset = rep(-z, nrow(d)),
    family = binomial("probit"), data = d)
  cc <- coef(fit)[[1]]
  th_max <- if (s == "cdr_stable") 3 else theta_max
  p_max <- m * exp(th_max) / (m * exp(th_max) + 1 - m)
  pow_max <- pnorm(cc * (p_max - m) - z)
  tg <- if (pow_max < 0.92) targets * (pow_max - 0.02) / 0.9 else targets
  p_t <- m + (qnorm(tg) + z) / cc
  theta <- log(p_t * (1 - m) / (m * (1 - p_t)))
  tibble(scenario = s, outcome = out, m = m, c = cc, pow_max = pow_max,
    target = tg, p = p_t, theta = round(theta, 2), theta_max = th_max)
})

theta_grid <- calib %>% group_by(scenario) %>%
  summarise(theta = list(c(0, sort(theta), theta_max[1])), .groups = "drop") %>%
  deframe()
print(calib, n = Inf)
str(theta_grid)
saveRDS(list(grid = theta_grid, calib = calib, date = Sys.Date()), "theta-grid.rds")
