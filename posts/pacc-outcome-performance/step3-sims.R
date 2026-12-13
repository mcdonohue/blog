# ART revision, step 3: rerun the trial simulations on the v5 data
# (index.qmd) and run the reviewer-requested sensitivity analyses.
#
# Usage: Rscript step3-sims.R <scenario> [n_sims] [mode]
#
# Modes
#   (none)  final results from scratch: all six calibrated tilting weights in THETA_GRID
#           below; writes results-3.1-<scenario>.rdata. This is the only mode needed to
#           reproduce the manuscript (see reproduce.sh).
#   calib   same results as (none), but weights already present in
#           results-3.0-<scenario>.rdata are copied from that file instead of rerun. Each
#           simulated trial is seeded by its index alone (sim_one), so a copied trial is
#           identical to a rerun one; "check" verifies this. Used to save time in the
#           ART revision (step3-queue6.sh).
#   pilot   the original uncalibrated weights; writes results-3.0-<scenario>.rdata. These
#           runs were used only to calibrate THETA_GRID (step3-calibrate.R), and for the
#           scenarios without a calibrated grid (amyloid_ch, keep_postprog).
#   check   reruns trials 1-5 at the weights shared with results-3.0-<scenario>.rdata
#           and reports the largest difference from the saved rows; saves nothing.
#
# The tilting weight is theta in the manuscript and alpha in the code and results files.
# THETA_GRID gives, per scenario, theta = 0 (type I error), four weights at which power for
# the calibration outcome (PACC; CDR Global progression in cdr_stable) is roughly 50%, 70%,
# 80%, and 90%, and the largest weight. They were derived by step3-calibrate.R from the
# pilot runs and saved in theta-grid.rds; they are fixed here so that the final results do
# not depend on rerunning the pilots.
#
# Scenarios
#   ptau_ch_median  primary: enrich on predicted week-216 P-tau217 change (v5 model)
#   ptau_bl_median  supplement: baseline P-tau217
#   pacc_stable     supplement: PACC-stable class (joint latent class model)
#   cdr_stable      supplement: CDR Global non-progressors
#   placebo_only    resample placebo participants only (R2 #2)
#   no_permute      covariates kept attached to participants (R1 #3)
#   ptau_ch_resid   P-tau217 change residualized on baseline P-tau217, amyloid PET, APOE (R2 #2, R1)
#   amyloid_ch      predicted week-216 amyloid PET change (R1 #1)
#   amyloid_bl      baseline amyloid PET SUVr (replaces amyloid_ch, whose association with outcomes is reversed)
#   hippo_ch        predicted week-216 change in ICV-residualized hippocampal volume (R1 #1)
#   egfr_adj        P-tau217 change from a model adjusting for time-varying eGFR (R2 #5)
#   keep_postprog   keep PACC, CFI, CDR-SB data after CDR Global progression (R2); identical to the primary run, because
#                   the qmd filter compares character AVISIT with numeric CDAVISIT.next and never drops rows
#   drop_postprog   exclude PACC, CFI, CDR-SB data after the visit following CDR Global progression,
#                   with the visit comparison made numeric (sensitivity; primary retains these data)
#   smooth          smoothed bootstrap: clones perturbed with residual noise (R1 #4)
#   smooth_round    as smooth, with perturbed CDR-SB and CFI rounded to 0.5 and truncated to
#                   0-18 and 0-30 (O. Langford); PACC is continuous and not rounded

args <- commandArgs(trailingOnly = TRUE)
scenario <- if (length(args) >= 1) args[1] else "ptau_ch_median"
n_sims <- if (length(args) >= 2) as.integer(args[2]) else 1000L
mode <- if (length(args) >= 3) args[3] else "final"
stopifnot(mode %in% c("final", "calib", "pilot", "check"))

THETA_GRID <- list(
  ptau_ch_median = c(0.00, 1.00, 1.34, 1.58, 2.00, 8.00),
  ptau_bl_median = c(0.00, 0.70, 0.91, 1.04, 1.24, 8.00),
  pacc_stable    = c(0.00, 0.35, 0.45, 0.52, 0.62, 8.00),
  cdr_stable     = c(0.00, 0.25, 0.32, 0.37, 0.43, 3.00),
  placebo_only   = c(0.00, 1.36, 1.94, 2.45, 4.04, 8.00),
  no_permute     = c(0.00, 0.96, 1.29, 1.52, 1.90, 8.00),
  ptau_ch_resid  = c(0.00, 1.54, 2.21, 2.79, 4.39, 8.00),
  amyloid_bl     = c(0.00, 1.31, 1.86, 2.33, 3.69, 8.00),
  hippo_ch       = c(0.00, 0.62, 0.80, 0.91, 1.08, 8.00),
  egfr_adj       = c(0.00, 0.83, 1.09, 1.26, 1.54, 8.00),
  drop_postprog  = c(0.00, 1.20, 1.65, 2.02, 2.80, 8.00),
  smooth         = c(0.00, 1.08, 1.46, 1.75, 2.27, 8.00),
  smooth_round   = c(0.00, 1.08, 1.46, 1.75, 2.27, 8.00))
PILOT_GRID <- switch(scenario,
  ptau_bl_median = c(0, 0.5, 1, 1.5, 2, 3),
  c(0, 0.5, 1.5, 2, 3, 8))
if (mode %in% c("final", "calib") && is.null(THETA_GRID[[scenario]]))
  stop(scenario, " has no calibrated grid; use mode pilot")
if (file.exists("theta-grid.rds") && !is.null(THETA_GRID[[scenario]]))
  stopifnot(isTRUE(all.equal(THETA_GRID[[scenario]], readRDS("theta-grid.rds")$grid[[scenario]])))

pilot_file <- sprintf("results-3.0-%s.rdata", gsub("_", "-", scenario))
out_file <- if (mode == "pilot") pilot_file else sprintf("results-3.1-%s.rdata", gsub("_", "-", scenario))
save_results <- n_sims >= 500L && mode != "check"
if (save_results && file.exists(out_file)) stop(out_file, " exists; not overwriting")

suppressPackageStartupMessages({library(data.table); library(A4LEARN); library(nlme)
  library(splines); library(survival); library(tidyverse); library(lcmm); library(mmrm)
  library(emmeans); library(furrr); library(progressr)})
TX_level_sola <- A4LEARN::SUBJINFO %>% filter(stringr::str_detect(TX, "Sola")) %>% .$TX %>% unique()
TX_level_placebo <- A4LEARN::SUBJINFO %>% filter(!stringr::str_detect(TX, "Sola")) %>% .$TX %>% unique()
TX_levels <- c(TX_level_placebo, TX_level_sola); SUBJINFO <- A4LEARN::SUBJINFO
source("eval-pad-functions.R")

qmd <- "index.qmd"
chunk_code <- function(label, file = qmd) {
  lines <- readLines(file); start <- grep(paste0("^```\\{r ", label, "[,}]"), lines)
  stopifnot(length(start) == 1)
  end <- start + which(grepl("^```\\s*$", lines[(start + 1):length(lines)]))[1]
  paste(lines[(start + 1):(end - 1)], collapse = "\n")
}
run_chunk <- function(label, edit = identity) eval(parse(text = edit(chunk_code(label))), envir = globalenv())

# keep_postprog: drop the filters that remove visits after CDR Global progression
drop_postprog_filter <- function(code) gsub(
  "filter\\(\\(!is\\.na\\(CDAVISIT\\.next\\) & AVISIT <= CDAVISIT\\.next\\) \\|\\s*is\\.na\\(CDAVISIT\\.next\\)\\)",
  "filter(TRUE)", code)
# drop_postprog: make the post-progression filter work; in the qmd AVISIT is character in
# qs_pacc/qs_cfi/qs_cdrsb, so "018" <= 57 is a string comparison and is always TRUE
fix_postprog_filter <- function(code) gsub("AVISIT <= CDAVISIT.next",
  "as.numeric(as.character(AVISIT)) <= CDAVISIT.next", code, fixed = TRUE)
ed <- switch(scenario, keep_postprog = drop_postprog_filter, drop_postprog = fix_postprog_filter, identity)
if (scenario %in% c("keep_postprog", "drop_postprog")) stopifnot(
  sum(sapply(c("pacc-prep-data", "cfi-prep-data", "cdrsb-prep-data"), function(l)
    lengths(regmatches(chunk_code(l), gregexpr("CDAVISIT.next) & AVISIT <= CDAVISIT.next",
      chunk_code(l), fixed = TRUE))))) == 5)

for (lab in c("pacc-prep-data-cdr", "pacc-prep-data-ptau217-ch", "pacc-prep-data",
  "cfi-prep-data", "cdrsb-prep-data", "spline_functions", "cfi-change-scores", "load-jlcmm",
  "attach-class-labels")) run_chunk(lab, ed)

## ---- alternative enrichment variables (subject level, keyed by BID) ----
subj_ids <- qs_pacc_cl %>% distinct(id, BID, Ptau217, ptau217_216_ch, SUVRCER, AAPOEGNPRSNFLG, Sola)

lme_change <- function(dat, yvar) {
  # predicted change from week 0 to week 216, random intercept and slope, same
  # fixed effects as the P-tau217 change model
  dat <- dat %>% rename(yy = all_of(yvar)) %>% na.omit()
  m <- lme(yy ~ (SEX + AGEYR + AAPOEGNPRSNFLG) * ADURW, random = ~ ADURW | BID, data = dat,
    control = lmeControl(opt = "optim"))
  nd <- dat %>% distinct(BID, SEX, AGEYR, AAPOEGNPRSNFLG)
  tibble(BID = nd$BID,
    ch = as.numeric(predict(m, newdata = mutate(nd, ADURW = 216)) -
                    predict(m, newdata = mutate(nd, ADURW = 0))))
}
demo <- SUBJINFO %>% select(BID, SEX, AGEYR, AAPOEGNPRSNFLG)

median_split <- function(df, var, mild_low = TRUE) {
  df <- df %>% filter(!is.na(.data[[var]]))
  m <- median(df[[var]])
  ids <- if (mild_low) df$id[df[[var]] < m] else df$id[df[[var]] > m]
  cat(sprintf("%s: n = %d with values, median = %.4g, mild = %d\n", var, nrow(df), m, length(ids)))
  tibble(id = ids)
}

if (scenario == "ptau_ch_resid") {
  r <- lm(ptau217_216_ch ~ Ptau217 + SUVRCER + AAPOEGNPRSNFLG, data = subj_ids)
  mild_ids <- median_split(subj_ids %>% mutate(resid = resid(r)), "resid")
} else if (scenario == "amyloid_ch") {
  # florbetapir composite SUVr (cerebellar reference), A4 double-blind scans
  amy <- A4LEARN::imaging_SUVR_amyloid %>%
    filter(SUBSTUDY == "A4", brain_region == "Composite_Summary", VISCODE %in% c(2, 66, 999)) %>%
    transmute(BID, ADURW = scan_date_DAYS_T0 / 7, suvr = suvr_cer) %>%
    distinct() %>% left_join(demo, by = "BID")
  ch <- lme_change(amy, "suvr")
  mild_ids <- median_split(subj_ids %>% left_join(ch, by = "BID"), "ch", mild_low = TRUE)
} else if (scenario == "amyloid_bl") {
  # lower baseline amyloid PET SUVr (cerebellar reference) = milder
  mild_ids <- median_split(subj_ids, "SUVRCER", mild_low = TRUE)
} else if (scenario == "hippo_ch") {
  # bilateral hippocampal volume residualized on baseline intracranial volume, A4 double-blind scans
  hip <- A4LEARN::imaging_volumetric_mri %>%
    filter(SUBSTUDY == "A4", !VISCODE %in% c(998), Date_DAYS_T0 / 7 < 300,
      LeftHippocampus > 0, RightHippocampus > 0, IntraCranialVolume > 0) %>%  # -4 = missing
    transmute(BID, ADURW = Date_DAYS_T0 / 7, vol = LeftHippocampus + RightHippocampus,
      icv = IntraCranialVolume) %>%
    left_join(demo, by = "BID") %>% na.omit()
  # residualized volume with ICV fixed at baseline: vol - b * (ICV_bl - mean ICV_bl), with b
  # from the baseline cross-sectional regression of volume on ICV. The adjustment is constant
  # within participant, so scan-to-scan ICV noise does not enter the change estimate.
  hip_bl <- hip %>% group_by(BID) %>% slice_min(ADURW, n = 1, with_ties = FALSE) %>% ungroup()
  b_icv <- coef(lm(vol ~ icv, data = hip_bl))[["icv"]]
  hip <- hip %>% left_join(hip_bl %>% select(BID, icv_bl = icv), by = "BID") %>%
    mutate(hip = vol - b_icv * (icv_bl - mean(hip_bl$icv)))
  cat(sprintf("hippo_ch: residualized on baseline ICV, b = %.5f per cm3 ICV\n", b_icv))
  # most participants have 2 scans, so the unstructured random-effects fit does not
  # converge; fit in years on a standardized scale with a pdDiag fallback
  sdy <- sd(hip$hip)
  hip <- hip %>% mutate(YR = ADURW / 52.18, yy = hip / sdy)
  f <- yy ~ (SEX + AGEYR + AAPOEGNPRSNFLG) * YR
  ctl <- lmeControl(maxIter = 200, msMaxIter = 500, niterEM = 100)
  m <- tryCatch(lme(f, random = ~ YR | BID, data = hip, control = ctl), error = function(e) {
    cat("hippo_ch: unstructured random effects failed; using pdDiag\n")
    lme(f, random = list(BID = pdDiag(~ YR)), data = hip, control = ctl) })
  nd <- hip %>% distinct(BID, SEX, AGEYR, AAPOEGNPRSNFLG)
  ch <- tibble(BID = nd$BID, ch = sdy * as.numeric(predict(m, newdata = mutate(nd, YR = 216 / 52.18)) -
                                                   predict(m, newdata = mutate(nd, YR = 0))))
  # less atrophy (less negative change) = milder
  mild_ids <- median_split(subj_ids %>% left_join(ch, by = "BID"), "ch", mild_low = FALSE)
} else if (scenario == "egfr_adj") {
  # CKD-EPI 2021 creatinine equation; creatinine matched to P-tau217 samples by visit
  cr <- A4LEARN::clrm_lab %>%
    filter(SUBSTUDY == "A4", grepl("Creatinine", LBTEST), !is.na(CNVRESN)) %>%
    group_by(BID, VISCODE) %>% summarise(scr = mean(CNVRESN), .groups = "drop")
  pt <- ptau217 %>% select(BID, VISCODE, ADURW, Ptau217, SEX, AGEYR, AAPOEGNPRSNFLG) %>%
    left_join(cr, by = c("BID", "VISCODE")) %>%
    mutate(fem = SEX == "Female", age_t = AGEYR + ADURW / 52.18,
      k = ifelse(fem, 0.7, 0.9), a = ifelse(fem, -0.241, -0.302),
      egfr = 142 * pmin(scr / k, 1)^a * pmax(scr / k, 1)^(-1.2) * 0.9938^age_t * ifelse(fem, 1.012, 1)) %>%
    filter(!is.na(egfr), !is.na(Ptau217))
  cat("eGFR summary:\n"); print(summary(pt$egfr))
  m <- lme(Ptau217 ~ (SEX + AGEYR + AAPOEGNPRSNFLG) * ADURW + egfr, random = ~ ADURW | BID,
    data = pt, control = lmeControl(opt = "optim"))
  print(summary(m)$tTable["egfr", ])
  nd <- pt %>% arrange(BID, ADURW) %>% group_by(BID) %>% slice(1) %>% ungroup() %>%
    select(BID, SEX, AGEYR, AAPOEGNPRSNFLG, egfr)   # eGFR held at baseline value
  ch <- tibble(BID = nd$BID, ch = as.numeric(predict(m, newdata = mutate(nd, ADURW = 216)) -
                                             predict(m, newdata = mutate(nd, ADURW = 0))))
  mild_ids <- median_split(subj_ids %>% left_join(ch, by = "BID"), "ch")
} else if (scenario == "placebo_only") {
  mild_ids <- median_split(subj_ids %>% filter(Sola == 0), "ptau217_216_ch")
} else if (scenario %in% c("ptau_bl_median", "pacc_stable", "cdr_stable")) {
  mild_ids <- make_mild_ids(scenario)
} else {
  mild_ids <- make_mild_ids("ptau_ch_median")
}
cat("mild ids:", nrow(mild_ids), "of", n_distinct(qs_pacc_cl$id), "\n")

## ---- simulation datasets (as in set-up-for-demo-single-pilot-trial-simulation) ----
COVS <- c("SUVRCER_z", "AGEYR_z", "AAPOEGNPRSNFLG", "Female", "EDCCNTU_z")
subj_base <- qs_pacc_cl %>%
  select(id, all_of(COVS), Y_bl, CDEVENT, CDTTE, Sola) %>%
  distinct() %>%
  rename(PACC_bl = Y_bl) %>%
  left_join(qs_cfi %>% select(id, Y_bl) %>% distinct() %>% rename(CFI_bl = Y_bl), by = "id") %>%
  left_join(qs_cdrsb %>% select(id, Y_bl) %>% distinct() %>% rename(CDRSB_bl = Y_bl), by = "id") %>%
  mutate(mild = id %in% mild_ids$id)
if (scenario == "placebo_only") subj_base <- subj_base %>% filter(Sola == 0)
dt_subj <- as.data.table(subj_base); setkey(dt_subj, id)
cat("resampling pool:", nrow(dt_subj), "participants;", sum(dt_subj$mild), "mild\n")

dt_pacc <- as.data.table(qs_pacc %>%
    select(id, AVISIT, ADURW, ASEQMMRM, ASEQNCS, QSVERSION, Y, Y_bl, Y_ch, CDAVISIT.next) %>%
    mutate(AVISIT = as.numeric(as.character(AVISIT)))); setkey(dt_pacc, id)
dt_cfi <- as.data.table(qs_cfi %>%
    select(id, AVISIT, ADURW, ASEQMMRM, ASEQNCS, Y, Y_bl, Y_ch, CDAVISIT.next) %>%
    mutate(AVISIT = as.numeric(as.character(AVISIT)))); setkey(dt_cfi, id)
dt_cdrsb <- as.data.table(qs_cdrsb %>%
    select(id, AVISIT, ADURW, ASEQMMRM, ASEQNCS, Y, Y_bl, Y_ch, CDAVISIT.next) %>%
    mutate(AVISIT = as.numeric(as.character(AVISIT)))); setkey(dt_cdrsb, id)

## ---- scenario options ----
if (scenario == "no_permute") options(sim.permute = FALSE)
if (scenario %in% c("smooth", "smooth_round")) {
  # within-participant residual SD from a random intercept and slope model per outcome
  resid_sd <- function(dt) {
    d <- as_tibble(dt) %>% filter(!is.na(Y), !is.na(ADURW)) %>% mutate(YR = ADURW / 52.18)
    # random intercept and slope; fall back to uncorrelated random effects if the
    # correlated fit fails (e.g. CDR-SB, which is mostly zero)
    m <- tryCatch(
      lme(Y ~ YR + I(YR^2), random = ~ YR | id, data = d, control = lmeControl(opt = "optim")),
      error = function(e) {
        message("correlated random effects failed; using pdDiag: ", conditionMessage(e))
        lme(Y ~ YR + I(YR^2), random = list(id = pdDiag(~ YR)), data = d,
          control = lmeControl(opt = "optim"))
      })
    m$sigma
  }
  sds <- c(PACC = resid_sd(dt_pacc), CFI = resid_sd(dt_cfi), CDRSB = resid_sd(dt_cdrsb))
  cat("smoothing SDs:\n"); print(sds)
  options(sim.smooth.sd = sds)
  if (scenario == "smooth_round") options(sim.smooth.round = list(
    CDRSB = c(step = 0.5, lo = 0, hi = 18), CFI = c(step = 0.5, lo = 0, hi = 30)))
}

n_total_trial <- 1173
alpha_grid <- if (mode == "pilot") PILOT_GRID else THETA_GRID[[scenario]]
reused <- NULL
if (mode %in% c("calib", "check")) {
  old <- local({load(pilot_file); sim_results})
  reused <- old %>% filter(alpha %in% alpha_grid, sim <= n_sims)
  if (mode == "check") {
    alpha_grid <- sort(unique(reused$alpha)); n_sims <- min(n_sims, 5L)
    reused <- reused %>% filter(sim <= n_sims)
    cat("check: rerunning alpha =", alpha_grid, "for trials 1 to", n_sims, "\n")
  } else {
    alpha_grid <- setdiff(alpha_grid, unique(reused$alpha))
    cat("calibrated grid; reusing alpha =", sort(unique(reused$alpha)), "; running alpha =", alpha_grid, "\n")
  }
}
cat("mode", mode, "; alpha =", alpha_grid, "; n_sims =", n_sims, "; output", if (save_results) out_file else "(not saved)", "\n")

## ---- run ----
# options() are not inherited by multisession workers; pass them explicitly
sim_opts <- options()[c("sim.permute", "sim.smooth.sd", "sim.smooth.round")]
sim_opts <- sim_opts[!sapply(sim_opts, is.null)]
cat("worker options:\n"); str(sim_opts)
t0 <- Sys.time()
n_workers <- max(1, future::availableCores() - 1)
future::plan(future::multisession, workers = n_workers)
sim_results <- tibble(alpha = alpha_grid) %>%
  mutate(sim = list(seq_len(n_sims))) %>%
  tidyr::unnest(sim) %>%
  mutate(res = future_map2(alpha, sim, ~ { options(sim_opts); sim_one(.x, .y) },
    .options = furrr::furrr_options(seed = TRUE,
      globals = c("sim_opts", "n_total_trial", "dt_subj", "mild_ids", "dt_pacc", "dt_cfi", "dt_cdrsb",
        "COVS", "ns21", "ns22", ".ADURW", "sim_one", "simulate_ids_weighted", "make_trt_probs",
        "build_trial_data", "smooth_clones", "analyze_trial2", "var_final"),
      packages = c("data.table", "tidyverse", "mmrm", "emmeans", "survival", "splines")))) %>%
  select(res) %>%
  unnest(res)
future::plan(future::sequential)
if (mode == "check") {
  j <- inner_join(reused, sim_results, by = c("Outcome", "Method", "alpha", "sim"))
  cat(sprintf("check: %d saved rows, %d rerun rows, %d matched; max |diff| estimate %.3g, SE %.3g, p %.3g\n",
    nrow(reused), nrow(sim_results), nrow(j), max(abs(j$estimate.x - j$estimate.y), na.rm = TRUE),
    max(abs(j$SE.x - j$SE.y), na.rm = TRUE), max(abs(j$p.value.x - j$p.value.y), na.rm = TRUE)))
  quit(save = "no")
}
if (!is.null(reused)) sim_results <- bind_rows(reused, sim_results) %>% arrange(alpha, sim)
attr(sim_results, "sim_opts") <- sim_opts
cat("elapsed:", format(Sys.time() - t0), "\n")
if (save_results) save(sim_results, scenario, mild_ids, n_sims, file = out_file)
print(sim_results %>% group_by(alpha) %>% summarise(prop_mild = mean(prop_mild_active)))
print(sim_results %>% group_by(Outcome, Method, alpha) %>%
  summarise(power = mean(p.value < 0.05 & (alpha == 0 | beneficial(Outcome, estimate)), na.rm = TRUE),
    .groups = "drop") %>%
  pivot_wider(names_from = alpha, values_from = power) %>% as.data.frame(), digits = 2)
