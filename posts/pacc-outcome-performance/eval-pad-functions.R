scale_vec <- function(x, ...){
  y <- scale(x, ...)
  sc <- attr(y, "scaled:center")
  ss <- attr(y, "scaled:scale")
  y <- y[,1]
  attr(y, "scaled:center") <- sc
  attr(y, "scaled:scale") <- ss
  y
}

theme_jama <- function(base_size = 10) {
  theme_bw(base_size = base_size) %+replace%
    theme(
      # Overall plot settings
      plot.title = element_text(size = base_size + 1, face = "bold", 
        hjust = 0, margin = margin(b = 10)),
      plot.subtitle = element_text(size = base_size, hjust = 0, 
        margin = margin(b = 10)),
      plot.caption = element_text(size = base_size - 1, hjust = 1, 
        margin = margin(t = 10)),
      
      # Axis settings
      axis.title = element_text(size = base_size, face = "bold"),
      axis.text = element_text(size = base_size - 1, color = "black"),
      axis.line = element_line(color = "black", linewidth = 0.5),
      axis.ticks = element_line(color = "black", linewidth = 0.5),
      
      # Panel settings
      panel.background = element_rect(fill = "white", color = NA),
      panel.border = element_blank(),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      
      # Legend settings
      legend.title = element_text(size = base_size, face = "bold"),
      legend.text = element_text(size = base_size - 1),
      legend.key = element_rect(fill = "white", color = NA),
      legend.background = element_rect(fill = "transparent", color = NA),
      legend.position = "bottom",
      
      # Strip settings (for facets)
      strip.background = element_blank(),
      strip.text = element_text(size = base_size - 2, face = "bold",
        vjust = 1, color = "black"),
      
      # Remove plot background
      plot.background = element_rect(fill = "white", color = NA)
    )
}

# JAMA-appropriate color palette (colorblind-friendly)
jama_colors <- c("#374E55", "#DF8F44", "#00A1D5", "#B24745", 
  "#79AF97", "#6A6599", "#80796B")

# Scale functions for easy use
scale_color_jama <- function(...) {
  scale_color_manual(values = jama_colors, ...)
}

scale_fill_jama <- function(...) {
  scale_fill_manual(values = jama_colors, ...)
}

# Example usage:
# ggplot(data, aes(x = x, y = y, color = group)) +
#   geom_point() +
#   theme_jama() +
#   scale_color_jama()

boxcox_f <- function(y) ((y+shift_constant)^lambda_optimal - 1) / lambda_optimal

reverse_boxcox <- function(pred_boxcox, lambda=lambda_optimal, 
  shift = shift_constant, center = 0, scale = 1) {
  pred_boxcox <- (pred_boxcox * scale) + center
  if (lambda == 0) {
    return(exp(pred_boxcox) - shift)
  } else {
    return((pred_boxcox * lambda + 1)^(1 / lambda) - shift)
  }
}

make_mild_ids <- function(strategy = c("ptau_ch_median", "pacc_stable", "cdr_stable",
  "ptau_bl_median")) {
  strategy <- match.arg(strategy)
  if (strategy == "ptau_ch_median") {
    tibble(id = qs_pacc_cl %>%
        distinct(id, ptau217_216_ch) %>%
        filter(ptau217_216_ch < median(ptau217_216_ch, na.rm = TRUE)) %>%
        pull(id) %>%
        unique())
  } else if (strategy == "ptau_bl_median") {
    tibble(id = qs_pacc_cl %>%
        distinct(id, Ptau217) %>%
        filter(Ptau217 < median(Ptau217, na.rm = TRUE)) %>%
        pull(id) %>%
        unique())
  } else if (strategy == "pacc_stable") {
    tibble(id = qs_pacc_cl %>%
        distinct(id, Class) %>%
        filter(Class == "Stable") %>%
        pull(id) %>%
        unique())
  } else if (strategy == "cdr_stable") {
    tibble(id = qs_pacc_cl %>%
        distinct(id, CDEVENT) %>%
        filter(CDEVENT == 0) %>%
        pull(id) %>%
        unique())
  } else {
    stop("Unknown strategy: ", strategy)
  }
}

make_trt_probs <- function(dt_subj, alpha) {
  w <- ifelse(dt_subj$mild, exp(alpha), 1)
  w / sum(w)
}

simulate_ids_weighted <- function(n_total = 1173, prop_trt = 0.5, alpha = 0, dt_subj, mild_ids) {
  n_trt <- round(n_total * prop_trt)
  n_ctl <- n_total - n_trt
  
  ids_all <- dt_subj$id
  
  ctl_ids <- sample(ids_all, size = n_ctl, replace = TRUE)
  
  if (alpha == 0) {
    trt_ids <- sample(ids_all, size = n_trt, replace = TRUE)
  } else {
    pr <- make_trt_probs(dt_subj, alpha)
    trt_ids <- sample(ids_all, size = n_trt, replace = TRUE, prob = pr)
  }
  
  out <- tibble(
    sid = seq_len(n_total),
    id = c(ctl_ids, trt_ids),
    active = c(rep(0L, n_ctl), rep(1L, n_trt))
  ) %>%
    mutate(
      Grp = factor(if_else(active == 1L, "Active", "Control"), levels = c("Control", "Active")),
      mild = id %in% mild_ids$id
    )
  
  out
}

#' build_trial_data
#'
#' @param ids_map returned by `simulate_ids_weighted`
#' @param dt_subj `data.table` of baseline covariates
#' @param dt_pacc `data.table` of longitudinal PACC
#' @param dt_cfi `data.table` of longitudinal CFI
#' @param dt_cdrsb `data.table` of longitudinal CDRSB
#'
#' @returns list of data.tables for simulation
#' @export
#'
#' @examples
build_trial_data <- function(ids_map, dt_subj, dt_pacc, dt_cfi, dt_cdrsb) {
  dt_map <- as.data.table(ids_map)
  setkey(dt_map, id)
  setkey(dt_subj, id)
  
  ## Join so dt_map columns (sid/active/Grp/mild) are preserved and dt_subj adds covariates
  ## This creates one row per sampled subject in the trial (sid), with subject covariates attached.
  dt_s <- dt_map[dt_subj, on = "id", allow.cartesian = TRUE, nomatch = 0L]
  
  ## Ensure types are as expected
  dt_s[, sid := factor(sid)]
  dt_s[, active := as.integer(active)]
  dt_s[, Grp := factor(ifelse(active == 1L, "Active", "Control"), levels = c("Control", "Active"))]
  dt_s[, mild := as.logical(mild)]
  
  ## Covariate permutation (approx randomization balance)
  ## options(sim.permute = FALSE) keeps covariates attached to each participant
  ## (ART revision sensitivity analysis, reviewer 1)
  nn <- nrow(dt_s)
  if (isTRUE(getOption("sim.permute", TRUE))) {
    for (vv in COVS) {
      if (vv %in% names(dt_s)) dt_s[[vv]] <- sample(dt_s[[vv]], nn)
    }
  }

  ## Smoothed bootstrap (ART revision, reviewer 1): options(sim.smooth.sd = c(PACC =, CFI =, CDRSB =))
  ## gives within-participant residual SDs. The first draw of each participant is used
  ## as is; repeat draws ("clones") get independent N(0, sd^2) noise added at every
  ## visit, including baseline. NULL (default) = no smoothing.
  smooth_sd <- getOption("sim.smooth.sd", NULL)
  ## options(sim.smooth.round = list(CDRSB = c(step =, lo =, hi =), CFI = ...)): round the
  ## perturbed clone scores to the scale's grid and truncate to its range. NULL = no rounding.
  smooth_round <- getOption("sim.smooth.round", NULL)
  ## Which copy of a repeatedly drawn participant stays unperturbed is chosen at random.
  ## (Taking the first row put the unperturbed copy mostly in one arm because dt_s is
  ## ordered by Grp, so clones were unevenly split between arms; harmless for mean-zero
  ## noise but biased once rounding and truncation give the noise a nonzero mean.)
  ## Only randomized when smoothing is on, so other scenarios reproduce exactly.
  if (is.null(smooth_sd)) {
    dt_s[, clone := seq_len(.N) > 1L, by = id]
  } else {
    dt_s[, clone := seq_len(.N) != sample.int(.N, 1L), by = id]
  }
  
  ## Compute group means and overall means for baseline shifting
  dt_bl <- unique(dt_s[, .(sid, Grp, PACC_bl, CFI_bl, CDRSB_bl)])
  
  dt_gm <- dt_bl[, .(
    PACC_gm = mean(PACC_bl, na.rm = TRUE),
    CFI_gm = mean(CFI_bl, na.rm = TRUE),
    CDRSB_gm = mean(CDRSB_bl, na.rm = TRUE)
  ), by = Grp]
  
  dt_om <- dt_bl[, .(
    PACC_om = mean(PACC_bl, na.rm = TRUE),
    CFI_om = mean(CFI_bl, na.rm = TRUE),
    CDRSB_om = mean(CDRSB_bl, na.rm = TRUE)
  )]
  
  dt_s <- merge(dt_s, dt_gm, by = "Grp", all.x = TRUE)
  
  dt_s[, `:=`(
    PACC_bl_adj = PACC_bl - PACC_gm + dt_om$PACC_om,
    CFI_bl_adj = CFI_bl - CFI_gm + dt_om$CFI_om,
    CDRSB_bl_adj = CDRSB_bl - CDRSB_gm + dt_om$CDRSB_om
  )]
  
  ## Long outcomes with baseline and mean shift, plus jitter to avoid duplicates
  
  pick_y <- function(dt) {
    y_candidates <- c("Y", "QSTRESN", "QSSTRESN", "value", "VALUE")
    y_col <- y_candidates[y_candidates %in% names(dt)][1]
    if (is.na(y_col)) stop("No outcome column found. Expected one of: ", paste(y_candidates, collapse = ", "))
    y_col
  }
  
  ## CDR-SB long outcomes
  dt_ls <- dt_cdrsb[dt_s, on = "id", allow.cartesian = TRUE]
  y_ls <- pick_y(dt_ls)
  dt_ls[, Y_adj := jitter(get(y_ls) - CDRSB_gm + dt_om$CDRSB_om)]
  dt_ls[, Y_bl_adj := CDRSB_bl_adj]
  if (!is.null(smooth_sd)) dt_ls <- smooth_clones(dt_ls, smooth_sd[["CDRSB"]], smooth_round[["CDRSB"]], y_ls)
  dt_ls[, Y_ch_adj := Y_adj - Y_bl_adj]
  dt_ls <- dt_ls[!is.na(ASEQNCS)]
  dt_ls[, `:=`(sid = factor(sid), AVISIT = factor(AVISIT), ASEQNCS = factor(as.numeric(ASEQNCS)))]
  
  ## PACC long outcomes
  dt_lp <- dt_pacc[dt_s, on = "id", allow.cartesian = TRUE]
  y_lp <- pick_y(dt_lp)
  dt_lp[, Y_adj := jitter(get(y_lp) - PACC_gm + dt_om$PACC_om)]
  dt_lp[, Y_bl_adj := PACC_bl_adj]
  if (!is.null(smooth_sd)) dt_lp <- smooth_clones(dt_lp, smooth_sd[["PACC"]])
  dt_lp[, Y_ch_adj := Y_adj - Y_bl_adj]
  dt_lp <- dt_lp[!is.na(ASEQNCS)]
  dt_lp[, `:=`(sid = factor(sid), AVISIT = factor(AVISIT), ASEQNCS = factor(as.numeric(ASEQNCS)))]
  
  ## CFI long outcomes
  dt_lc <- dt_cfi[dt_s, on = "id", allow.cartesian = TRUE]
  y_lc <- pick_y(dt_lc)
  dt_lc[, Y_adj := jitter(get(y_lc) - CFI_gm + dt_om$CFI_om)]
  dt_lc[, Y_bl_adj := CFI_bl_adj]
  if (!is.null(smooth_sd)) dt_lc <- smooth_clones(dt_lc, smooth_sd[["CFI"]], smooth_round[["CFI"]], y_lc)
  dt_lc[, Y_ch_adj := Y_adj - Y_bl_adj]
  dt_lc <- dt_lc[!is.na(ASEQNCS)]
  
  ## Survival dataset (subject-level)
  dt_surv <- unique(dt_s[, .(
    sid, active, Grp, mild, CDTTE, CDEVENT, Sola,
    SUVRCER_z, AGEYR_z, AAPOEGNPRSNFLG, Female, EDCCNTU_z,
    Y_bl = PACC_bl_adj
  )])
  
  dt_surv[, CDTTEj := jitter(CDTTE)]
  dt_surv[CDTTEj < 0, CDTTEj := abs(CDTTEj)]
  
  list(
    pacc_long = as_tibble(dt_lp),
    cfi_long = as_tibble(dt_lc),
    cdrsb_long = as_tibble(dt_ls),
    surv = as_tibble(dt_surv)
  )
}

# add N(0, sd^2) noise to every visit of cloned participants; baseline value
# (Y_bl_adj) receives the same noise as the participant's earliest visit
# grid = c(step, lo, hi): the perturbed observed score y + e is rounded to multiples of
# step and truncated to [lo, hi]; the noise is then redefined as that score minus y, so the
# arm mean shift and jitter already in Y_adj are kept
smooth_clones <- function(dt, sd, grid = NULL, y_col = "Y") {
  dt[, e := ifelse(clone, rnorm(.N, 0, sd), 0)]
  if (!is.null(grid)) {
    y0 <- dt[[y_col]]
    yr <- pmin(pmax(round((y0 + dt$e) / grid[["step"]]) * grid[["step"]], grid[["lo"]]), grid[["hi"]])
    dt[, e := ifelse(clone, yr - y0, 0)]
  }
  dt[, Y_adj := Y_adj + e]
  dt[, Y_bl_adj := Y_bl_adj + e[which.min(ADURW)], by = sid]
  dt[, e := NULL]
  dt
}

var_final <- function(fit) {
  vc <- mmrm::VarCorr(fit) 
  final_avisit <- colnames(vc) %>% as.numeric() %>% max(na.rm = TRUE) %>% as.character()
  vc[[final_avisit, final_avisit]]
}

# for large single pilot trial
analyze_large_pilot_trial <- function(dat, ns21, ns22) {
  pacc_mmrm <- dat$pacc_long %>%
    filter(!is.na(ASEQMMRM)) %>%
    mutate(AVISIT = factor(as.numeric(as.character(AVISIT))), sid = factor(sid))
  
  cfi_mmrm <- dat$cfi_long %>%
    filter(!is.na(ASEQMMRM)) %>%
    mutate(AVISIT = factor(as.numeric(as.character(AVISIT))), sid = factor(sid))
  
  cdrsb_mmrm <- dat$cdrsb_long %>%
    filter(!is.na(ASEQMMRM)) %>%
    mutate(AVISIT = factor(as.numeric(as.character(AVISIT))), sid = factor(sid))
  
  out <- list()
  
  safe_mmrm_contrast <- function(fit) {
    final_avisit <- colnames(mmrm::VarCorr(fit)) %>% as.numeric() %>% 
      max(na.rm = TRUE) %>% as.character()
    emm <- emmeans::emmeans(fit, specs = ~ active + AVISIT, at = list(AVISIT = final_avisit))
    cc <- emmeans::contrast(emm, method = "revpairwise")
    as_tibble(cc)
  }
  
  ## PACC change: MMRM
  out[["PACC change|MMRM"]] <- tryCatch({
    fit <- mmrm::mmrm(
      Y_ch_adj ~ AVISIT * (Y_bl_adj + active) + SUVRCER_z + AGEYR_z + AAPOEGNPRSNFLG +
        Female + EDCCNTU_z + csh(AVISIT | sid),
      data = pacc_mmrm
    )
    cc <- safe_mmrm_contrast(fit)
    tibble(
      Outcome = "PACC change", Method = "MMRM",
      estimate = cc$estimate, SE = cc$SE, p.value = cc$p.value, Var = var_final(fit)
    )
  }, error = function(e) tibble(Outcome = "PACC change", Method = "MMRM",
    estimate = NA_real_, SE = NA_real_, p.value = NA_real_, Var = NA_real_))
  
  ## PACC change: spline (2 df)
  out[["PACC change|Spline"]] <- tryCatch({
    fit <- mmrm::mmrm(
      Y_ch_adj ~ (I(ns21(ADURW)) + I(ns22(ADURW))) * (Y_bl_adj + active) +
        SUVRCER_z + AGEYR_z + AAPOEGNPRSNFLG + Female + EDCCNTU_z + QSVERSION +
        csh(AVISIT | sid),
      data = pacc_mmrm
    )
    emm <- emmeans::emmeans(fit, specs = ~ active + ADURW, at = list(ADURW = 216, QSVERSION = "A"))
    cc <- emmeans::contrast(emm, method = "revpairwise")
    cc <- as_tibble(cc)
    tibble(
      Outcome = "PACC change", Method = "Spline",
      estimate = cc$estimate, SE = cc$SE, p.value = cc$p.value, Var = var_final(fit)
    )
  }, error = function(e) tibble(Outcome = "PACC change", Method = "Spline",
    estimate = NA_real_, SE = NA_real_, p.value = NA_real_, Var = NA_real_))
  
  ## CFI change: MMRM
  out[["CFI change|MMRM"]] <- tryCatch({
    fit <- mmrm::mmrm(
      Y_ch_adj ~ AVISIT * (Y_bl_adj + active) + SUVRCER_z + AGEYR_z + AAPOEGNPRSNFLG +
        Female + EDCCNTU_z + csh(AVISIT | sid),
      data = cfi_mmrm
    )
    cc <- safe_mmrm_contrast(fit)
    tibble(
      Outcome = "CFI change", Method = "MMRM",
      estimate = cc$estimate, SE = cc$SE, p.value = cc$p.value, Var = var_final(fit)
    )
  }, error = function(e) tibble(Outcome = "CFI change", Method = "MMRM",
    estimate = NA_real_, SE = NA_real_, p.value = NA_real_, Var = NA_real_))
  
  ## CFI change: spline
  out[["CFI change|Spline"]] <- tryCatch({
    fit <- mmrm::mmrm(
      Y_ch_adj ~ (I(ns21(ADURW)) + I(ns22(ADURW))) * (Y_bl_adj + active) +
        SUVRCER_z + AGEYR_z + AAPOEGNPRSNFLG + Female + EDCCNTU_z + csh(AVISIT | sid),
      data = cfi_mmrm
    )
    emm <- emmeans::emmeans(fit, specs = ~ active + ADURW, at = list(ADURW = 216))
    cc <- emmeans::contrast(emm, method = "revpairwise")
    cc <- as_tibble(cc)
    tibble(
      Outcome = "CFI change", Method = "Spline",
      estimate = cc$estimate, SE = cc$SE, p.value = cc$p.value, Var = var_final(fit)
    )
  }, error = function(e) tibble(Outcome = "CFI change", Method = "Spline",
    estimate = NA_real_, SE = NA_real_, p.value = NA_real_, Var = NA_real_))
  
  ## CDR-SB change: MMRM
  out[["CDR-SB change|MMRM"]] <- tryCatch({
    fit <- mmrm::mmrm(
      Y_ch_adj ~ AVISIT * (Y_bl_adj + active) + SUVRCER_z + AGEYR_z + AAPOEGNPRSNFLG +
        Female + EDCCNTU_z + csh(AVISIT | sid),
      data = cdrsb_mmrm
    )
    cc <- safe_mmrm_contrast(fit)
    tibble(
      Outcome = "CDR-SB change", Method = "MMRM",
      estimate = cc$estimate, SE = cc$SE, p.value = cc$p.value, Var = var_final(fit)
    )
  }, error = function(e) tibble(Outcome = "CDR-SB change", Method = "MMRM",
    estimate = NA_real_, SE = NA_real_, p.value = NA_real_, Var = NA_real_))
  
  ## CDR-SB change: spline
  out[["CDR-SB change|Spline"]] <- tryCatch({
    fit <- mmrm::mmrm(
      Y_ch_adj ~ (I(ns21(ADURW)) + I(ns22(ADURW))) * (Y_bl_adj + active) +
        SUVRCER_z + AGEYR_z + AAPOEGNPRSNFLG + Female + EDCCNTU_z + csh(AVISIT | sid),
      data = cdrsb_mmrm
    )
    emm <- emmeans::emmeans(fit, specs = ~ active + ADURW, at = list(ADURW = 216))
    cc <- emmeans::contrast(emm, method = "revpairwise")
    cc <- as_tibble(cc)
    tibble(
      Outcome = "CDR-SB change", Method = "Spline",
      estimate = cc$estimate, SE = cc$SE, p.value = cc$p.value, Var = var_final(fit)
    )
  }, error = function(e) tibble(Outcome = "CDR-SB change", Method = "Spline",
    estimate = NA_real_, SE = NA_real_, p.value = NA_real_, Var = NA_real_))
  
  ## CDR Global progression: Cox
  out[["CDR-G|Cox"]] <- tryCatch({
    fit <- survival::coxph(
      survival::Surv(CDTTE, CDEVENT) ~ active + Y_bl + SUVRCER_z + AGEYR_z +
        AAPOEGNPRSNFLG + Female + EDCCNTU_z,
      data = dat$surv
    )
    sm <- summary(fit)$coef %>% as.data.frame() %>% tibble::rownames_to_column("term")
    rr <- sm %>% filter(term == "active") %>% slice(1)
    tibble(
      Outcome = "CDR-G", Method = "Cox",
      estimate = rr$coef, SE = rr$`se(coef)`, Z = rr$z,
      p.value = rr$`Pr(>|z|)`, Var = NA_real_
    )
  }, error = function(e) tibble(Outcome = "CDR-G", Method = "Cox",
    estimate = NA_real_, SE = NA_real_, p.value = NA_real_, Var = NA_real_))
  
  bind_rows(out)
}

# for actual simulations
analyze_trial2 <- function(dat, ns21, ns22) {
  # with spline models of raw values, including baseline
  pacc_long <- dat$pacc_long %>%
    filter(!is.na(ASEQNCS)) %>%
    mutate(ASEQNCS = factor(as.numeric(ASEQNCS)), sid = factor(sid))
  
  cfi_long <- dat$cfi_long %>%
    filter(!is.na(ASEQNCS), ASEQNCS != 6) %>%
    mutate(ASEQNCS = factor(as.numeric(ASEQNCS)), sid = factor(sid))
  
  cdrsb_long <- dat$cdrsb_long %>%
    filter(!is.na(ASEQNCS), ASEQNCS != 6) %>%
    mutate(ASEQNCS = factor(as.numeric(ASEQNCS)), sid = factor(sid))
  
  pacc_mmrm <- dat$pacc_long %>%
    filter(!is.na(ASEQMMRM)) %>%
    mutate(AVISIT = factor(as.numeric(as.character(AVISIT))), sid = factor(sid))
  
  cfi_mmrm <- dat$cfi_long %>%
    filter(!is.na(ASEQMMRM)) %>%
    mutate(AVISIT = factor(as.numeric(as.character(AVISIT))), sid = factor(sid))
  
  cdrsb_mmrm <- dat$cdrsb_long %>%
    filter(!is.na(ASEQMMRM)) %>%
    mutate(AVISIT = factor(as.numeric(as.character(AVISIT))), sid = factor(sid))
  
  out <- list()
  
  safe_mmrm_contrast <- function(fit) {
    final_avisit <- colnames(mmrm::VarCorr(fit)) %>% as.numeric() %>% 
      max(na.rm = TRUE) %>% as.character()
    emm <- emmeans::emmeans(fit, specs = ~ active + AVISIT, at = list(AVISIT = final_avisit))
    cc <- emmeans::contrast(emm, method = "revpairwise")
    as_tibble(cc)
  }
  
  ## PACC change: MMRM
  out[["PACC change|MMRM"]] <- tryCatch({
    fit <- mmrm::mmrm(
      Y_ch_adj ~ AVISIT * (Y_bl_adj + active) + SUVRCER_z + AGEYR_z + AAPOEGNPRSNFLG +
        Female + EDCCNTU_z + us(AVISIT | sid),
      data = pacc_mmrm
    )
    cc <- safe_mmrm_contrast(fit)
    tibble(
      Outcome = "PACC change", Method = "MMRM",
      estimate = cc$estimate, SE = cc$SE, p.value = cc$p.value, Var = var_final(fit)
    )
  }, error = function(e) tibble(Outcome = "PACC change", Method = "MMRM",
    estimate = NA_real_, SE = NA_real_, p.value = NA_real_, Var = NA_real_))
  
  ## PACC change: spline (2 df)
  out[["PACC change|Spline"]] <- tryCatch({
    fit <- mmrm::mmrm(
      Y_ch_adj ~ (I(ns21(ADURW)) + I(ns22(ADURW))) * (Y_bl_adj + active) +
        SUVRCER_z + AGEYR_z + AAPOEGNPRSNFLG + Female + EDCCNTU_z + QSVERSION +
        us(AVISIT | sid),
      data = pacc_mmrm
    )
    emm <- emmeans::emmeans(fit, specs = ~ active + ADURW, at = list(ADURW = 216, QSVERSION = "A"))
    cc <- emmeans::contrast(emm, method = "revpairwise")
    cc <- as_tibble(cc)
    tibble(
      Outcome = "PACC change", Method = "Spline",
      estimate = cc$estimate, SE = cc$SE, p.value = cc$p.value, Var = var_final(fit)
    )
  }, error = function(e) tibble(Outcome = "PACC change", Method = "Spline",
    estimate = NA_real_, SE = NA_real_, p.value = NA_real_, Var = NA_real_))
  
  ## PACC: spline (2 df)
  out[["PACC|Spline"]] <- tryCatch({
    fit <- mmrm::mmrm(
      Y_adj ~ I(ns21(ADURW)) + I(ns22(ADURW)) +
        (I(ns21(ADURW)) + I(ns22(ADURW))):active +
        SUVRCER_z + AGEYR_z + AAPOEGNPRSNFLG + Female + EDCCNTU_z + QSVERSION +
        us(ASEQNCS | sid),
      data = pacc_long
    )
    emm <- emmeans::emmeans(fit, specs = ~ active + ADURW, at = list(ADURW = 216, QSVERSION = "A"))
    cc <- emmeans::contrast(emm, method = "revpairwise")
    cc <- as_tibble(cc)
    tibble(
      Outcome = "PACC", Method = "Spline",
      estimate = cc$estimate, SE = cc$SE, p.value = cc$p.value, Var = var_final(fit)
    )
  }, error = function(e) tibble(Outcome = "PACC", Method = "Spline",
    estimate = NA_real_, SE = NA_real_, p.value = NA_real_, Var = NA_real_))
  
  ## CFI change: MMRM
  out[["CFI change|MMRM"]] <- tryCatch({
    fit <- mmrm::mmrm(
      Y_ch_adj ~ AVISIT * (Y_bl_adj + active) + SUVRCER_z + AGEYR_z + AAPOEGNPRSNFLG +
        Female + EDCCNTU_z + us(AVISIT | sid),
      data = cfi_mmrm
    )
    cc <- safe_mmrm_contrast(fit)
    tibble(
      Outcome = "CFI change", Method = "MMRM",
      estimate = cc$estimate, SE = cc$SE, p.value = cc$p.value, Var = var_final(fit)
    )
  }, error = function(e) tibble(Outcome = "CFI change", Method = "MMRM",
    estimate = NA_real_, SE = NA_real_, p.value = NA_real_, Var = NA_real_))
  
  ## CFI change: spline
  out[["CFI change|Spline"]] <- tryCatch({
    fit <- mmrm::mmrm(
      Y_ch_adj ~ (I(ns21(ADURW)) + I(ns22(ADURW))) * (Y_bl_adj + active) +
        SUVRCER_z + AGEYR_z + AAPOEGNPRSNFLG + Female + EDCCNTU_z + us(AVISIT | sid),
      data = cfi_mmrm
    )
    emm <- emmeans::emmeans(fit, specs = ~ active + ADURW, at = list(ADURW = 216))
    cc <- emmeans::contrast(emm, method = "revpairwise")
    cc <- as_tibble(cc)
    tibble(
      Outcome = "CFI change", Method = "Spline",
      estimate = cc$estimate, SE = cc$SE, p.value = cc$p.value, Var = var_final(fit)
    )
  }, error = function(e) tibble(Outcome = "CFI change", Method = "Spline",
    estimate = NA_real_, SE = NA_real_, p.value = NA_real_, Var = NA_real_))
  
  ## CFI: spline
  out[["CFI|Spline"]] <- tryCatch({
    fit <- mmrm::mmrm(
      Y_adj ~ I(ns21(ADURW)) + I(ns22(ADURW)) +
        (I(ns21(ADURW)) + I(ns22(ADURW))) : active +
        SUVRCER_z + AGEYR_z + AAPOEGNPRSNFLG + Female + EDCCNTU_z + us(ASEQNCS | sid),
      data = cfi_long
    )
    emm <- emmeans::emmeans(fit, specs = ~ active + ADURW, at = list(ADURW = 216))
    cc <- emmeans::contrast(emm, method = "revpairwise")
    cc <- as_tibble(cc)
    tibble(
      Outcome = "CFI", Method = "Spline",
      estimate = cc$estimate, SE = cc$SE, p.value = cc$p.value, Var = var_final(fit)
    )
  }, error = function(e) tibble(Outcome = "CFI", Method = "Spline",
    estimate = NA_real_, SE = NA_real_, p.value = NA_real_, Var = NA_real_))
  
  ## CDR-SB change: MMRM
  out[["CDR-SB change|MMRM"]] <- tryCatch({
    fit <- mmrm::mmrm(
      Y_ch_adj ~ AVISIT * (Y_bl_adj + active) + SUVRCER_z + AGEYR_z + AAPOEGNPRSNFLG +
        Female + EDCCNTU_z + us(AVISIT | sid),
      data = cdrsb_mmrm
    )
    cc <- safe_mmrm_contrast(fit)
    tibble(
      Outcome = "CDR-SB change", Method = "MMRM",
      estimate = cc$estimate, SE = cc$SE, p.value = cc$p.value, Var = var_final(fit)
    )
  }, error = function(e) tibble(Outcome = "CDR-SB change", Method = "MMRM",
    estimate = NA_real_, SE = NA_real_, p.value = NA_real_, Var = NA_real_))
  
  ## CDR-SB change: spline
  out[["CDR-SB change|Spline"]] <- tryCatch({
    fit <- mmrm::mmrm(
      Y_ch_adj ~ (I(ns21(ADURW)) + I(ns22(ADURW))) * (Y_bl_adj + active) +
        SUVRCER_z + AGEYR_z + AAPOEGNPRSNFLG + Female + EDCCNTU_z + us(AVISIT | sid),
      data = cdrsb_mmrm
    )
    emm <- emmeans::emmeans(fit, specs = ~ active + ADURW, at = list(ADURW = 216))
    cc <- emmeans::contrast(emm, method = "revpairwise")
    cc <- as_tibble(cc)
    tibble(
      Outcome = "CDR-SB change", Method = "Spline",
      estimate = cc$estimate, SE = cc$SE, p.value = cc$p.value, Var = var_final(fit)
    )
  }, error = function(e) tibble(Outcome = "CDR-SB change", Method = "Spline",
    estimate = NA_real_, SE = NA_real_, p.value = NA_real_, Var = NA_real_))
  
  ## CDR-SB: spline
  out[["CDR-SB|Spline"]] <- tryCatch({
    fit <- mmrm::mmrm(
      Y_adj ~ I(ns21(ADURW)) + I(ns22(ADURW)) +
        (I(ns21(ADURW)) + I(ns22(ADURW))) : active +
        SUVRCER_z + AGEYR_z + AAPOEGNPRSNFLG + Female + EDCCNTU_z + us(ASEQNCS | sid),
      data = cdrsb_long
    )
    emm <- emmeans::emmeans(fit, specs = ~ active + ADURW, at = list(ADURW = 216))
    cc <- emmeans::contrast(emm, method = "revpairwise")
    cc <- as_tibble(cc)
    tibble(
      Outcome = "CDR-SB", Method = "Spline",
      estimate = cc$estimate, SE = cc$SE, p.value = cc$p.value, Var = var_final(fit)
    )
  }, error = function(e) tibble(Outcome = "CDR-SB", Method = "Spline",
    estimate = NA_real_, SE = NA_real_, p.value = NA_real_, Var = NA_real_))
  
  ## CDR Global progression: Cox
  out[["CDR-G|Cox"]] <- tryCatch({
    fit <- survival::coxph(
      survival::Surv(CDTTE, CDEVENT) ~ active + Y_bl + SUVRCER_z + AGEYR_z +
        AAPOEGNPRSNFLG + Female + EDCCNTU_z,
      data = dat$surv
    )
    sm <- summary(fit)$coef %>% as.data.frame() %>% tibble::rownames_to_column("term")
    rr <- sm %>% filter(term == "active") %>% slice(1)
    tibble(
      Outcome = "CDR-G", Method = "Cox",
      estimate = rr$coef, SE = rr$`se(coef)`, Z = rr$z,
      p.value = rr$`Pr(>|z|)`, Var = NA_real_
    )
  }, error = function(e) tibble(Outcome = "CDR-G", Method = "Cox",
    estimate = NA_real_, SE = NA_real_, p.value = NA_real_, Var = NA_real_))
  
  bind_rows(out)
}

# for actual simulations: fix nas in cdr and cfi splines
analyze_trial3 <- function(dat, ns21, ns22, outcome, method) {
  # with spline models of raw values, including baseline
  pacc_long <- dat$pacc_long %>%
    filter(!is.na(ASEQNCS)) %>%
    mutate(ASEQNCS = factor(as.numeric(ASEQNCS)), sid = factor(sid))
  
  cfi_long <- dat$cfi_long %>%
    filter(!is.na(ASEQNCS)) %>%
    mutate(ASEQNCS = factor(as.numeric(ASEQNCS)), sid = factor(sid))
  
  cdrsb_long <- dat$cdrsb_long %>%
    filter(!is.na(ASEQNCS)) %>%
    mutate(ASEQNCS = factor(as.numeric(ASEQNCS)), sid = factor(sid))
  
  pacc_mmrm <- dat$pacc_long %>%
    filter(!is.na(ASEQMMRM)) %>%
    mutate(AVISIT = factor(as.numeric(as.character(AVISIT))), sid = factor(sid))
  
  cfi_mmrm <- dat$cfi_long %>%
    filter(!is.na(ASEQMMRM)) %>%
    mutate(AVISIT = factor(as.numeric(as.character(AVISIT))), sid = factor(sid))
  
  cdrsb_mmrm <- dat$cdrsb_long %>%
    filter(!is.na(ASEQMMRM)) %>%
    mutate(AVISIT = factor(as.numeric(as.character(AVISIT))), sid = factor(sid))
  
  out <- list()
  
  safe_mmrm_contrast <- function(fit) {
    final_avisit <- colnames(mmrm::VarCorr(fit)) %>% as.numeric() %>% 
      max(na.rm = TRUE) %>% as.character()
    emm <- emmeans::emmeans(fit, specs = ~ active + AVISIT, at = list(AVISIT = final_avisit))
    cc <- emmeans::contrast(emm, method = "revpairwise")
    as_tibble(cc)
  }
  
  ## PACC change: MMRM
  if(outcome == "PACC change" && method == "MMRM")
  out[["PACC change|MMRM"]] <- tryCatch({
    fit <- mmrm::mmrm(
      Y_ch_adj ~ AVISIT * (Y_bl_adj + active) + SUVRCER_z + AGEYR_z + AAPOEGNPRSNFLG +
        Female + EDCCNTU_z + csh(AVISIT | sid),
      data = pacc_mmrm
    )
    cc <- safe_mmrm_contrast(fit)
    tibble(
      Outcome = "PACC change", Method = "MMRM",
      estimate = cc$estimate, SE = cc$SE, p.value = cc$p.value, Var = var_final(fit)
    )
  }, error = function(e) tibble(Outcome = "PACC change", Method = "MMRM",
    estimate = NA_real_, SE = NA_real_, p.value = NA_real_, Var = NA_real_))
  
  ## PACC change: spline (2 df)
  if(outcome == "PACC change" && method == "Spline")
    out[["PACC change|Spline"]] <- tryCatch({
    fit <- mmrm::mmrm(
      Y_ch_adj ~ (I(ns21(ADURW)) + I(ns22(ADURW))) * (Y_bl_adj + active) +
        SUVRCER_z + AGEYR_z + AAPOEGNPRSNFLG + Female + EDCCNTU_z + QSVERSION +
        csh(AVISIT | sid),
      data = pacc_mmrm
    )
    emm <- emmeans::emmeans(fit, specs = ~ active + ADURW, at = list(ADURW = 216, QSVERSION = "A"))
    cc <- emmeans::contrast(emm, method = "revpairwise")
    cc <- as_tibble(cc)
    tibble(
      Outcome = "PACC change", Method = "Spline",
      estimate = cc$estimate, SE = cc$SE, p.value = cc$p.value, Var = var_final(fit)
    )
  }, error = function(e) tibble(Outcome = "PACC change", Method = "Spline",
    estimate = NA_real_, SE = NA_real_, p.value = NA_real_, Var = NA_real_))
  
  ## PACC: spline (2 df)
  if(outcome == "PACC" && method == "Spline")
  out[["PACC|Spline"]] <- tryCatch({
    fit <- mmrm::mmrm(
      Y_adj ~ I(ns21(ADURW)) + I(ns22(ADURW)) +
        (I(ns21(ADURW)) + I(ns22(ADURW))):active +
        SUVRCER_z + AGEYR_z + AAPOEGNPRSNFLG + Female + EDCCNTU_z + QSVERSION +
        csh(ASEQNCS | sid),
      data = pacc_long
    )
    emm <- emmeans::emmeans(fit, specs = ~ active + ADURW, at = list(ADURW = 216, QSVERSION = "A"))
    cc <- emmeans::contrast(emm, method = "revpairwise")
    cc <- as_tibble(cc)
    tibble(
      Outcome = "PACC", Method = "Spline",
      estimate = cc$estimate, SE = cc$SE, p.value = cc$p.value, Var = var_final(fit)
    )
  }, error = function(e) tibble(Outcome = "PACC", Method = "Spline",
    estimate = NA_real_, SE = NA_real_, p.value = NA_real_, Var = NA_real_))
  
  ## CFI change: MMRM
  if(outcome == "CFI change" && method == "MMRM")
  out[["CFI change|MMRM"]] <- tryCatch({
    fit <- mmrm::mmrm(
      Y_ch_adj ~ AVISIT * (Y_bl_adj + active) + SUVRCER_z + AGEYR_z + AAPOEGNPRSNFLG +
        Female + EDCCNTU_z + csh(AVISIT | sid),
      data = cfi_mmrm
    )
    cc <- safe_mmrm_contrast(fit)
    tibble(
      Outcome = "CFI change", Method = "MMRM",
      estimate = cc$estimate, SE = cc$SE, p.value = cc$p.value, Var = var_final(fit)
    )
  }, error = function(e) tibble(Outcome = "CFI change", Method = "MMRM",
    estimate = NA_real_, SE = NA_real_, p.value = NA_real_, Var = NA_real_))
  
  ## CFI change: spline
  if(outcome == "CFI change" && method == "Spline")
  out[["CFI change|Spline"]] <- tryCatch({
    fit <- mmrm::mmrm(
      Y_ch_adj ~ (I(ns21(ADURW)) + I(ns22(ADURW))) * (Y_bl_adj + active) +
        SUVRCER_z + AGEYR_z + AAPOEGNPRSNFLG + Female + EDCCNTU_z + csh(AVISIT | sid),
      data = cfi_mmrm
    )
    emm <- emmeans::emmeans(fit, specs = ~ active + ADURW, at = list(ADURW = 216))
    cc <- emmeans::contrast(emm, method = "revpairwise")
    cc <- as_tibble(cc)
    tibble(
      Outcome = "CFI change", Method = "Spline",
      estimate = cc$estimate, SE = cc$SE, p.value = cc$p.value, Var = var_final(fit)
    )
  }, error = function(e) tibble(Outcome = "CFI change", Method = "Spline",
    estimate = NA_real_, SE = NA_real_, p.value = NA_real_, Var = NA_real_))
  
  ## CFI: spline
  if(outcome == "CFI" && method == "Spline")
  out[["CFI|Spline"]] <- tryCatch({
    fit <- mmrm::mmrm(
      Y_adj ~ I(ns21(ADURW)) + I(ns22(ADURW)) +
        (I(ns21(ADURW)) + I(ns22(ADURW))) : active +
        SUVRCER_z + AGEYR_z + AAPOEGNPRSNFLG + Female + EDCCNTU_z + csh(ASEQNCS | sid),
      data = cfi_long
    )
    emm <- emmeans::emmeans(fit, specs = ~ active + ADURW, at = list(ADURW = 216))
    cc <- emmeans::contrast(emm, method = "revpairwise")
    cc <- as_tibble(cc)
    tibble(
      Outcome = "CFI", Method = "Spline",
      estimate = cc$estimate, SE = cc$SE, p.value = cc$p.value, Var = var_final(fit)
    )
  }, error = function(e) tibble(Outcome = "CFI", Method = "Spline",
    estimate = NA_real_, SE = NA_real_, p.value = NA_real_, Var = NA_real_))
  
  ## CDR-SB change: MMRM
  if(outcome == "CDR-SB change" && method == "MMRM")
  out[["CDR-SB change|MMRM"]] <- tryCatch({
    fit <- mmrm::mmrm(
      Y_ch_adj ~ AVISIT * (Y_bl_adj + active) + SUVRCER_z + AGEYR_z + AAPOEGNPRSNFLG +
        Female + EDCCNTU_z + csh(AVISIT | sid),
      data = cdrsb_mmrm
    )
    cc <- safe_mmrm_contrast(fit)
    tibble(
      Outcome = "CDR-SB change", Method = "MMRM",
      estimate = cc$estimate, SE = cc$SE, p.value = cc$p.value, Var = var_final(fit)
    )
  }, error = function(e) tibble(Outcome = "CDR-SB change", Method = "MMRM",
    estimate = NA_real_, SE = NA_real_, p.value = NA_real_, Var = NA_real_))
  
  ## CDR-SB change: Spline
  if(outcome == "CDR-SB change" && method == "Spline")
  out[["CDR-SB change|Spline"]] <- tryCatch({
    fit <- mmrm::mmrm(
      Y_ch_adj ~ (I(ns21(ADURW)) + I(ns22(ADURW))) * (Y_bl_adj + active) +
        SUVRCER_z + AGEYR_z + AAPOEGNPRSNFLG + Female + EDCCNTU_z + csh(AVISIT | sid),
      data = cdrsb_mmrm
    )
    emm <- emmeans::emmeans(fit, specs = ~ active + ADURW, at = list(ADURW = 216))
    cc <- emmeans::contrast(emm, method = "revpairwise")
    cc <- as_tibble(cc)
    tibble(
      Outcome = "CDR-SB change", Method = "Spline",
      estimate = cc$estimate, SE = cc$SE, p.value = cc$p.value, Var = var_final(fit)
    )
  }, error = function(e) tibble(Outcome = "CDR-SB change", Method = "Spline",
    estimate = NA_real_, SE = NA_real_, p.value = NA_real_, Var = NA_real_))
  
  ## CDR-SB: spline
  if(outcome == "CDR-SB" && method == "Spline")
  out[["CDR-SB|Spline"]] <- tryCatch({
    fit <- mmrm::mmrm(
      Y_adj ~ I(ns21(ADURW)) + I(ns22(ADURW)) +
        (I(ns21(ADURW)) + I(ns22(ADURW))) : active +
        SUVRCER_z + AGEYR_z + AAPOEGNPRSNFLG + Female + EDCCNTU_z + csh(ASEQNCS | sid),
      data = cdrsb_long
    )
    emm <- emmeans::emmeans(fit, specs = ~ active + ADURW, at = list(ADURW = 216))
    cc <- emmeans::contrast(emm, method = "revpairwise")
    cc <- as_tibble(cc)
    tibble(
      Outcome = "CDR-SB", Method = "Spline",
      estimate = cc$estimate, SE = cc$SE, p.value = cc$p.value, Var = var_final(fit)
    )
  }, error = function(e) tibble(Outcome = "CDR-SB", Method = "Spline",
    estimate = NA_real_, SE = NA_real_, p.value = NA_real_, Var = NA_real_))
  
  ## CDR Global progression: Cox
  if(outcome == "CDR-G" && method == "Cox")
  out[["CDR-G|Cox"]] <- tryCatch({
    fit <- survival::coxph(
      survival::Surv(CDTTE, CDEVENT) ~ active + Y_bl + SUVRCER_z + AGEYR_z +
        AAPOEGNPRSNFLG + Female + EDCCNTU_z,
      data = dat$surv
    )
    sm <- summary(fit)$coef %>% as.data.frame() %>% tibble::rownames_to_column("term")
    rr <- sm %>% filter(term == "active") %>% slice(1)
    tibble(
      Outcome = "CDR-G", Method = "Cox",
      estimate = rr$coef, SE = rr$`se(coef)`, Z = rr$z,
      p.value = rr$`Pr(>|z|)`, Var = NA_real_
    )
  }, error = function(e) tibble(Outcome = "CDR-G", Method = "Cox",
    estimate = NA_real_, SE = NA_real_, p.value = NA_real_, Var = NA_real_))
  
  bind_rows(out) %>%
    mutate(cov = 'csh')
}

pilot_one <- function(alpha, analyze = TRUE) {
  ids_map <- simulate_ids_weighted(n_total = pilot_n, alpha = alpha, 
    dt_subj = dt_subj, mild_ids = mild_ids)
  dat <- build_trial_data(ids_map, dt_subj = dt_subj, dt_pacc = dt_pacc, 
    dt_cfi = dt_cfi, dt_cdrsb = dt_cdrsb)
  
  prop_mild_active <- ids_map %>% filter(active == 1L) %>% 
    summarise(p = mean(mild)) %>% pull(p)
  prop_mild_control <- ids_map %>% filter(active == 0L) %>% 
    summarise(p = mean(mild)) %>% pull(p)
  event_rate <- dat$surv %>% summarise(er = mean(CDEVENT, na.rm = TRUE)) %>% 
    pull(er)
  retention <- table(dat$pacc_long$AVISIT)[['60']]/pilot_n
  if(analyze){
    est <- analyze_large_pilot_trial(dat, ns21 = ns21, ns22 = ns22)
  } else {
    est <- NULL
  }
  
  est %>% bind_cols(
    tibble(
      alpha = alpha,
      prop_mild_active = prop_mild_active,
      prop_mild_control = prop_mild_control,
      retention = retention,
      event_rate = event_rate))
}

# alpha_test <- 4
# ids_map <- simulate_ids_weighted(n_total = pilot_n, alpha = alpha_test, dt_subj = dt_subj, mild_ids = mild_ids)
# dat <- build_trial_data(ids_map, dt_subj = dt_subj, dt_pacc = dt_pacc, dt_cfi = dt_cfi, dt_cdrsb = dt_cdrsb)
# ggplot(dat$pacc_long, aes(x=ADURW, y=Y_ch_adj)) +
#   geom_smooth(aes(color = Grp))
# est <- analyze_trial(dat, ns21 = ns21, ns22 = ns22)

sim_one <- function(alpha, sim_id) {
  set.seed(20260000 + sim_id)
  ids_map <- simulate_ids_weighted(n_total = n_total_trial, alpha = alpha, dt_subj = dt_subj, mild_ids = mild_ids)
  dat <- build_trial_data(ids_map, dt_subj = dt_subj, dt_pacc = dt_pacc, dt_cfi = dt_cfi, dt_cdrsb = dt_cdrsb)
  res <- analyze_trial2(dat, ns21 = ns21, ns22 = ns22)
  prop_mild_active <- ids_map %>% filter(active == 1L) %>% summarise(p = mean(mild)) %>% pull(p)
  
  res %>%
    mutate(alpha = alpha, sim = sim_id, prop_mild_active = prop_mild_active)
}

sim_one_fix <- function(alpha, sim_id, outcome, method) {
  set.seed(20260000 + sim_id)
  ids_map <- simulate_ids_weighted(n_total = n_total_trial, alpha = alpha, dt_subj = dt_subj, mild_ids = mild_ids)
  dat <- build_trial_data(ids_map, dt_subj = dt_subj, dt_pacc = dt_pacc, dt_cfi = dt_cfi, dt_cdrsb = dt_cdrsb)
  res <- analyze_trial3(dat, ns21 = ns21, ns22 = ns22, outcome = outcome, method = method)
  prop_mild_active <- ids_map %>% filter(active == 1L) %>% summarise(p = mean(mild)) %>% pull(p)
  
  res %>%
    mutate(alpha = alpha, sim = sim_id, prop_mild_active = prop_mild_active)
}

interp_curve_loess <- function(df, n = 200, span = 0.75, degree = 1, family = "gaussian") {
  xout <- seq(min(df$prop_mild_active), max(df$prop_mild_active), length.out = n)
  
  fit <- tryCatch(
    stats::loess(
      value ~ prop_mild_active,
      data = df,
      span = span,
      degree = degree,
      family = family
    ),
    error = function(e) NULL
  )
  
  if (is.null(fit)) {
    yout <- stats::approx(
      x = df$prop_mild_active,
      y = df$value,
      xout = xout,
      ties = "ordered"
    )$y
    
    return(tibble::tibble(prop_mild_active = xout, value = yout))
  }
  
  yout <- stats::predict(fit, newdata = tibble::tibble(prop_mild_active = xout))
  
  tibble::tibble(prop_mild_active = xout, value = as.numeric(yout))
}

# schematic figure helpers ----

## Styling helper for thumbnail look
thumb_theme <- function() {
  theme_minimal(base_size = 10) +
    theme(
      legend.position = "none",
      panel.grid.minor = element_blank(),
      plot.title = element_text(size = 10, face = "bold"),
      plot.subtitle = element_text(size = 9),
      axis.title = element_text(size = 9),
      axis.text = element_text(size = 8),
      plot.margin = margin(4, 6, 4, 6),
      panel.border = element_rect(color = "grey50", fill = NA, linewidth = 0.4)
    )
}

thumb_pad <- function(p, m = 10) {
  p + coord_cartesian(clip = "off") +
    theme(
      plot.margin = margin(m, m, m, m),
      panel.spacing = unit(0.6, "lines"),
      plot.background = element_rect(fill = "white", color = NA)
    )
}

draw_arrow <- function(x1, y1, x2, y2,
  arrow = grid::arrow(length = unit(0.02, "npc"), type = "closed"),
  color = "black", linewidth = 0.6, linetype = 1, ...) {
  cowplot::draw_line(
    x = c(x1, x2), y = c(y1, y2),
    arrow = arrow, color = color, size = linewidth, linetype = linetype, ...
  )
}

draw_circle_label <- function(x, y, label = "R", r = 0.03,
  line_col = "black", fill_col = "white",
  text_col = "black", text_size = 12, line_width = 2) {
  grob <- grid::grobTree(
    grid::circleGrob(
      x = unit(x, "npc"), y = unit(y, "npc"), r = unit(r, "npc"),
      gp = gpar(col = line_col, fill = fill_col, lwd = line_width)
    ),
    grid::textGrob(
      label,
      x = unit(x, "npc"), y = unit(y, "npc"),
      gp = gpar(col = text_col, fontsize = text_size, fontface = "bold")
    )
  )
  cowplot::draw_grob(grob, x = 0, y = 0, width = 1, height = 1)
}

draw_curve <- function(x1, y1, x2, y2,
  curvature = 0.25,
  color = "black", fill = "black", linewidth = 2,
  arrow_len = 0.02) {
  grob <- grid::curveGrob(
    x1 = unit(x1, "npc"), y1 = unit(y1, "npc"),
    x2 = unit(x2, "npc"), y2 = unit(y2, "npc"),
    curvature = curvature,
    arrow = grid::arrow(length = unit(arrow_len, "npc"), type = "closed"),
    gp = gpar(col = color, fill = fill, lwd = linewidth)
  )
  cowplot::draw_grob(grob, x = 0, y = 0, width = 1, height = 1)
}

# TRUE when a simulated treatment estimate (active minus control) favors the active arm.
# Higher PACC is better; higher CDR-SB, CFI, and CDR Global hazard are worse.
beneficial <- function(Outcome, estimate) ifelse(grepl("^PACC", Outcome), estimate > 0, estimate < 0)
