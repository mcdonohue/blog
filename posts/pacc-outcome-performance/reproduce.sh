#!/bin/zsh
# Reproduce every result in index.qmd from the A4 and LEARN data.
#
# Requirements: R with the packages loaded in the manuscript's setup chunk, including
# A4LEARN (https://www.a4studydata.org); Quarto; a TeX distribution for the PDF.
#
# Run in a copy of this directory that contains the code (index.qmd,
# eval-pad-functions.R, step1-fits.R, step3-sims.R, references.bib,
# american-medical-association.csl) but none of the derived .rdata/.rds/.png files. Steps
# whose output already exists are skipped, so an interrupted run can be resumed.
#
#   ./reproduce.sh            steps 1 to 3 (about 30 hours on 8 cores)
#   ./reproduce.sh --pilots   also reruns the pilot simulations and the weight calibration,
#                             which only document how THETA_GRID in step3-sims.R was chosen
#                             (about 30 more hours); step3-sims.R stops if the recalibrated
#                             grid differs from THETA_GRID
set -e
cd "$(dirname "$0")"
QMD=index.qmd
mkdir -p step3-logs
log() { echo "$(date '+%F %T') $*"; }

# 1. Latent class models, demonstration trials, and Figure 1 (step1-fits.R runs the
#    manuscript chunks in document order with params$refit = TRUE)
if [[ -e jlcmm-v5.rdata ]]; then log "skip step 1 (jlcmm-v5.rdata exists)"; else
  log "step 1: model fits"; Rscript step1-fits.R $QMD > step3-logs/step1-fits.log 2>&1; fi

# 2. Trial simulations, 1,000 simulated trials per tilting weight. The 13 calibrated
#    scenarios write results-3.1-*.rdata; amyloid_ch, which simulates harm and is reported
#    only in Supplementary Table S1, uses the pilot grid and writes results-3.0-amyloid-ch.rdata.
SCEN=(ptau_ch_median ptau_bl_median pacc_stable cdr_stable placebo_only no_permute ptau_ch_resid
      amyloid_bl hippo_ch egfr_adj drop_postprog smooth smooth_round)
if [[ "$1" == "--pilots" ]]; then
  for sc in $SCEN amyloid_ch; do
    f="results-3.0-${sc//_/-}.rdata"
    if [[ -e $f ]]; then log "skip pilot $sc"; continue; fi
    log "pilot $sc"; Rscript step3-sims.R $sc 1000 pilot > step3-logs/$sc-pilot.log 2>&1
  done
  log "calibration"; Rscript step3-calibrate.R > step3-logs/calibrate.log 2>&1
fi
for sc in $SCEN; do
  f="results-3.1-${sc//_/-}.rdata"
  if [[ -e $f ]]; then log "skip $sc"; continue; fi
  log "simulations $sc"; Rscript step3-sims.R $sc 1000 > step3-logs/$sc.log 2>&1
done
if [[ ! -e results-3.0-amyloid-ch.rdata ]]; then
  log "simulations amyloid_ch (pilot grid)"
  Rscript step3-sims.R amyloid_ch 1000 pilot > step3-logs/amyloid_ch-pilot.log 2>&1
fi

# 3. Manuscript. The abstract is evaluated before any chunk and reads values saved by a
#    later chunk (abstract-values-v5.rds), so the HTML is rendered twice.
log "render"
quarto render $QMD --to html
quarto render $QMD --to html
quarto render $QMD --to pdf
quarto render $QMD --to docx
log "done"
