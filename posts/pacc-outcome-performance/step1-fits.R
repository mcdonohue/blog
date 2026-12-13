# Step 1 of reproduce.sh: refit the models that the manuscript loads from .rdata files.
#
# Runs the R chunks of the manuscript in document order, as a render with
# params$refit = TRUE would, from the setup chunk through the schematic chunk, and then
# stops. Chunks with eval = FALSE are skipped; chunks with eval = isTRUE(params$refit)
# are run. Writes
#   jlcmm-v5.rdata              joint latent class model (PACC and CDR Global)
#   lcmm-bf-v5.rdata            biomarker-free PACC-only latent class model
#   demo_pilot_results.rdata    single large pilot trial at each tilting weight
#   sim-demo-cox80-fits.rdata   demonstration trial fits
#   fig-schematic.png           Figure 1, which the manuscript includes before the chunk
#                               that draws it
# Stopping here, rather than rendering, matters because the rest of the manuscript needs
# the simulation results, and the simulations (step3-sims.R) need jlcmm-v5.rdata.
#
# Usage: Rscript step1-fits.R [manuscript.qmd]

args <- commandArgs(trailingOnly = TRUE)
qmd <- if (length(args) >= 1) args[1] else "index.qmd"
last <- "schematic"
outputs <- c("jlcmm-v5.rdata", "lcmm-bf-v5.rdata", "demo_pilot_results.rdata",
  "sim-demo-cox80-fits.rdata", "fig-schematic.png")
if (any(file.exists(outputs))) stop("existing files would be overwritten: ",
  paste(outputs[file.exists(outputs)], collapse = ", "))

params <- list(refit = TRUE)
lines <- readLines(qmd, encoding = "UTF-8")
starts <- grep("^```\\{r", lines)
ends <- grep("^```\\s*$", lines)
pdf(NULL)  # discard plots drawn by figure chunks
for (st in starts) {
  header <- lines[st]
  label <- sub("^```\\{r[ ,]*([^, }]*).*", "\\1", header)
  en <- min(ends[ends > st])
  eval_opt <- regmatches(header, regexpr("eval\\s*=\\s*[^,}]+", header))
  run <- if (length(eval_opt) == 0) TRUE else
    isTRUE(eval(parse(text = sub("eval\\s*=\\s*", "", eval_opt))))
  if (run) {
    cat(format(Sys.time(), "%T"), "chunk", label, "\n")
    eval(parse(text = lines[(st + 1):(en - 1)], encoding = "UTF-8"), envir = globalenv())
  }
  if (label == last) break
}
stopifnot(all(file.exists(outputs)))
cat("step 1 done:", paste(outputs, collapse = ", "), "\n")
