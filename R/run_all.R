# Reproduce every table and figure from the raw CSV (about 5 minutes on 2 cores).
# Run from the repository root:  Rscript R/run_all.R
source("R/01_nested_cv.R")
source("R/02_figures_and_inference.R")
writeLines(capture.output(sessionInfo()), "output/sessionInfo.txt")
