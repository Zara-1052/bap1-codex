# Rscript verification/external/check_41f.R
source("verification/external/measurements.R")
tables <- "41_development/tables"
# Recovered from the original inputs in replay_41_history.py.
retained <- file.path("verification/external/iterations/41",
    Sys.getenv("BAP1_REPLAY_41","history1"),"retained/development")
windows <- c("core","near","local","regional")
checks <- rbind(compare_windows(file.path(tables,"frank"), file.path(retained,"frank"), "frank", windows),
                compare_windows(file.path(tables,"zic"), file.path(retained,"zic"), "zic", c("full", windows)))
save_comparison(checks, "verification/external/41f_rebuilt.tsv")
