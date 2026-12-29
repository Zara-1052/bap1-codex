# From research/R in mariner_env run   Rscript verification/rna/check_60o.R
source("verification/rna/check_table.R")
source("60_composition/mixture_bounds.R")
out <- "60_composition/tables"
ref <- "../investigations/composition/results"
# Independent two-type analytic test from mixtures.py. A shift of 20%
# produces +10 pp at X and −4 pp at T. Replacing −4 by +2 needs 6 pp slack.
single <- function(panel,v) data.frame(panel,lo = v,hi = v,delta = v)
toy <- list(classes = c("A","B"),markers = matrix(c(20,70),1,dimnames = list("X",c("A","B"))),
            targets = matrix(c(80,60),1,dimnames = list("T",c("A","B"))),
            lab_marker = single("X",10),lab_target = single("T",-4))
fit <- mixture_limit(toy,"T",offset = 0,marker_slack = 0)
stopifnot(abs(fit$tv-.2) < 1e-7)
for (sign in c(-1,1)) {
  bound <- mixture_limit(toy,character(),offset = 0,marker_slack = 0,goal = "target",target = "T",
                         sign = sign,constrain_sites = FALSE)
  stopifnot(abs(bound$predicted+4) < 1e-7)
}
toy$lab_target <- single("T",2)
stopifnot(is.null(mixture_limit(toy,"T",offset = 0,marker_slack = 0)),
          abs(mixture_limit(toy,"T",offset = 0,goal = "site_error",marker_slack = 0)$residual_allowed-6) < 1e-7)
cat("Two-type exchange, extrema, infeasibility and slack agree with analytic solution\n")
keys <- list(mixture_joint = c("spec","offset_limit","panel_set"),
  mixture_solutions = c("spec","offset_limit","panel_set","objective_name","level_slack","marker_slack"),
  mixture_extremes = c("spec","offset_limit","level_slack","marker_slack","panel"),
  common_joint = c("support","panel_set","offset_limit"))
checks <- list()
for (kind in c("sum","mod")) for (name in names(keys)) {
  f <- paste0(name,"_",kind,".tsv")
  a <- read_check(file.path(out,f))
  b <- read_check(file.path(ref,f))
  for (key in intersect(c("marker_slack","level_slack"),keys[[name]])) {
    a[[key]] <- as.numeric(a[[key]])
    b[[key]] <- as.numeric(b[[key]])
  }
  checks[[f]] <- compare_sheet(a,b,f,key = keys[[name]],atol = 1e-9,rtol = 1e-9)
}
write_checks(do.call(rbind,checks),"verification/rna/60o.tsv")
