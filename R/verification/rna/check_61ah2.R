# From research/R after replay_61ah.py and historical 61ah2   Rscript verification/rna/check_61ah2.R
source("verification/rna/state_tables.R")
scratch <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"scratch/state_mixture/before_fix")
restored <- "verification/rna/iterations/61/opposite_boolean"
history <- "61_state_mixture/historical"
checks <- list()
for (name in list.files(restored,pattern="[.]tsv")) {
  x <- read61(name,restored)
  y <- read61(name,archived61)
  if (name=="opposite_reference.tsv") {
    old <- read61(name,history)
    checks$historical <- check61("historical_boolean",old,x)
    delta <- x$n_earlier_opposed!=y$n_earlier_opposed
    stopifnot(sum(delta)==2L,all(x$n_earlier_opposed[delta]==1L),all(y$n_earlier_opposed[delta]==8L))
    x$n_earlier_opposed <- y$n_earlier_opposed
  }
  checks[[name]] <- check61(name,x,y)
}
# The archive preserved all eight pre-correction exports on EC2, including
# the three not rewritten by study(). Compare in both directions when present.
if (dir.exists(scratch)) for (name in list.files(scratch,pattern="[.]tsv")) {
  before <- read61(name,scratch)
  branch <- if (name=="opposite_reference.tsv") restored else archived61
  checks[[paste("snapshot",name)]] <- check61(paste("snapshot",name),before,read61(name,branch))
}
failure <- read.delim(file.path(history,"first_zero.tsv"),colClasses=c(ref="character"))
stopifnot(failure$state=="Vascular",failure$ref=="F",failure$split==22L,failure$distal,failure$disjoint)
write_checks(do.call(rbind,checks),"verification/rna/61ah2.tsv")
