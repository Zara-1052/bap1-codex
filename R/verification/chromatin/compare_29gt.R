# Checks of linked 29gt tables and their superseded releases.
# Shared bounds use the 29s logistic-fit and endpoint comparison.
source("verification/chromatin/compare_29s.R")
source("shared/measurements.R")
source("verification/chromatin/directions_29s.R")
out <- "29_gene_timing/tables"
folder <- Sys.getenv("BAP1_GENE_TIMING")
earlier <- "../investigations/polycomb/earlier/gene_separate"
gene_intervals <- c("low","high","unpaired_low","unpaired_high","chr_low","chr_high")
gene_splits <- function() {
  stages <- c(readRDS(file.path(out,"timing_gene_assignments.rds")),
              readRDS(file.path(out,"gene_rematch_members.rds")))
  designs <- record(folder,"terms.tsv")
  rows <- list()
  for (group_name in names(stages)) for (j in 1:36) {
    expected <- designs[group==group_name & split==j-1L]
    ref <- record(folder,paste0(group_name,"_",j-1L,".tsv"))
    value <- stages[[group_name]][[j]]
    stopifnot(nrow(expected)==1L,nrow(ref)==expected$n,paste(value$columns,collapse=",")==expected$columns,
              identical(ref$landmark,value$landmark),identical(ref$high,value$high))
    first <- abs(ref$upper-value$upper)
    second <- abs(ref$lower-value$lower)
    gap <- pmax(first,second)
    zero <- (ref$upper+ref$lower>0)!=(value$upper+value$lower>0)
    rows[[length(rows)+1L]] <- data.table(group=group_name,split=j-1L,n=nrow(ref),changed=sum(zero),
        error=max(gap),example=ref$landmark[which.max(gap)])
  }
  z <- rbindlist(rows)
  write_precise(z,"verification/chromatin/fields/29gt03_assignments.tsv")
  print(z[,.(fits=.N,selected=sum(n),changed=sum(changed),error=max(error)),by=group])
  stopifnot(nrow(z)==nrow(designs),all(z$error<=2e-10),all(z$changed==0L))
}

