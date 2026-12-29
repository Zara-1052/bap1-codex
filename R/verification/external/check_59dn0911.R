# Rscript verification/external/check_59dn0911.R
source("59_cerebellar_dnmt/cerebellar_profiles.R")
source("verification/external/cerebellar_checks.R")
# Independent re-aggregation by source and sequence. Require exact
# counters, matching mass and position counts. Allow 1e-8 on fitted
# estimates versus the source 1e-7 QR check at printed precision.
checks <- list()
checks$source <- dnmt_file("source_check",NULL,"sample",c("observed","reported"),1e-14)
checks$replication <- dnmt_file("replication",NULL,c("mode","group","sample","metric"),
              c("direct","stored","absolute_difference"),1e-8,signs=c("direct","stored"))
checks$word <- dnmt_file("motif_check",NULL,c("sample","screen"),c("A","T"),1e-8,signs=c("A","T"))
activity <- read_tsv(file.path(dnmt_tables,"activity_check.tsv.gz"))
stopifnot(nrow(activity)==4096L,max(abs(activity$direct-activity$saved))<1e-11)
cat("Largest independent activity difference",max(abs(activity$direct-activity$saved)),"\n")
save_comparison(do.call(rbind,checks),"verification/external/59dn0911.tsv")
