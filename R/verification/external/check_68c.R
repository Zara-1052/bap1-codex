# Rscript verification/external/check_68c.R
source("verification/core/compare.R")
tables <- "68_nanopore/tables"
old <- "../investigations/nanopore/results"
q <- read_tsv(file.path(tables,"checked_probes.tsv.gz"))
p <- read_tsv(file.path(old,"mapping_check.tsv.gz"))
ev <- compare_tables(q[names(p)],p,"sites")
ev2 <- compare_tables(file.path(tables,"rtracklayer.tsv"),file.path(old,"rtracklayer.tsv"),"oriented")
ev3 <- compare_tables(q[c("read_back","forward_start","reverse_start")],data.frame(read_back=p$word,
                 forward_start=p$pos39-2L,reverse_start=p$pos10-2L),"read_back")
save_comparison(rbind(ev,ev2,ev3),"verification/external/68c.tsv")
