# From research/R   Rscript verification/rna/export_62q.R
source("verification/rna/mixture_tables.R")
x <- read62("matched_weights.rds")
q <- read62("windows.rds")
d <- x[x$mode=="ub",]
d$chrom <- paste0("chr",q$chrom[d$site+1L])
d$start <- q$start[d$site+1L]
d$arm <- ifelse(d$case,"case","other")
k <- x[x$mode!="ub",]
k$contrast <- "KR_vs_Ac"
reserved <- "verification/rna/62q_replay"
dir.create(reserved,recursive=TRUE,showWarnings=FALSE)
write_precise(k,file.path(reserved,"main.tsv.gz"))
write_precise(d,file.path(reserved,"ub.tsv.gz"))
cat(nrow(k),"main and",nrow(d),"Ub/rise matching weights exported\n")
