# Rscript verification/contacts/check_92m2.R
source("verification/contacts/compare.R")
d <- "92_provenance/tables/consensus"
u <- "../reviews/opus_audit/upstream/results"
a <- fread(file.path(d,"top_subsets.tsv"))
a[,bp_jaccard:=round(bp_jaccard,4)]
b <- fread(file.path(u,"consensus_subsets.tsv"))
b[,rank:=seq_len(.N),by=mark]
checks <- list(check_columns(a,b,"top five subsets",keys=c("mark","rank")))
x <- fread(file.path(d,"atac_gap.tsv.gz"))
y <- fread(file.path(u,"atac_consensus_gap.tsv.gz"))
checks$atac <- check_columns(x,y,"all ATAC decisions",keys=c("chrom","start","end"))
checks$extra <- check_columns(x[in_consensus==FALSE & width>=200L,.(absent=.N,in_cre=sum(cre_overlap))],
                data.table(absent=141L,in_cre=140L),"wide missing sites")
checks$unexplained <- check_columns(fread(file.path(d,"atac_unexplained.tsv")),
                 data.table(chrom="chr5",start=36630420L,end=36630785L,width=365L,
                            n_batch1=2L,n_batch2=3L,predicted=TRUE,in_consensus=FALSE),
                 "remaining exception",keys=c("chrom","start","end"))
write_comparisons(checks,"92m2.tsv")
