# Rscript verification/contacts/check_90l2.R
source("verification/contacts/compare.R")
log <- "../reviews/opus_audit/genotype_sweep_dna_hic_rna/verify/logs/shared_read_mates.log"
a <- fread("90_genotype/tables/cre_mates.tsv")
lines <- readLines(log)
i <- grep("^@",lines)
r <- data.table(spot=sub(" .*","",substring(lines[i],2)),opposite_read=lines[i+1])
groups <- fread("90_genotype/tables/cre_shared_groups.tsv")
b <- data.table(sources=c("RNAseqLateCtrl6,RNAseqLateMut6","RNAseqLateMut3,RNAseqLateMut4","RNAseqLateMut5,RNAseqLateMut6"),
      both_mates_identical=c(TRUE,FALSE,FALSE))
# Only Mut5 and Mut6 cross flow cells. The note gives both pairs
# together as examples. Use the archived header fields to test this.
old <- fread("../reviews/opus_audit/genotype_sweep_dna_hic_rna/verify/results/cre_reads_all.tsv")
coincidences <- old[,.(sources=paste(sort(unique(library)),collapse=","),
                    number=uniqueN(library),flowcells=uniqueN(flowcell)),by=seq][number>1]
b[coincidences,on="sources",flowcells:=i.flowcells]
stopifnot(nrow(coincidences)==3L,!anyNA(b))
checks <- list(check_columns(a[spot %in% r$spot],r,"archived Ctrl6 and Mut6 mates",keys="spot"),
               check_columns(groups,b,"reported coincidences",keys="sources"))
write_comparisons(checks,"90l2.tsv")
