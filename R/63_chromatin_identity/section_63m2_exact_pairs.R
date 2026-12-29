# 63_chromatin_identity/section_63m2_exact_pairs.R
# How stable are the suspected ATAC and RING1B mismatches to pairing and duplicate rules?
# Unit    One pair of pooled library sets or two ordered matched strata.
# Inputs  63m paired-end fragment counts.
# Outputs 63_chromatin_identity/tables/{exact_comparisons,ring1b_extra}.tsv.
# From research/R in mariner_env run   Rscript 63_chromatin_identity/section_63m2_exact_pairs.R

source("shared/precision.R")
source("63_chromatin_identity/fisher_comparisons.R")
out <- "63_chromatin_identity/tables"
paired <- read.delim(file.path(out,"paired_counts.tsv"))
controls <- c(paste0("RING1B_260810_i",c(1,3,5),"_ctrl"),"RING1B_260430_i9_ctrl")
mutants <- c(paste0("RING1B_260810_i",c(2,4,6),"_mut"),"RING1B_260430_i10_mut")
atac_ctrl <- paste0("ATAC_ctrl",1:6)
atac_mut <- paste0("ATAC_mut",1:6)
data.table::setDTthreads(1L)
stopifnot(!anyDuplicated(paired$library))

# 1. For ATAC_mut1, a value between the other mutants and controls
# could arise from dilution. Dropping the low Ctrl6 checks sensitivity
# of the adult reference to that control. Keep opposite strands distinct.
atac_tests <- list(
  "ATAC_mut1 vs ctrl1-6"=list(atac_mut[1],atac_ctrl),
  "ATAC_mut1 vs ctrl1-5"=list(atac_mut[1],atac_ctrl[1:5]),
  "ATAC_mut1 vs mut2-6"=list(atac_mut[1],atac_mut[2:6]),
  "ATAC mut2-6 vs ctrl1-6"=list(atac_mut[2:6],atac_ctrl),
  "ATAC mut2-6 vs ctrl1-5"=list(atac_mut[2:6],atac_ctrl[1:5]),
  "ATAC_ctrl6 vs ctrl1-5"=list(atac_ctrl[6],atac_ctrl[1:5]))
compare_sets <- function(sets,key,flank) {
  do.call(rbind,lapply(names(sets),function(name) {
    x <- locus_pair(paired,sets[[name]][[1]],key,flank)
    ref <- locus_pair(paired,sets[[name]][[2]],key,flank)
    fisher_contrast(name,key,flank,x,ref)
  }))
}
atac <- rbind(compare_sets(atac_tests,"st","A"),compare_sets(atac_tests,"st","B"))
print(subset(atac,flank=="B"))

# 2. The fourth RING1B pair came from a different run. Keep both its
# inclusion and the 260810-only results. Selecting the highest two
# mutants before testing makes the direct comparison exploratory.
ring_tests <- list(
  "RING1B pair p1"=list(mutants[1],controls[1]),
  "RING1B pair p2"=list(mutants[2],controls[2]),
  "RING1B pair p3"=list(mutants[3],controls[3]),
  "RING1B pair p4"=list(mutants[4],controls[4]),
  "RING1B i2+i4 vs 4 ctrl"=list(mutants[1:2],controls),
  "RING1B i2+i4 vs 3 ctrl (260810 only)"=list(mutants[1:2],controls[1:3]),
  "RING1B i2+i4 vs i6+i10 (direct)"=list(mutants[1:2],mutants[3:4]),
  "RING1B i2+i4 vs i6 (direct, 260810 only)"=list(mutants[1:2],mutants[3]),
  "RING1B 260810 mut i2+i4+i6 vs 3 ctrl"=list(mutants[1:3],controls[1:3]))
extras <- list("i6+i10 vs 4 ctrl"=list(mutants[3:4],controls),
               "i6 vs 3 260810 ctrl"=list(mutants[3],controls[1:3]))
comparisons <- others <- list()
for (key in c("ns","st","raw")) {
  for (flank in c("A","B")) {
    rows <- compare_sets(ring_tests,key,flank)
    # An exact conditional test retains the p1 and p2 strata. This
    # differs from both the pooled comparison and the log-normal
    # approximation for the stratified interval in 63k.
    pair_array <- array(0,c(2L,2L,2L))
    for (i in 1:2) pair_array[,,i] <- matrix(unlist(rows[i,4:7]),nrow=2L,byrow=TRUE)
    mh <- mantelhaen.test(pair_array,exact=TRUE)
    combined <- data.frame(test="RING1B MH exact p1+p2",key=key,flank=flank,x_core=NA,x_flank=NA,
      ref_core=NA,ref_flank=NA,sample_or=NA,cond_or=unname(mh$estimate),
      lo=mh$conf.int[1],hi=mh$conf.int[2],p=mh$p.value)
    comparisons[[paste(key,flank)]] <- rbind(rows,combined)
    if (key!="raw") others[[paste(key,flank)]] <- compare_sets(extras,key,flank)
  }
}
primary <- rbind(do.call(rbind,comparisons),atac)
supplement <- do.call(rbind,others)
print(subset(primary,key=="ns" & flank=="B",c(test,sample_or,lo,hi,p)))
print(supplement[c("test","key","flank","sample_or","lo","hi","p")])
write_precise(primary,file.path(out,"exact_comparisons.tsv"))
write_precise(supplement,file.path(out,"ring1b_extra.tsv"))
cat(nrow(primary)+nrow(supplement),"exact comparisons saved in",out,"\n")
