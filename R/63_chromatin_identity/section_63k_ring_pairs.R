# 63_chromatin_identity/section_63k_ring_pairs.R
# Do two RING1B mutants look intact when repeated fragments count once?
# Unit    One mutant paired to its control within run or a post hoc pair of mutants.
# Inputs  63c BAM counts and historical pairing. Optional 63t continuous flank totals.
# Outputs 63_chromatin_identity/tables/ring1b_{pairs,pooled,direct_contrast}.tsv.
# From research/R run   Rscript 63_chromatin_identity/section_63k_ring_pairs.R

source("shared/precision.R")
source("63_chromatin_identity/retention.R")
source("63_chromatin_identity/pooled_odds.R")
out <- "63_chromatin_identity/tables"
bam <- read.delim(file.path(out,"bam_counts.tsv"))
# The two left flank queries can count a read twice at their shared
# boundary. Select the continuous 63t query to remove that overlap.
continuous <- Sys.getenv("BAP1_RING_FLANK","split")=="continuous"
if (continuous) {
  whole <- read.delim("63_chromatin_identity/initial/ring1b_reads.tsv")
  out <- "63_chromatin_identity/corrected/continuous_flank"
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
}
data.table::setDTthreads(1L)
out <- Sys.getenv("BAP1_RING_OUTPUT",out)
dir.create(out,recursive=TRUE,showWarnings=FALSE)
labels <- data.frame(pair=c("p1 260810 i1/i2","p2 260810 i3/i4","p3 260810 i5/i6","p4 260430 i9/i10"),
  ctrl=c(paste0("RING1B_260810_i",c(1,3,5),"_ctrl"),"RING1B_260430_i9_ctrl"),
  mut=c(paste0("RING1B_260810_i",c(2,4,6),"_mut"),"RING1B_260430_i10_mut"))
conventions <- c(reads_both_mates_with_dups="read_",fragments_raw="frag_",fragments_collapsed="col_")
stopifnot(all(c(labels$ctrl,labels$mut) %in% bam$library),!anyDuplicated(bam$library))

# 1. Reads include both mates and repeated fragments. The fragment
# alternatives use midpoints, retaining or collapsing duplicate endpoints.
# The promoter makes flank A especially sensitive to local RING1B binding.
pair_counts <- function(prefix,flank) {
  windows <- if (flank=="A") c("Ldist","prom","R") else c("Ldist","R")
  control <- bam[match(labels$ctrl,bam$library),]
  mutant <- bam[match(labels$mut,bam$library),]
  x <- data.frame(a=mutant[[paste0(prefix,"core")]],b=rowSums(mutant[paste0(prefix,windows)]),
                  c=control[[paste0(prefix,"core")]],d=rowSums(control[paste0(prefix,windows)]))
  if (continuous && prefix=="read_" && flank=="A") {
    x$b <- whole$q30_flank[match(basename(mutant$path),whole$bam)]
    x$d <- whole$q30_flank[match(basename(control$path),whole$bam)]
    stopifnot(!anyNA(x))
  }
  x
}
first <- pair_counts("col_","A")
print(cbind(labels,first))
print(with(first[1,],retained_odds(a,b,c,d)))

# 2. A high point estimate cannot establish an intact locus if the
# same interval also includes low residual core levels.
pairs <- list()
for (i in seq_len(nrow(labels))) {
  for (convention in names(conventions)) {
    for (flank in c("A","B")) {
      x <- pair_counts(conventions[[convention]],flank)[i,]
      fit <- with(x,retained_odds(a,b,c,d))
      pairs[[length(pairs)+1L]] <- data.frame(pair=labels$pair[i],convention=convention,flank=flank,
        mut_core=x$a,mut_flank=x$b,ctrl_core=x$c,ctrl_flank=x$d,odds_ratio=fit[1],lo=fit[2],hi=fit[3],
        state=retention_state(fit[2],fit[3]),row.names=NULL)
    }
  }
}
paired <- do.call(rbind,pairs)
print(subset(paired,convention=="fragments_collapsed"))
write_precise(paired,file.path(out,"ring1b_pairs.tsv"))

# 3. These two sets were chosen after seeing the individual contrasts.
# Compare each with all four controls, and separately combine only the
# corresponding paired strata. The first pooled estimate uses the
# conditional maximum likelihood convention of the historical analysis.
sets <- list("i2+i4 (no apparent deletion)"=1:2,"i6+i10 (apparent deletion)"=3:4)
pooled <- direct <- list()
for (convention in rev(names(conventions))) {
  for (flank in c("A","B")) {
    x <- pair_counts(conventions[[convention]],flank)
    for (name in names(sets)) {
      arm <- x[sets[[name]],]
      fit <- retained_odds(sum(arm$a),sum(arm$b),sum(x$c),sum(x$d),conditional=TRUE)
      mh <- pooled_odds(arm)
      pooled[[length(pooled)+1L]] <- data.frame(convention=convention,flank=flank,set=name,
        mut_core=sum(arm$a),mut_flank=sum(arm$b),ctrl_core=sum(x$c),ctrl_flank=sum(x$d),
        pooled_or=fit[1],lo=fit[2],hi=fit[3],mh_pairs_or=mh[1],mh_lo=mh[2],mh_hi=mh[3],row.names=NULL)
    }
    # The direct contrast is the sample odds ratio between mutant sets.
    early <- x[1:2,]
    late <- x[3:4,]
    fit <- retained_odds(sum(early$a),sum(early$b),sum(late$a),sum(late$b))
    direct[[length(direct)+1L]] <- data.frame(convention=convention,flank=flank,
      i2i4_core=sum(early$a),i2i4_flank=sum(early$b),i6i10_core=sum(late$a),i6i10_flank=sum(late$b),
      or_i2i4_vs_i6i10=fit[1],lo=fit[2],hi=fit[3],row.names=NULL)
  }
}
pooled <- do.call(rbind,pooled)
direct <- do.call(rbind,direct)
print(direct)
write_precise(pooled,file.path(out,"ring1b_pooled.tsv"))
write_precise(direct,file.path(out,"ring1b_direct_contrast.tsv"))
cat("Saved",nrow(paired),"pair,",nrow(pooled),"pooled and",nrow(direct),"direct comparisons to",out,"\n")
