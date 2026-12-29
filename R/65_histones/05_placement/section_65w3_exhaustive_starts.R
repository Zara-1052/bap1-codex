# 65_histones/05_placement/section_65w3_exhaustive_starts.R
# Can the same placement count a query once or several times?
# Unit    Every legal start on two deliberately small model genomes.
# Inputs  Fixed interval examples and twelve target panels from seed 6136.
# Outputs 65_histones/05_placement/tables/{enumeration,toy_targets}.tsv.
# From research/R in mariner_env run
# Rscript 65_histones/05_placement/section_65w3_exhaustive_starts.R

source("65_histones/05_placement/allowed_starts.R")
source("shared/formats.R")
source("shared/precision.R")
folder <- "65_histones/05_placement/tables"

# 1. Repeated prefixes, including partially overlapping and adjacent
# targets. The historical approximation treats integer starts equally.
space <- data.table(chrom=c(rep("chr1",3),"chr2"),start=c(7,17,31,22),end=c(14,28,39,37))
target <- data.table(chrom=c(rep("chr1",4),"chr2"),start=c(12,14,22,27,18),end=c(13,19,27,29,26))
widths <- 1:9
prefixes <- copy(space)
prefixes[,start:=0L]
direct <- t(vapply(widths,function(w) enumerate_placements(prefixes,target,w),numeric(3)))
p_pair <- prefix_pair_probability(space,target,widths)
p_once <- prefix_probability(space,target,widths)
prefix <- data.frame(model="prefix",panel=0L,width=widths,direct,
      calculated=p_pair*direct[,"starts"],once=p_once*direct[,"starts"])
print(prefix)
stopifnot(all(abs(prefix$calculated-prefix$pairs)<1e-10),all(abs(prefix$once-prefix$hit)<1e-10))

# 2. Legal positions inside the actual intervals. Duplicate targets
# must affect pair totals, but cannot inflate a single-hit count.
space <- data.table(chrom=c("chr1","chr1","chr2","chr4"),start=c(1,16,3,18),end=c(14,25,18,22))
widths <- 1:15
np <- reticulate::import("numpy",convert=FALSE)
rng <- np$random$default_rng(6136L)
results <- targets <- list()
for (i in 1:12) {
  left <- as.integer(array_from_file(rng$integers(0L,26L,8L)))
  intervals <- data.table(chrom=paste0("chr",1L+(0:7)%%3L),start=left,end=left+1L+0:7)
  target <- rbind(data.table(chrom=c("chr1","chr1","chr2"),start=c(10,10,17),end=c(17,17,21)),intervals)
  direct <- t(vapply(widths,function(w) enumerate_placements(space,target,w),numeric(3)))
  starts <- count_starts(space$end-space$start,widths)
  mass <- pair_starts(space,target,widths)
  once <- legal_probability(space,target,widths)*starts
  expected <- vapply(seq_len(nrow(target)),function(j) {
    any(space$chrom==target$chrom[j] & space$start<=target$start[j] & space$end>=target$end[j])
  },logical(1))
  actual <- overlapsAny(as_ranges(target),as_ranges(space),type="within")
  stopifnot(identical(expected,actual),all(direct[,"starts"]==starts),all(direct[,"pairs"]==mass),
            all(abs(once-direct[,"hit"])<1e-10))
  targets[[i]] <- data.frame(panel=i,target,contained=actual)
  results[[i]] <- data.frame(model="legal",panel=i,width=widths,direct,calculated=mass,once)
}
write_precise(do.call(rbind,targets),file.path(folder,"toy_targets.tsv"))
write_precise(rbind(prefix,do.call(rbind,results)),file.path(folder,"enumeration.tsv"))
cat("Checked 180 legal width/target examples and nine prefix examples in",folder,"\n")
