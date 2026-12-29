# 97_contact_discussion/section_97d08_loop_and_bias_revisions.R
# Which earlier issues were addressed in the December 20 loop and trans files?
# HTML 36 and notes for slides 21 and 29. Unit is an adult loop component or
# a called 100 kb interchromosomal contact with two corrected bias factors.
# Inputs from 30b and 39p–q are candidates, biases, depth and retained calls.
# Outputs under 97_contact_discussion/tables are finest_choices.tsv.gz,
# anchor_probability.tsv.gz and bias_totals.tsv.
# Working directory is research/R
# Rscript 97_contact_discussion/section_97d08_loop_and_bias_revisions.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
source("shared/formats.R")
source("39_trans/significance.R")
setDTthreads(1L)
tables <- "97_contact_discussion/tables"
trans <- "39_trans/tables"
candidates <- fread("30_loops/tables/adult_candidates.tsv.gz")
calls <- fread(file.path(trans,"network_calls.tsv.gz"))[policy=="installed"]
coordinate <- c("chr1","start1","end1","chr2","start2","end2")

# 1. In each connected set choose the smallest resolution, then the two
# earliest starts. This rule can be applied before fitting differential Hi-C.
# Compare full interval identities with the earlier minimum-FDR choices.
ordered <- candidates[order(cluster,resolution,start1,start2)]
first <- ordered[!duplicated(cluster)]
prior <- candidates[historical==TRUE]
stopifnot(!anyDuplicated(first,by=coordinate),!anyDuplicated(prior$cluster))
first[,same_as_old:=!is.na(prior[first,on=coordinate,which=TRUE])]
selected <- first[,.(chr1,start1,end1,chr2,start2,end2,resolution,
                    group=cluster,n_in_group=n,same_as_old)]
print(selected[, .N,by=.(resolution,same_as_old)])
example <- first[same_as_old==FALSE,cluster][1]
print(ordered[cluster==example,.(chr1,start1,start2,resolution,old_q,historical)])
write_precise(selected,file.path(tables,"finest_choices.tsv.gz"))

# 2. Reopen the matched-depth fit for every age and genotype. The
# probability denominator counts observed nonzero trans pixels. The
# number of trials counts all fitted contacts. Including both endpoint
# biases changes the probability at a given pair.
recalculate <- function(sample) {
  setup <- readRDS(file.path(trans,"prepared",paste0(sample,".rds")))
  selection <- calls[id==sample]
  bins <- setup$bins
  depth <- setup$summary$inter_sum
  pixels <- setup$summary$inter_pairs
  left <- bins$matched_bias_written[selection$bin1+1L]
  right <- bins$matched_bias_written[selection$bin2+1L]
  if(any(left!=selection$bias1 | right!=selection$bias2)) {
    print(selection[which(left!=selection$bias1 | right!=selection$bias2)[1]])
    stop("Bias record changed")
  }
  probability <- left*right/pixels
  # The contact-tail calculation uses P(X >= count). Its original
  # numerical survival routine can return zero for very strong pairs.
  p_value <- contact_tail(selection$contactCount,depth,probability)
  direct <- pbinom(selection$contactCount-1,depth,probability,lower.tail=FALSE)
  data.table(selection[,.(id,age,group,chr1,mid1,chr2,mid2,contactCount,q)],
    bias1=left,bias2=right,pixels,depth,probability,expected=probability*depth,
    p_value,direct,log_p=pbinom(selection$contactCount-1,depth,probability,lower.tail=FALSE,log.p=TRUE))
}
by_pair <- rbindlist(lapply(unique(calls$id),recalculate))
print(by_pair[which.max(contactCount)])
summary <- by_pair[,.(pairs=.N,trans_after_mask=unique(depth),nonzero_pixels=unique(pixels),
     underflow=sum(p_value==0),min_log_p=min(log_p)),by=.(age,group)]
print(summary)
write_precise(by_pair,file.path(tables,"anchor_probability.tsv.gz"))
write_precise(summary,file.path(tables,"bias_totals.tsv"))
cat("Saved representative loops and trans probabilities in",tables,"\n")
