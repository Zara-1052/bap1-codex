# 74_tet_reads/section_74f_clipping_within_library.R
# How much apparent 5hmCG can arise by setting negative estimates to zero?
# Unit: a shared BS and OxBS strand within one sample, with a fitted track.
# Inputs: 69h per-run count matrices, 70b tracks and 74a position sets.
# Outputs: 74_tet_reads/tables/library_bias.tsv and library_bias_by_chrom.tsv.gz
# Working directory: research/R
# Rscript 74_tet_reads/section_74f_clipping_within_library.R

suppressPackageStartupMessages(library(dplyr))
source("74_tet_reads/channel_counts.R")
source("shared/precision.R")
data.table::setDTthreads(1L)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
chosen <- c("pc_late","pc_early","pc_both","long_both","long_neither","DMV","Hox",
            "frank_late","frank_early","gc_late_pc_late")
samples <- list(TK=1:2,WT1=3:4,WT2=5:6)
policies <- c("r1","r2","r1_allpaired")

# 1. Estimates within one assay pair have no requirement for the
# other samples. Compare signed S-M and max(0,S-M) after restricting
# to the same strand, with one channel observation or many.
within_sample <- function(x,columns,track,membership) {
  ox <- columns[1]
  bs <- columns[2]
  present <- x$n[,ox]>0 & x$n[,bs]>0 & is.finite(track)
  summarize_panel <- function(group) {
    rows <- strand_rows(group$index)
    k <- rows[present[rows]]
    m <- x$C[k,ox]/x$n[k,ox]
    s <- x$C[k,bs]/x$n[k,bs]
    h <- s-m
    data.frame(group=group$group,window=group$window,n_reference=length(rows),n=length(k),
       single_both=sum(x$n[k,ox]==1 & x$n[k,bs]==1),
       empirical_s=sum(s),empirical_m=sum(m),empirical_h=sum(h),negative=sum(h<0),
       projected=sum(pmax(0,h)),one_read=sum(s*(1-m)),published_h=sum(track[k]))
  }
  bind_rows(lapply(membership,summarize_panel))
}

# 2. Use the track on the observed strand, including the merged
# WT track for both individual controls. Keep the autosomal counts
# in addition to each selected group and each read policy.
measure_library <- function(chr) {
  profiles <- pc_dna(chr)
  size <- length(profiles$pos)
  membership <- Filter(function(x) x$group %in% chosen,direct_sets(chr))
  membership$autosomes <- list(group="autosomes",window="genome",index=seq_len(size))
  same_strand <- function(stage) as.vector(t(profiles$raw[,,stage,"h"]))
  tracks <- list(tk=same_strand("tk"),wt=same_strand("wt"))
  sums <- list()
  for (policy in policies) {
    raw <- channel_counts(chr,policy,size)
    for (label in names(samples)) {
      reference <- if (label=="TK") tracks$tk else tracks$wt
      values <- within_sample(raw,samples[[label]],reference,membership)
      sums[[paste(label,policy)]] <- data.frame(label,mode=policy,chrom=chr,values)
    }
  }
  cat(chr,length(membership),"sets across",length(sums),"pairs and policies\n")
  bind_rows(sums)
}
parts <- parallel::mclapply(chromosomes,measure_library,mc.cores=workers,mc.preschedule=FALSE)
failed <- !vapply(parts,is.data.frame,TRUE)
if (any(failed)) stop(chromosomes[which(failed)[1]]," ",parts[which(failed)[1]])
by_chrom <- bind_rows(parts)
print(filter(by_chrom,chrom=="chr1",mode=="r1",group=="pc_late",window=="core"))
write_precise(by_chrom,file.path(direct_tables,"library_bias_by_chrom.tsv.gz"))

# 3. Average across all qualifying strand records. A negative H
# becomes zero only in the projected estimate. The one-read column
# is the expected clipped value with one draw per channel.
sums <- by_chrom %>% group_by(label,mode,group,window) %>%
           summarise(across(where(is.numeric),sum),.groups="drop")
bias <- sums %>% mutate(across(single_both:published_h,~100*.x/n),
                         projection_bias=projected-empirical_h)
stopifnot(all(bias$n>0),all(bias$projection_bias>= -1e-10))
print(filter(bias,mode=="r1",group=="pc_late",window=="core") %>%
         select(label,n,negative,empirical_h,projected,published_h,projection_bias))
write_precise(bias,file.path(direct_tables,"library_bias.tsv"))
cat(nrow(bias),"within-sample comparisons in",direct_tables,"\n")
