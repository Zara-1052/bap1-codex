# 25_ring1b/section_25ae_peak_support.R
# Which full RING1B peaks have a concordant change within each pair?
# Unit    One mm10 full peak and the four mutant minus control effects.
# Inputs  25w2 fragments, 25w3 primary annotations, 25z1 refits and the Cre mask.
# Outputs 25_ring1b/tables/support/ effects, alternate calls, eligibility and correlations.
# From research/R in mariner_env run
# Rscript 25_ring1b/section_25ae_peak_support.R

library(data.table)
setDTthreads(1L)
source("25_ring1b/peak_responses.R")
root <- "25_ring1b/tables"
out <- file.path(root,"support")
dir.create(out,showWarnings=FALSE,recursive=TRUE)
peaks <- fread(file.path(root,"full_and_summits/primary/annotated.tsv.gz"),na.strings=c("","NA"))
counts <- readRDS(file.path(root,"recount.rds"))
refits <- readRDS(file.path(root,"models/refits.rds"))
mask <- fread(file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),
              "mariner_hi-c/tads/cre_artifact_blacklist.bed"),header=FALSE,select=1:3,
              col.names=c("chrom","left","end"))
depth <- setNames(counts$depth$Reads,counts$depth$ID)

# 25ae.1  Recover the full-width key in the laboratory row order ----
# All downstream source rows refer to the 1-based order of this
# report. A missing summit does not invalidate a full-peak count.
peaks[,source_row:=.I]
peaks[,key:=full_key(Peak_Chr,Peak_Start,Peak_End)]
stopifnot(!anyDuplicated(peaks$key),!anyDuplicated(counts$fragment$peak))
j <- match(peaks$key,counts$fragment$peak)
if (anyNA(j)) {
  print(head(peaks[is.na(j)]))
  stop("Full RING1B interval lacks fragment counts")
}
peaks <- cbind(peaks,as.data.table(counts$fragment$matrix[j,]))
peaks[,call:=call_by_fdr(FDR,Fold)]
peaks[,conc_decile:=decile(Conc_ctrl)]
print(peaks[is.na(Summit_Start),.(source_row,key,call)])
print(table(peaks$conc_decile,peaks$call))

# 25ae.2  Inspect pair 1 before repeating the comparison ----
# Normalize each library by its *full* paired fragment depth. Add
# half a count before division. The reference comprises peaks with
# FDR at least 0.05 in the original three-pair fit. These peaks were
# selected using pairs 1–3, so pair 4 is the only held-out pairing.
reference <- peaks$call=="other"
first <- log2((peaks$mut1+.5)/depth["mut1"])-log2((peaks$ctrl1+.5)/depth["ctrl1"])
centered <- remove_shift(first,peaks$conc_decile,reference)
print(data.frame(peaks[1:4,.(key,ctrl1,mut1,conc_decile)],effect=first[1:4],centered=centered[1:4]))
for (i in 1:4) {
  name <- named_pairs$pair[i]
  c <- named_pairs$den[i]
  m <- named_pairs$num[i]
  effect <- log2((peaks[[m]]+.5)/depth[m])-log2((peaks[[c]]+.5)/depth[c])
  peaks[,(paste0("lfc_",name)):=effect]
  peaks[,(paste0("clfc_",name)):=remove_shift(effect,conc_decile,reference)]
}
peaks[,in_cre:=FALSE]
for (i in seq_len(nrow(mask))) {
  hit <- peaks$Peak_Chr==mask$chrom[i] & peaks$Peak_End>mask$left[i] & peaks$Peak_Start-1L<mask$end[i]
  peaks[hit,in_cre:=TRUE]
}

# 25ae.3  Compare the exploratory pair groupings ----
# In the original table del = pairs 3 and 4, undel = pairs 1 and 2.
# The 25y core counts cannot establish these genotypes. Retain the
# historical names only to trace that sensitivity.
sgn <- ifelse(peaks$call=="gain",1L,ifelse(peaks$call=="loss",-1L,0L))
peaks[,del_support:=sgn*clfc_p3>0 & sgn*clfc_p4>0]
peaks[,del_support_strict:=sgn*clfc_p3>.5 & sgn*clfc_p4>.5]
peaks[,undel_support:=sgn*clfc_p1>0 & sgn*clfc_p2>0]
peaks[,undel_support_strict:=sgn*clfc_p1>.5 & sgn*clfc_p2>.5]
peaks[,p3_support:=sgn*clfc_p3>0]
effects <- paste0("clfc_p",1:4)
supports <- c("del_support","del_support_strict","undel_support","undel_support_strict","p3_support")
describe <- function(d,change) {
  sg <- if (change=="gain") 1L else -1L
  record <- list(n=nrow(d),n_in_cre=sum(d$in_cre))
  for (i in 1:4) {
    record[[paste0("mean_clfc_p",i)]] <- mean(d[[effects[i]]])
    record[[paste0("frac_dir_p",i)]] <- if (change=="other") NA_real_ else mean(sg*d[[effects[i]]]>0)
  }
  for (field in supports) record[[field]] <- if (change=="other") NA_integer_ else sum(d[[field]])
  as.data.table(record)
}
summary <- rbindlist(list(peaks[,cbind(subset="all",describe(.SD,direction)),by=.(direction=call)],
                  peaks[!in_cre & call!="other",cbind(subset="outside_cre",describe(.SD,direction)),by=.(direction=call)]),
                  use.names=TRUE,fill=TRUE)
setnames(summary,"direction","call")
print(summary[,.(call,subset,n,n_in_cre,del_support,undel_support)])
write_precise(summary,file.path(out,"before_refit.tsv"))
sets <- list("all peaks"=rep(TRUE,nrow(peaks)),"lab calls"= !reference,"non-differential"=reference)
correlations <- rbindlist(lapply(names(sets),function(group) {
  M <- cor(peaks[sets[[group]],..effects])
  cbind(data.table(population=group,pair=effects),as.data.table(M))
}))
write_precise(correlations,file.path(out,"pair_correlations.tsv"))

# 25ae.4  Add refit support after the preliminary comparison ----
# The preliminary run had no refits. Count all 36 versions here,
# preserving the smaller set of 24 used in the per-call summaries.
include <- c("3rep_labelled","deleted_p3p4_paired","undeleted_p1p2_paired",
             "all8_group_del_vs_ctrl","all8_group_undel_vs_ctrl","all8_labelled_prep")
again <- copy(summary)
calls <- list()
for (i in seq_along(refits$models)) {
  f <- refits$models[[i]]$value
  row <- refits$summary[i]
  name <- paste(row$design,row$norm,row$counts,sep="_")
  k <- match(peaks$key,f$peak)
  stopifnot(!anyNA(k),!anyDuplicated(f$peak))
  peaks[,(paste0("padj_",name)):=f$padj[k]]
  peaks[,(paste0("l2fc_",name)):=f$log2FC[k]]
  up <- f$padj[k]<.05 & f$log2FC[k]>0 & !is.na(f$padj[k])
  down <- f$padj[k]<.05 & f$log2FC[k]<0 & !is.na(f$padj[k])
  calls[[i]] <- data.table(design=name,up=sum(up),down=sum(down),
                          up_overlap_lab_gain=sum(up & peaks$call=="gain"),
                          down_overlap_lab_loss=sum(down & peaks$call=="loss"),up_in_cre=sum(up & peaks$in_cre))
  if (!row$design %in% include) next
  recovered <- vapply(seq_len(nrow(again)),function(j) {
    call <- again$call[j]
    if (call=="other") return(NA_integer_)
    selected <- peaks$call==call & (again$subset[j]=="all" | !peaks$in_cre)
    sum(selected & if (call=="gain") up else down)
  },integer(1L))
  again[,(paste0("sig_same_dir_",name)):=recovered]
}
write_precise(again,file.path(out,"call_support.tsv"))
write_precise(rbindlist(calls),file.path(out,"refit_overlap.tsv"))
saveRDS(peaks,file.path(out,"peak_effects.rds"))

# 25ae.5  Preserve integer endpoints in the corrected export ----
# The original five-significant-figure format treated summit columns
# with missing values as real numbers. Quantify the coordinate loss
# without applying that display rounding to the overlaps above.
rounded <- function(x) {
  result <- as.numeric(x)
  result[!is.na(x)] <- as.numeric(sprintf("%.5g",x[!is.na(x)]))
  result
}
changes <- peaks[,.(source_row,Summit_Chr,Summit_Start,Summit_End,
                     printed_start=rounded(Summit_Start),printed_end=rounded(Summit_End))]
changes[,shift:=(printed_start+printed_end)%/%2L-(Summit_Start+Summit_End)%/%2L]
changes[,same_base:=printed_start==printed_end]
print(changes[,.(valid=sum(!is.na(shift)),moved=sum(shift!=0,na.rm=TRUE),max_abs=max(abs(shift),na.rm=TRUE),
                 collapsed=sum(same_base,na.rm=TRUE))])
write_precise(changes,file.path(out,"printed_coordinates.tsv.gz"))
cat("Saved full-precision per-peak effects and pair support in",out,"\n")
