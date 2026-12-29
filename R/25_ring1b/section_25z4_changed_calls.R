# 25_ring1b/section_25z4_changed_calls.R
# Which conclusions depend on the count, denominator or genome mask?
# Unit    One joined pair of model results on the same full-peak key.
# Inputs  25z1–3 archived and corrected fits from independent counts.
# Outputs 25_ring1b/tables/models/ changes.tsv and change_members.tsv.gz.
# From research/R in mariner_env run
# Rscript 25_ring1b/section_25z4_changed_calls.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
models <- "25_ring1b/tables/models"
current <- readRDS(file.path(models,"refits.rds"))
earlier <- readRDS(file.path(models,"historical/earlier.rds"))
direct <- readRDS(file.path(models,"direct.rds"))
calibration <- readRDS(file.path(models,"historical/calibration.rds"))

# 25z4.1  Match full peaks before counting changed calls ----
# A sign reversal, a significance crossing and a missing estimate
# are different events. Leave out-of-set peaks visible in the join.
decisions <- function(x) {
  x[,.(peak,log2FC,padj,lfc_se,call=fifelse(is.na(padj) | padj>=.05,0L,
                                            fifelse(log2FC>0,1L,-1L)))]
}
changed <- function(a,b,label) {
  pair <- merge(decisions(a$value),decisions(b$value),by="peak",all=TRUE,suffixes=c("_old","_new"))
  pair[,change:=label]
  pair[,shared:=!is.na(call_old) & !is.na(call_new)]
  pair[,changed_call:=shared & call_old!=call_new]
  pair[,sign_change:=shared & is.finite(log2FC_old) & is.finite(log2FC_new) &
                         sign(log2FC_old)!=sign(log2FC_new)]
  pair[,missing_change:=shared & xor(is.na(padj_old),is.na(padj_new))]
  summary <- pair[,.(shared=sum(shared),old_only=sum(is.na(call_new)),new_only=sum(is.na(call_old)),
                     old_up=sum(call_old==1L,na.rm=TRUE),old_down=sum(call_old== -1L,na.rm=TRUE),
                     new_up=sum(call_new==1L,na.rm=TRUE),new_down=sum(call_new== -1L,na.rm=TRUE),
                     calls_changed=sum(changed_call),signs_changed=sum(sign_change),
                     missing_changed=sum(missing_change),
                     max_effect_shift=max(abs(log2FC_new-log2FC_old),na.rm=TRUE),
                     max_se_shift=max(abs(lfc_se_new-lfc_se_old),na.rm=TRUE)),by=change]
  list(summary=summary,members=pair[!shared | changed_call | sign_change | missing_change])
}
changes <- list(changed(calibration[[1]],calibration[[2]],"both_mates_parametric_to_local"))
print(changes[[1]]$summary)
print(head(changes[[1]]$members[changed_call==TRUE]))

# 25z4.2  Remove double normalization, then restore the lab trend ----
# The second comparison also changes geometric-mean to arithmetic-
# mean library scaling where applicable. Lab-calibration counts above
# isolate the trend itself.
for (i in which(earlier$summary$version=="truncated")) {
  a <- earlier$summary[i]
  j <- which(earlier$summary$version=="parametric" & earlier$summary$design==a$design &
               earlier$summary$norm==a$norm)
  k <- which(current$summary$counts=="frag" & current$summary$design==a$design &
               current$summary$norm==a$norm)
  stopifnot(length(j)==1L,length(k)==1L)
  description <- paste(a$design,a$norm,sep="_")
  changes[[length(changes)+1L]] <- changed(earlier$models[[i]],earlier$models[[j]],
                                            paste0("raw_counts_",description))
  changes[[length(changes)+1L]] <- changed(earlier$models[[j]],current$models[[k]],
                                            paste0("current_fit_",description))
}

# 25z4.3  Match library-size counts to the duplicate rule ----
# Trace the verifier's discarded preliminary contrasts. RLE was
# recomputed from the peaks regardless of the supplied depth.
d <- direct$summary
d[,matched:=norm=="rle" | (counts=="frag_all" & depth=="all") |
                          (counts=="frag_dedup" & depth=="dedup")]
for (i in which(d$norm=="lib" & !d$matched)) {
  before <- d[i]
  j <- which(d$matched & d$norm=="lib" & d$counts==before$counts & d$design==before$design)
  stopifnot(length(j)==1L)
  label <- paste("replace",before$depth,before$design,before$counts,sep="_")
  changes[[length(changes)+1L]] <- changed(direct$models[[i]],direct$models[[j]],label)
}

# 25z4.4  A sex-chromosome filter can retain unplaced scaffolds ----
# Select chr1-19 explicitly, then recompute offsets, trends and the
# full multiple-testing family on that stated set.
for (i in which(d$design=="3rep_labelled_autosomes" & d$matched)) {
  before <- d[i]
  j <- which(d$design=="3rep_strict_autosomes" & d$depth==before$depth & d$counts==before$counts)
  stopifnot(length(j)==1L)
  changes[[length(changes)+1L]] <- changed(direct$models[[i]],direct$models[[j]],
                    paste("strict_autosomes",before$counts,before$norm,sep="_"))
}
summaries <- rbindlist(lapply(changes,"[[","summary"))
members <- rbindlist(lapply(changes,"[[","members"))
stopifnot(!anyDuplicated(summaries$change),!anyDuplicated(members,by=c("change","peak")))
print(summaries[grepl("strict_auto|mapped_3rep_labelled_frag_dedup",change)])
write_precise(summaries,file.path(models,"changes.tsv"))
write_precise(members,file.path(models,"change_members.tsv.gz"))
cat("Saved",nrow(summaries),"comparisons and",nrow(members),"affected records in",models,"\n")
