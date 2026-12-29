# 65_gst_runs/section_65gb02_call_overlap.R
# Does an adult GST gain in one region definition become a loss in the other?
# Unit    One February window or one August peak, observed in both directions.
# Inputs  Both adult DiffBind releases, Math1-Cre exclusion BED.
# Outputs 65_gst_runs/tables/adult_overlap.rds, overlap_status.tsv.gz,
#         run_overlap_states.tsv, run_sign_concordance.tsv, adult_directions.tsv.
# From research/R on EC2 in mariner_env run
# Rscript 65_gst_runs/section_65gb02_call_overlap.R

suppressPackageStartupMessages({
  library(GenomicRanges)
  library(dplyr)
})
source("65_gst_runs/input_tables.R")
source("65_gst_runs/peak_correspondence.R")
blacklist <- file.path(assay_root,"tads/cre_artifact_blacklist.bed")
bed <- read.delim(blacklist,header=FALSE)[1:3]
cre <- GRanges(bed[[1]],IRanges(bed[[2]]+1L,bed[[3]]))
february <- read_adult("feb")
august <- read_adult("aug")

# 1. Check the direction against the difference between logged
# concentrations. These need not agree near zero after adjustment.
directions <- function(x,label) {
  agree <- sign(x$Fold)==sign(x$dconc)
  data.frame(version=label,n=nrow(x),up=sum(x$call>0),down=sum(x$call<0),
             ratio=sum(x$call>0)/sum(x$call<0),fraction_down=mean(x$call[x$call!=0]<0),
             agree=mean(agree),among_called=mean(agree[x$call!=0]))
}
feb <- february[february$seqnames %in% autosomes,]
aug <- august[august$seqnames %in% autosomes,]
direction <- bind_rows(directions(february,"feb"),directions(august,"aug"),
                       directions(feb,"feb_autosomes"),directions(aug,"aug_autosomes"))
print(direction)
write_precise(direction,file.path(run_tables,"adult_directions.tsv"))

# 2. One February window can straddle two August regions. For the
# window view, choose the longest overlap. For the August view, retain
# every February hit. Preserve each source row ID before filtering.
feb$cre <- overlapsAny(as_regions(feb),cre)
aug$cre <- overlapsAny(as_regions(aug),cre)
cat("Blacklisted",sum(feb$cre),"of",nrow(feb),"and",sum(aug$cre),"of",nrow(aug),"\n")
pairs <- adult_pairs(feb,aug)
print(table(tabulate(pairs$f,nbins=nrow(feb))))
print(table(tabulate(pairs$a,nbins=nrow(aug))))
print(head(pairs[duplicated(pairs$f) | duplicated(pairs$f,fromLast=TRUE),]))
saveRDS(list(feb=feb,aug=aug,pairs=pairs),file.path(run_tables,"adult_overlap.rds"))

# 3. The August view compares mean and minimum-q assignments. A tie
# in the minimum q is visible below. Use original row order in a tie.
overlap_summary <- function(feb,aug,pairs,label) {
  best <- pairs %>% arrange(feb_id,desc(bp),aug_id) %>%
    group_by(feb_id) %>% mutate(n_longest=sum(bp==max(bp))) %>% slice_head(n=1) %>% ungroup()
  f <- feb %>% left_join(best %>% dplyr::select(feb_id,aug_id,aug_call,n_longest),
                        by=c("id"="feb_id"),relationship="one-to-one")
  f$st <- call_state(f$call,!is.na(f$aug_id),f$aug_call==1,f$aug_call== -1)
  aggregated <- data.table::as.data.table(pairs)[,{
    i <- order(feb_FDR,feb_id)[1L]
    list(n_feb=.N,feb_up=sum(feb_call==1),feb_down=sum(feb_call== -1),
         feb_fold_mean=mean(feb_Fold),feb_dconc_mean=mean(feb_dconc),
         feb_fold_minfdr=feb_Fold[i],feb_fdr_min=feb_FDR[i],best_feb_id=feb_id[i],
         n_min=sum(feb_FDR==feb_FDR[i]))
  },by=aug_id]
  a <- aug %>% transmute(chrom=seqnames,start=start0,end,aug_Conc_mut=Conc_mut,aug_Conc_ctrl=Conc_ctrl,
                         aug_Fold=Fold,aug_FDR=FDR,aug_call=call,aug_dconc=dconc,aug_id=id) %>%
    left_join(as.data.frame(aggregated),by="aug_id",relationship="one-to-one") %>%
    mutate(across(c(n_feb,feb_up,feb_down),~coalesce(.x,0L)),
           st=call_state(aug_call,n_feb>0,feb_up,feb_down),feb_mixed_signs=feb_up>0 & feb_down>0)
  cat(label,"ties for longest overlap",sum(f$n_longest>1,na.rm=TRUE),
      "and minimum FDR",sum(a$n_min>1,na.rm=TRUE),"\n")
  stopifnot(!anyNA(a$st),!anyNA(f$st),sum(a$n_feb)==nrow(pairs))
  states <- bind_rows(state_totals(f$st,f$call,label,"Feb->Aug"),
                      state_totals(a$st,a$aug_call,label,"Aug->Feb"))
  list(f=f,a=a,states=states,changes=compare_changes(a,label))
}
adult <- overlap_summary(feb,aug,pairs,"autosomes")
print(adult$states)
print(head(adult$changes))
write_precise(adult$a,file.path(run_tables,"overlap_status.tsv.gz"))

# 4. Blacklisting must be applied to both tables before any hit is
# chosen. An August peak can lose an overlapping February window.
kept <- !feb$cre[pairs$f] & !aug$cre[pairs$a]
clean <- overlap_summary(feb[!feb$cre,],aug[!aug$cre,],pairs[kept,],"autosomes minus Cre blacklist")
print(clean$states)
states <- bind_rows(adult$states,clean$states)
changes <- bind_rows(adult$changes,clean$changes)
write_precise(states,file.path(run_tables,"run_overlap_states.tsv"))
write_precise(changes,file.path(run_tables,"run_sign_concordance.tsv"))
cat("Saved window and peak classifications in",run_tables,"\n")
