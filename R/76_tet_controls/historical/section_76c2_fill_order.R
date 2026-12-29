# 76_tet_controls/historical/section_76c2_fill_order.R
# Why did some pooled comparisons lose a read-weighted estimate?
# Unit: one technical summary and its contributing chromosome rows.
# Inputs: 76b chromosome sums and 76c corrected technical results.
# Outputs: 76_tet_controls/historical/technical*.tsv.gz,
# fill_order_example.tsv, consequences.tsv, restored_estimates.tsv
# and unavailable_signals.tsv.gz
# Working directory: research/R
# Rscript 76_tet_controls/historical/section_76c2_fill_order.R

suppressPackageStartupMessages(library(dplyr))
source("76_tet_controls/technical_effects.R")
source("shared/precision.R")
data.table::setDTthreads(1L)
folder <- file.path(control_root,"historical")
draws <- rbind(observed=rep(1,19L),pc_draws())
sums <- technical_input()
correct <- data.table::fread(file.path(control_tables,"technical.tsv.gz"),
                              data.table=FALSE,na.strings="NA")

# 1. Recover the original four-column layout. A file label of WT2
# means the columns called wt1 here actually hold WT2. In 'pooled'
# they contain counts from the two controls together. Remove only
# fields missing across the entire original file for that control.
old_layout <- function(x) {
  comp <- x$support!="six"
  for (name in grep("^reads_ref",names(x),value=TRUE)) {
    alias <- sub("^reads_ref","reads_wt1",name)
    x[[alias]][comp] <- x[[name]][comp]
  }
  x <- x[,!grepl("^reads_ref",names(x))]
  x[,colSums(!is.na(x))>0]
}
files <- lapply(split(sums,sums$control),old_layout)
for (name in names(files))
  write_precise(files[[name]],file.path(folder,paste0("technical_",name,"_by_chrom.tsv.gz")))

# 2. The old presence check followed chromosome expansion. Injecting
# zeros on three absent chromosomes makes the unavailable WT2 columns
# pass this check. They still have no observations on the other 16.
valleys <- filter(files$both,mode=="r1",support=="pooled",layer=="dyad",group=="DMV",weight=="site")
before <- chromosome_matrix(valleys,select_first=FALSE)
probe <- data.frame(chrom=chromosomes,observed=chromosomes %in% valleys$chrom,
        before[,c("elements","reads_wt1Ox_n","reads_wt2Ox_n","mean_h")])
print(probe)
write_precise(probe,file.path(folder,"fill_order_example.tsv"))

# 3. Preserve the missing values in the original tables. Use the
# same eligibility, resamples and formulas in both runs.
previous <- bind_rows(lapply(files,technical_contrasts,draws=draws,select_first=FALSE))
write_precise(previous,file.path(folder,"technical.tsv.gz"))
fields <- c(technical_keys,"window","signal")
changes <- full_join(previous,correct,by=fields,suffix=c("_old","_new"),relationship="one-to-one") %>%
  mutate(action=case_when(is.na(n_new)~"inapplicable field",is.na(estimate_old)~"restored",
                          TRUE~"reported"),
         changed=abs(estimate_old-estimate_new),interval_added=is.na(lo_old) & is.finite(lo_new))
counts <- count(changes,control,support,action,interval_added)
print(counts)
restored <- filter(changes,action=="restored")
absent <- filter(changes,action=="inapplicable field")
fixed <- filter(changes,action=="reported")
print(head(select(restored,group,window,mode,layer,estimate_new,lo_new,hi_new)))
stopifnot(all(is.na(absent$estimate_old)),all(restored$signal=="read_weighted"),
          all(restored$support=="pooled"),!anyNA(changes$n_old),max(fixed$changed)==0,
          identical(fixed$lo_old,fixed$lo_new),identical(fixed$hi_old,fixed$hi_new))
write_precise(counts,file.path(folder,"consequences.tsv"))
write_precise(restored,file.path(folder,"restored_estimates.tsv"))
write_precise(absent,file.path(folder,"unavailable_signals.tsv.gz"))
cat(nrow(restored),"read-weighted estimates restored,",nrow(fixed),
    "finite estimates unchanged. Saved evidence in",folder,"\n")
