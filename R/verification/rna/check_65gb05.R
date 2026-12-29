# From research/R    Rscript verification/rna/check_65gb05.R
source("verification/rna/gst_checks.R")
x <- read_gst("adult_stacked.tsv")
ref <- ref_gst(old_runs,"run_overlap_states.tsv")
ref <- subset(ref,set=="autosomes" & group %in% c("Feb up","Feb down","Aug up","Aug down"))
ref$called_mixed[is.na(ref$called_mixed)] <- 0L
ref$discordant <- ref$called_opposite+ref$called_mixed
keys <- paste(ifelse(x$release=="February windows","Feb","Aug"),ifelse(x$direction=="Gain","up","down"))
j <- match(keys,ref$group)
k <- match(x$state,names(ref))
values <- as.matrix(ref)[cbind(j,k)]
checks <- list(labels=part4("stack counts",x$count,as.numeric(values)),
               shares=part4("stack shares",x$proportion,as.numeric(values)/ref$n[j],1e-12))
a <- ref_gst(old_runs,"aug_regions_feb_status.tsv.gz")
either <- a$n_feb>0 & (a$aug_call!=0 | a$feb_up+a$feb_down>0)
mismatch <- either & sign(a$aug_Fold)!=sign(a$feb_fold_minfdr)
checks$ids <- part4("unequal sign among either",read_gst("single_call_signs.tsv")$aug_id,a$aug_id[mismatch])
stopifnot(sum(either)==8323,sum(mismatch)==14,all(a$st[mismatch]=="tested_not_called"))
center <- read_gst("centered_calls.tsv")
lab <- read_results("feb")
i <- center$autosomal
r <- lab[center$feb_id[i]+1L,]
checks$center <- part4("released center call labels",center$call[i],ifelse(r$FDR<.05,sign(r$Fold),0))
finish_arrays(checks,"b05")
