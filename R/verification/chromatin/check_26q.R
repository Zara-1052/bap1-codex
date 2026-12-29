# verification/chromatin/check_26q.R
# Check the exact-zero correction using HOMER input integers, repeated
# scores and ranked bins. Test all baseline numerical results against
# the prior verified releases to the original 1e-12 bound.
# Working directory: research/R
# Rscript verification/chromatin/check_26q.R
source("verification/chromatin/compare_tables.R")
root <- "26_background/tables/compartment"
out <- file.path(root,"precision")
pc <- readRDS(file.path(root,"pc1.rds"))
adult <- readRDS("31_panels/tables/adult_compartments.rds")
values <- merge(pc,adult[,.(chrom,start,end,ctrl_M1,ctrl_M2,ctrl_M3)],by=c("chrom","start","end"))
setorder(values,pc)
orig <- values[,as.matrix(.SD),.SDcols=c("ctrl_M1","ctrl_M2","ctrl_M3")]
exact <- rowSums(round(1000*orig))
stopifnot(all(exact==pc$ctrl_milli),sum(sign(exact)!=sign(pc$ctrl))==3L)
changes <- fread(file.path(out,"changed_scores.tsv"))
checked <- list()
for (mode in c("neutral","integer_ties")) {
  score <- if (mode=="neutral") replace(pc$ctrl,exact==0,0) else exact
  for (name in c("bins50","qt")) {
    w <- if (name=="bins50") pc$bins else pc$without_gap
    use <- which(w>0L & exact!=0)
    # Repeated values are sorted once. Indexing their order statistics
    # provides a separate check on the weighted-CDF calculation.
    repeated <- sort(rep(score[use],w[use]),method="radix")
    thresholds <- repeated[ceiling(length(repeated)*c(.2,.4,.6,.8))]
    membership <- rep(NA_integer_,nrow(pc))
    membership[use] <- cut(score[use],c(-Inf,thresholds,Inf),right=name=="qt",labels=FALSE)
    updated <- changes[convention==mode & field==name]
    fresh <- pc[[name]]
    fresh[updated$pc] <- updated$updated
    compare_tables(paste0("26_",mode,"_",name),
      data.table(pc=pc$pc,group=fresh),data.table(pc=pc$pc,group=membership),"pc")
  }
}
base <- fread(file.path(out,"grid.tsv.gz"))
keys <- c("conversion","assay","unit","weights","estimator","side","qmode","dmode","split")
historical <- rbindlist(lapply(c("half","full"),function(k)
   cbind(conversion=k,fread(file.path(root,"grid",paste0(k,"_matched_contrasts_all_specs.tsv"))))))
compare_tables("26_precision_grid",base[variant=="historical",!c("variant","previous","change","sign_change")],
               historical,keys,"value",1e-12,thresholds=list(value=0))
verification <- fread(file.path(out,"verifier.tsv.gz"))
check1 <- verification[variant=="historical" & mode %in% c("qu","qt"),!c("variant","mode","previous","change","sign_change")]
all_units <- fread(file.path(root,"verification/b_per_unit.tsv"))
compare_tables("26_precision_recount",check1,all_units,c("assay","unit","quintiles","weights","side"),
               "value",1e-12,thresholds=list(value=0))
check2 <- verification[variant=="historical" & mode %in% c("sign","qsign") & weights=="territory",
                       .(assay,unit,side,value,definition=mode)]
sign_units <- fread(file.path(root,"verification/sign_all_pairs.tsv"))
compare_tables("26_precision_sign",check2,sign_units,c("assay","unit","definition","side"),
               "value",1e-12,thresholds=list(value=0))
all_switches <- fread(file.path(out,"switched.tsv.gz"))
units <- fread(file.path(root,"comparisons/collection_keys.tsv"))
check3 <- merge(all_switches[variant=="historical"],units,by=c("assay","unit"))
check3[side=="pooled",side:="all"]
switches <- fread(file.path(root,"comparisons/specifications_by_conversion.tsv"))[spec!="opus_reported" &
              conversion %in% c("half","full")]
fresh <- check3[,.(mark,age,unit=reported,side,conversion,spec,value,n_strata,domain_bins=domain_bins_used)]
compare_tables("26_precision_switches",fresh,switches,c("mark","age","unit","side","conversion","spec"),
               "value",1e-12,thresholds=list(value=0))
all <- rbindlist(lapply(list(grid=base,verifier=verification,switched=all_switches),
 function(d)d[,.(assay,unit,side,variant,value,previous,change,sign_change)]),idcol="table")
stopifnot(all(all$sign_change==(sign(all$value)!=sign(all$previous))),
          max(abs(all$value-all$previous-all$change))<1e-12)
print(all[variant=="neutral",.(n=.N,max_abs=max(abs(change)),sign_changes=sum(sign_change)),by=table])
cat("Historical, neutral, integer-tie, strict and interpolation alternatives checked\n")
