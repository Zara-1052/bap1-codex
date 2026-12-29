# verification/chromatin/check_28ab.R
# Exact categories, historical mask decisions and integer counts. The
# first full pass used native doubles. Allow 1e-12 for log ratios and
# reductions only. Require identical support thresholds.
# Working directory: research/R
# Rscript verification/chromatin/check_28ab.R
source("verification/chromatin/compare_tables.R")
source("shared/precision.R")
root <- "28_specificity/tables"
pools <- file.path(root,"pools")
ref <- "../investigations/ub_composition/specific/results"
legacy <- file.path(ref,"archive_run3_global_only")
observations <- fread(file.path(pools,"by_chromosome.tsv"))
old <- fread("../investigations/ub_composition/results/counts_H2AK119ubLate.tsv")
depth <- observations[,.(n_unique=sum(n_all),n_readable_mid=sum(readable)),by=srr]
compare_tables("28_depth",depth,old[,.(srr,n_unique,n_readable_mid=n_unique-n_unreadable)],"srr")
for (variant in c("global","local")) {
  before <- if (variant=="global") legacy else ref
  dates <- fread(file.path(pools,paste0(variant,"_date_shifts.tsv")))
  compare_tables(paste0("28_",variant,"_offsets"),dates,file.path(before,"date_shifts.tsv"),"date",
          grep("shift|pseudocount",names(dates),value=TRUE),1e-12)
  for (universe in c("me3","ub")) {
    name <- if(universe=="me3") "me3" else "ubconsensus"
    prior <- fread(file.path(before,paste0("peaks_",name,".tsv.gz")),na.strings=c("","NA"))
    current <- readRDS(file.path(root,variant,paste0("peaks_",universe,".rds")))
    prior[,id:=.I-1L]
    current[,id:=.I-1L]
    if (!setequal(names(prior),names(current))) {
      print(setdiff(names(prior),names(current)))
      print(setdiff(names(current),names(prior)))
    }
    quantities <- grep("^(off_|excess_|T$)",names(prior),value=TRUE)
    compare_tables(paste0("28_",variant,"_",universe),current,prior,c("id","chrom","start","end"),
         quantities,1e-12,thresholds=list(T=c(5,10,25)))
  }
  compare_tables(paste0("28_",variant,"_hox_libraries"),file.path(root,"hox_library_shares.tsv"),
       file.path(before,"hox_library_shares.tsv"),c("cluster","region","library"),"share",1e-12)
  hox <- fread(file.path(root,variant,"hox_by_date.tsv"))
  compare_tables(paste0("28_",variant,"_hox_counts"),hox,file.path(before,"hox_by_date.tsv"),
      c("cluster","region","date"),grep("^excess_|^log2",names(hox),value=TRUE),1e-12)
  compare_tables(paste0("28_",variant,"_full_peak_composition"),file.path(root,if(variant=="global")"global" else ".","diffbind_composition.tsv"),
          file.path(before,"diffbind_composition.tsv"),c("set","cls"),c("frac_territory","frac_ctrl_frags","frac_mut_frags"),1e-12)
}
hox <- fread(file.path(root,"local/hoxb_boundaries.tsv"))[region=="me3_peak_bins"][order(cluster,date)]
reference <- c(-.776,-.856,-.696,-1.023,-.806,-.886,-.703,-1.032)
stopifnot(all(round(hox$excess_q01,3L)==reference))
coverage <- fread(file.path(root,"hox_libraries_all.tsv"))[cluster %in% c("HoxB","HoxB_expanded") & region=="me3_peak_bins"]
stopifnot(all(coverage$n_bins==ifelse(coverage$cluster=="HoxB",2372,2844)))
cat("Both HoxB window memberships and all 8 rounded excesses verified\n")
# The out-of-bounds chr5 interval can address 200 chr6 bins only
# through the old concatenated index. Check the a priori boundaries.
fault <- fread(file.path(pools,"invalid_mask_intervals.tsv"))
bad <- fread(file.path(pools,"displaced_bins.tsv"))
stopifnot(nrow(fault)==1L,fault$chrom=="chr5",fault$start>fault$chrom_size,
   nrow(bad)==200L,all(bad$chrom=="chr6"),identical(bad$start,seq.int(7490300L,7500250L,50L)),
   sum(bad$class=="quiet_inter")==119L,sum(bad$class=="unreadable")==81L)
stats <- list()
for (name in c("me3","ub")) {
  path <- paste0("peaks_",name,".rds")
  historical <- readRDS(file.path(root,"local",path))
  corrected <- readRDS(file.path(root,"corrected",path))
  fixed <- grep("^(off_|excess_|localq_)",names(historical),invert=TRUE,value=TRUE)
  stopifnot(identical(as.data.frame(historical[,..fixed]),as.data.frame(corrected[,..fixed])))
  for (metric in c("q01","q0","local250","local1000")) {
    fields <- grep(paste0("^off_",metric,"_"),names(historical),value=TRUE)
    before <- as.matrix(historical[,..fields])
    now <- as.matrix(corrected[,..fields])
    diff <- abs(before-now)
    moved <- rowSums(diff>0,na.rm=TRUE)>0 | rowSums(xor(is.na(before),is.na(now)))>0
    if (startsWith(metric,"local")) stopifnot(all(corrected$chrom[moved]=="chr6"))
    stats[[paste(name,metric)]] <- data.table(universe=name,metric,records=nrow(before),
          changed=sum(moved),max_change=max(diff,na.rm=TRUE),
          eligibility=sum(xor(rowSums(is.na(before))>0L,rowSums(is.na(now))>0L)))
  }
}
impacts <- rbindlist(stats)
print(impacts)
write_precise(impacts,"verification/chromatin/28_interval_changes.tsv")
