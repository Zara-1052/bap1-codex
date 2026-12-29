# verification/chromatin/check_28cd.R
# Exact sampled coordinates, source-peak identities, multiplicity, counts
# and local eligibility in each surviving sampled table. Allow 1e-12
# absolute plus 1e-14 relative for observed offset and abundance arithmetic.
# Working directory: research/R
# Rscript verification/chromatin/check_28cd.R
source("verification/chromatin/compare_tables.R")
source("shared/precision.R")
root <- "28_specificity/tables"
ref <- "../investigations/ub_composition/specific/results"
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
preserved <- file.path(work,"scratch/opus/specific")
compare <- metrics <- summaries <- list()

for (release in c("local","global","corrected","float32","width_only")) {
  path <- file.path(root,release)
  sizes <- fread(file.path(path,"placement/support.tsv"))
  runs <- fread(file.path(path,"placement/quiet_runs.tsv"))
  print(runs[,.(release,runs=sum(runs),bins=sum(bins),no_gaps=sum(uninterrupted)),by=space])
  if (release %in% c("local","global")) {
    source <- if(release=="global") file.path(ref,"archive_run3_global_only") else ref
    old <- jsonlite::fromJSON(file.path(source,"run_meta.json"))
    for (space_id in c("q01","q0")) {
      stopifnot(runs[space==space_id,sum(runs)]==old[[paste0("quiet_runs_",space_id)]])
      for (family in c("me3","ub")) {
        original <- old[[paste("k",family,space_id,sep="_")]]
        actual <- sizes[space==space_id & universe==family,density_ratio]
        stopifnot(length(actual)==4L,max(abs(original-actual))<1e-12)
      }
    }
  }
  if (release=="float32") {
    x <- fread(file.path(path,"placement/support.tsv"))[kind=="samewidth"][order(universe,-space)]
    reported <- c(5.280,5.394,5.956,6.084)
    stopifnot(all(round(x$density_ratio,3L)==reported))
  }
  for (family in c("me3","ub")) for (space_id in c("q01","q0")) for (kind in c("primary","samewidth")) {
    key <- paste(family,space_id,kind,sep="_")
    filename <- file.path(preserved,paste0("null_v2_",key,".tsv.gz"))
    current <- readRDS(file.path(path,"null",paste0(key,".rds")))
    id <- c("peak","draw")
    stopifnot(!anyDuplicated(current,by=id))
    # Genomic intervals in a draw can span unreadable bases but may
    # never share an eligible quiet bin. Their spans are disjoint too.
    ordered <- current[order(draw,chrom,start,end)]
    stopifnot(ordered[,all(head(end,-1L)<=tail(start,-1L)),by=.(draw,chrom)][,all(V1)])
    if (release=="local" && file.exists(filename)) {
      original <- fread(filename,na.strings=c("","NA"))
      fields <- names(original)
      compare_tables(paste0("28_window_",key),current[,..fields],original,id,
             grep("^off_|^T$",fields,value=TRUE),1e-12,1e-14,thresholds=list(T=c(10,25)))
    }
    if (release %in% c("local","float32")) {
      second <- if(release=="local") "corrected" else "width_only"
      corrected <- readRDS(file.path(root,second,"null",paste0(key,".rds")))
      x <- merge(current,corrected,by=id,suffixes=c("_old","_new"),all=TRUE)
      thresholds <- if(release=="local") c(10L,25L) else c(5L,10L,25L)
      metrics[[paste(release,key)]] <- data.table(release,key,old=nrow(current),new=nrow(corrected),
        changed_width=sum(x$quiet_bins_old!=x$quiet_bins_new,na.rm=TRUE),
        new_position=sum(x$chrom_old!=x$chrom_new | x$start_old!=x$start_new | x$end_old!=x$end_new,na.rm=TRUE),
        old_one_bin=sum(current$quiet_bins==1L),new_one_bin=sum(corrected$quiet_bins==1L),
        old_empty=sum(current$T==0),new_empty=sum(corrected$T==0),threshold=thresholds,
        old_pass=vapply(thresholds,function(a)sum(current$T>=a),0),
        new_pass=vapply(thresholds,function(a)sum(corrected$T>=a),0),
        eligibility_change=vapply(thresholds,function(a)sum(xor(x$T_old>=a,x$T_new>=a),na.rm=TRUE),0))
    }
  }
}
changes <- rbindlist(metrics)
print(changes[threshold==10])
write_precise(changes,"verification/chromatin/28_window_changes.tsv")
