# verification/chromatin/check_26np.R
# Full probability cells and contrasts use the log-share tolerance of
# 1e-12 established in 26j–m. Original printed effects must reproduce to
# the exact six-decimal field. Signs and all reported group sizes exact.
# Working directory: research/R
# Rscript verification/chromatin/check_26np.R
source("verification/chromatin/compare_printed.R")
root <- "26_background/tables/compartment"
study <- "../reviews/opus_audit/rederive_me3_compartment"
archived <- function(name) fread(file.path(study,"results",paste0(name,".tsv")))
grid <- function(name) fread(file.path(root,"grid",paste0(name,".tsv")))
compare <- function(name) fread(file.path(root,"comparisons",paste0(name,".tsv")))
verify <- function(name,old=FALSE) {
  path <- if(old) file.path(study,"verify/results") else file.path(root,"verification")
  fread(file.path(path,paste0(name,".tsv")))
}
freeze <- grep("^[-] ",readLines(file.path(study,"FREEZE.md")),value=TRUE)
files <- sub("^[-] .([^ ]+). .*$","\\1",freeze)
hashes <- sub("^.* ","",freeze)
digests <- vapply(files,function(name)strsplit(system2("sha256sum",file.path(study,name),stdout=TRUE)," ")[[1L]][1L],"")
receipts <- data.table(files,hashes,actual=unname(digests))
fwrite(receipts,"verification/chromatin/26_freeze.tsv",sep="\t")
stopifnot(length(files)==8L,all(receipts$hashes==receipts$actual))
cat("All",nrow(receipts),"frozen files match their original receipts\n")

# The 24 variants for each assay and side were all retained. Inspect
# relative and absolute changes against the original decision thresholds.
keys <- c("assay","unit","qmode","dmode","split","weights","estimator","side")
ref <- archived("b_matched_contrasts_all_specs")
fresh <- grid("half_matched_contrasts_all_specs")
compare_tables("26_grid",fresh,ref,keys,"value",1e-12,thresholds=list(value=0))
distance <- "b_domain_territory_by_distance_bin"
compare_tables("26_distance",grid(distance),archived(distance),"db")
old_means <- ref[,.(mean=mean(value),n=.N,n_neg=sum(value<0)),by=setdiff(keys,"unit")]
means <- grid("specification_means")[conversion=="half",!"conversion"]
compare_tables("26_grid_means",means,old_means,setdiff(keys,"unit"),"mean",1e-12,thresholds=list(mean=0))
ranges <- old_means[,.(mean_min=min(mean),mean_max=max(mean),n_neg_min=min(n_neg),n_neg_max=max(n_neg),
                        n_specs=.N),by=.(assay,side)]
compare_tables("26_grid_ranges",grid("sign_ranges")[conversion=="half",!"conversion"],ranges,
               c("assay","side"),c("mean_min","mean_max"),1e-12)
paired <- c("mark","age","unit","side")
name <- "opus_per_unit_from_opus_counts"
compare_tables("26_old_rules",compare(name),archived(name),paired,"value",1e-12,thresholds=list(value=0))
name <- "b_spec_comparison_per_unit"
compare_tables("26_unit_specs",compare(name),archived(name),c(paired,"spec"),"value",1e-12,thresholds=list(value=0))
name <- "b_spec_comparison_wide"
effects <- setdiff(names(archived(name)),paired)
wide <- compare(name)
# The primary R difference itself crosses zero once at 2^-52. Keep
# that failure in 26_native_differences.tsv. Check the 0.03 decision
# for native R, and check all signs with the original log2 arithmetic.
log_delta <- compare("logarithm_changes")
stopifnot(nrow(log_delta[changed_sign==TRUE])==1L,
    log_delta[changed_sign==TRUE,unit]=="260810_pair2",
    log_delta[changed_sign==TRUE,side]=="B",
    log_delta[changed_sign==TRUE,diff_replica_opus]== -2^-52,
    log_delta[changed_sign==TRUE,historical_log2]==0)
compare_tables("26_native_replica",wide[,c(paired,"diff_replica_opus"),with=FALSE],
    archived(name)[,c(paired,"diff_replica_opus"),with=FALSE],paired,"diff_replica_opus",1e-12,
    thresholds=list(diff_replica_opus=c(-.03,.03)))
as_logged <- copy(wide)
as_logged[log_delta,on=paired,diff_replica_opus:=i.historical_log2]
compare_tables("26_unit_changes",as_logged,archived(name),paired,effects,1e-12,
               thresholds=setNames(rep(list(c(-.03,0,.03)),length(effects)),effects))
strata <- fread(file.path(root,"comparisons/specification_cells.tsv.gz"))
totals <- readRDS(file.path(root,"strata.rds"))$libraries[route %in% c("common","half"),.(libraries=.N),by=assay]
strata[totals,on="assay",n_libraries:=i.libraries]
strata[,seen:=sum(n_zero_D)<n_libraries[1L] & sum(n_zero_Q)<n_libraries[1L],
       by=.(spec,assay,conversion,q,dist)]
stopifnot(is.integer(strata$q),all(strata$q %in% 1:5),uniqueN(strata$spec)==6L,
          all(strata$keep == (strata$quiet_bins>0 & strata$domain_bins>0 &
              is.finite(strata$difference) &
              (!strata$spec %in% c("replica_but_no_pseudo_thin10","blind_primary") | strata$min_count>=10L) &
              !(strata$spec=="replica_but_zero_filled" & !strata$seen))))
name <- "full_vs_half_matched_opus_spec"
compare_tables("26_both_mates",compare(name),archived(name),c("assay","side","unit"),
               c("full","half","full_minus_half"),1e-12,
               thresholds=list(full=0,half=0,full_minus_half=c(-.03,0,.03)))
name <- "o3_quiet_strata_ub_adult_by_date"
compare_tables("26_quiet_strata",compare(name),archived(name),c("kind","stratum","unit"),
               "eff",1e-12,thresholds=list(eff=0))

# The first verifier launch used column 7 in a six-field table. Check
# all available fragment counts before the colliding outputs were stopped.
meta <- fread(file.path(study,"verify/libraries.tsv"))
broken <- if(ncol(meta)<7L) rep("",nrow(meta)) else meta[[7L]]
old_map <- data.table(path=meta$path,first_attempt=paste0(broken,".npz"),guarded=paste0(meta$id,".npz"))
stopifnot(uniqueN(old_map$first_attempt)==1L,uniqueN(old_map$guarded)==nrow(old_map))
fwrite(old_map,"verification/chromatin/26_launch_names.tsv",sep="\t")
logs <- list.files(file.path(study,"verify/logs/failed_first_launch"),pattern="log$",full.names=TRUE)
lines <- grep("unique_mapq30",unlist(lapply(logs,readLines)),value=TRUE)
partial <- fread(text=paste(lines,collapse="\n"),header=FALSE)
previous <- partial[,.(path=V2,n_all=V4,n_unique=V6,without_gap=V8)]
new <- readRDS(file.path(root,"strata.rds"))$libraries
current <- merge(new,meta[,.(path,id)],by="id")
compare_tables("26_partial_counts",current[path %in% previous$path,.(path,n_all,n_unique,without_gap)],
               previous,"path")
cat("First-launch keys",uniqueN(old_map$first_attempt),"new keys",uniqueN(old_map$guarded),"\n")
# Preserve the first incomplete comparison and check the listed keys
# against both the failed-run log and the recovered 36-row table.
first <- verify("unmatched_pairing_attempt")
added <- verify("restored_pairs")
stopifnot(nrow(first)==24L,nrow(added)==12L,all(added$assay=="ring1b_half"))
old <- readLines(file.path(study,"verify/logs/vcontrast_run1_ring1b_units_unmatched.log"))
summary <- grep("unit comparison with auditor",old,value=TRUE)
stopifnot(grepl("n = 24 ",summary),!any(first$assay=="ring1b_half"))
cat("First join",nrow(first),"and restored",nrow(added),"RING1B unit comparisons\n")
documents <- list(
  b_per_unit=c("assay","quintiles","weights","side","unit"),
  b_means=c("assay","quintiles","weights","side"),
  b_compare_opus_means=c("assay","side"),
  b_compare_auditor_units=c("assay","side","unit"),
  f1_full_minus_half=c("assay","unit","side"),
  f2_sign_means=c("assay","side"),
  f2_sign_per_unit=c("assay","side","unit"),
  f2_qsign_means=c("assay","side"),
  f2_qsign_per_unit=c("assay","side","unit"))
for (name in names(documents)) {
  earlier <- verify(name,TRUE)
  x <- verify(name)
  compare_printed(paste0("26_",name),x,earlier,documents[[name]],"%.6f",
                  exact=c("n","n_units","n_neg","n_cells","opus_n_neg","verifier_n_neg"))
  if ("value" %in% names(earlier)) {
    setorderv(x,documents[[name]])
    setorderv(earlier,documents[[name]])
    stopifnot(all(sign(x$value)==sign(earlier$value)))
  }
}
cat("Verified all original and verifier tables in the independent review\n")
