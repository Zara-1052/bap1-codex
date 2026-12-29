# verification/chromatin/check_24ef.R
# Thresholds, class counts, mappings and fragment sums must match exactly.
# Double-precision signal totals allow 2e-13 relative and correlations
# and log ratios allow 1e-11 absolute for reduction order. For compressed
# region files retain the original row number as well as the full BED key.
# The whole-bin and original pyBigWig base sums are first tested at the
# same 1e-10 absolute, 2e-13 relative tolerances.
source("verification/chromatin/compare_tables.R")
out <- "24_scale/tables/trace"
reference <- "../investigations/ub_composition/lab_trace/results"
audit <- "../reviews/opus_audit/code_delegates_1"
a <- file.path(audit,"results")
v <- file.path(audit,"verify/results")
read_fresh <- function(name) fread(file.path(out,paste0(name,".tsv")),na.strings=c("NA",""))
test <- function(name,key,fields=character(),atol=0,rtol=0) {
  compare_tables(paste0("24ef_",name),read_fresh(name),file.path(reference,paste0(name,".tsv")),
                 key,fields,atol,rtol)
}
test("quantiles",c("type","lib"),c("frac_kept_zero","nf_z99","nf_z99_autosomes"),1e-14)
test("threshold_location",c("type","lib","selection"))
test("threshold_fractions",c("type","lib","selection"),grep("^f_",names(read_fresh("threshold_fractions")),value=TRUE),1e-14)
sums <- read_fresh("class_sums")
fields <- names(sums)[-(1:3)]
test("class_sums",c("type","lib"),fields,rtol=2e-13)
ref_sums <- fread(file.path(reference,"class_sums.tsv"))
compare_tables("24ef_coverage_exact",sums[grepl("^frag",type)],ref_sums[grepl("^frag",type)],c("type","lib"))
correlations <- read_fresh("chr19_mapping")
old <- fread(file.path(reference,"chr19_mapping.tsv"))
setnames(old,1L,"track")
compare_tables("24ef_chr19_mapping",correlations,old,"track",setdiff(names(old),"track"),1e-11)
rounding <- read_fresh("rounding_by_track")
print(rounding)
stopifnot(all(rounding$different==0),sum(rounding$n)==632106504)
test("factors","lib",setdiff(names(read_fresh("factors")),c("lib","date","genotype","observed_rnorm_over_input")),
     rtol=2e-13)
for (name in c("date_effects","date_effects_dec_sensitivity","offset_summary")) {
  keys <- if(name=="offset_summary") "date" else c("date","scale")
  test(name,keys,setdiff(names(read_fresh(name)),keys),atol=1e-11)
}
compare_tables("24f_coverage",read_fresh("coverage_per_fragment"),file.path(a,"c2_coverage_per_fragment.tsv"),
               c("type","lib"),"cov_per_fragment",1e-13)
prediction <- read_fresh("predictions")
compare_tables("24f_prediction",prediction,file.path(a,"c11_offset_prediction.tsv"),c("type","date"),
               setdiff(names(prediction),c("type","date")),1e-11)
v5 <- prediction[type=="frag_q30u",.(date=as.character(date),observed=observed_offset,
           pred_share=predicted_share_scale,pred_per_fragment=predicted_original_per_fragment,
           resid_share,resid_per_fragment=resid_original)]
v5 <- rbind(v5,v5[,c(list(date="mean"),lapply(.SD,mean)),.SDcols=names(v5)[-1L]])
compare_tables("24f_v5",v5,file.path(v,"v5_offset_prediction.tsv"),"date",names(v5)[-1L],1e-11)
by_library <- read_fresh("library_stats")
by_library[,lib:=sub("H2AK119ubLate","",public_name)]
by_library[,genotype:=ifelse(grepl("Mut",lib),"mut","ctrl")]
p99 <- read_fresh("quantiles")[type=="frag_q30u"]
cov <- read_fresh("coverage_per_fragment")[type=="frag_q30u"]
by_library[,z99:=p99$z99[match(lib,p99$lib)]]
by_library[,readable_cov_total:=cov$readable_cov[match(lib,cov$lib)]]
compare_tables("24f_v5_by_lib",by_library[,!c("lib")],file.path(v,"v5_z99_by_library.tsv"),"srr",
               c("cov_all_per_frag","cov_readable_per_frag","mean_span"),5e-13)
regions <- readRDS(file.path(out,"region_sums.rds"))
# Only the original quiet-window rnorm query used native floating products.
# Preserve the separate whole-bin discrepancy in 24e_whole_bin_vs_native.tsv.
native <- readRDS(file.path(out,"native_ub.rds"))$quiet
stopifnot(identical(colnames(native),names(regions$rnorm$quietwin)[-(1:3)]))
regions$rnorm$quietwin <- cbind(regions$rnorm$quietwin[,.(chrom,start,end)],as.data.table(native))
for (k in c("frag_all","frag_q30u","input","rnorm")) {
  for (s in names(regions[[k]])) {
    if (k=="input" && s=="quietwin") next
    id <- paste("region_sums",s,k,sep="_")
    x <- copy(regions[[k]][[s]])
    y <- fread(file.path(reference,paste0(id,".tsv.gz")))
    target <- if(startsWith(k,"frag")) character() else names(x)[-(1:3)]
    x[,row:=.I]
    y[,row:=.I]
    compare_tables(paste0("24ef_",id),x,y,c("row","chrom","start","end"),target,1e-10,2e-13)
  }
}
