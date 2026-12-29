# verification/chromatin/check_24cd.R
# Exact coordinates, sampled membership, hashes and counts. For published
# double ratios and rounded means allow 5e-13 absolute for serialization
# and pairwise summation. Check the lower-precision printed logs separately.
source("verification/chromatin/compare_tables.R")
out <- "24_scale/tables/trace"
trace <- "../investigations/ub_composition/lab_trace"
audit <- "../reviews/opus_audit/code_delegates_1"
v <- file.path(audit,"verify/results")
stats <- fread(file.path(out,"library_stats.tsv"))
compare_tables("24c_depth",stats,file.path(v,"v1_library_stats.tsv"),"srr",
               c("cov_all_per_frag","cov_readable_per_frag","mean_span"),5e-13)
compare_tables("24c_bias",file.path(out,"depth_bias.tsv"),file.path(v,"v9_cov_per_fragment_bias.tsv"),
               "date",c("cov_all_per_frag","cov_readable_per_frag","mean_span"),5e-13)
from_log <- fread(file.path(trace,"logs/frag_coverage.log"),header=FALSE,col.names=c("srr","n_all","n_unique"))
compare_tables("24c_library_counts",stats[,.(srr,n_all,n_unique)],from_log,"srr")
compare_tables("24d_draw",file.path(out,"quietwin_regions.tsv.gz"),file.path(trace,"results/quietwin_regions.tsv.gz"),
               c("chrom","start","end"),c("frac_genic","frac_quiet_readable"),5e-15)
candidates <- readRDS(file.path(out,"quiet_candidates.rds"))
actual <- fread(file.path(out,"quietwin_regions.tsv.gz"))
stopifnot(nrow(candidates)==364265L,all(candidates$frac_quiet_readable>=.5),
          identical(candidates[selected==TRUE,.(chrom,start,end)],actual[,.(chrom,start,end)]))
overlap <- fread(file.path(out,"overlap_totals.tsv"))
# The original interval comparisons are printed in c7_overlap_checks.log.
lines <- readLines(file.path(audit,"logs/c7_overlap_checks.log"))
parts <- gsub(",","",sub(".*autosomal rows ","",lines[grepl("autosomal rows",lines)]))
values <- t(vapply(parts,function(x) as.numeric(strsplit(gsub("[^0-9.]+"," ",x)," ")[[1L]]),numeric(6)))
original <- data.table(set=c("me3ctrl","me3late","pcgenes","ub_tests"),values)
setnames(original,names(overlap))
overlap[,redundancy:=round(redundancy,4)]
compare_tables("24d_overlaps",overlap,original,"set")
runs <- fread(file.path(out,"quiet_runs.tsv"))
results <- runs[,.(bins=sum(quiet),nonN_fraction=round(sum(nonN)/sum(quiet),4),
                   n_runs=sum(n_runs),mean_bp=round(sum(clean_quiet)*50/sum(n_runs)),
                   joined=sum(joined_runs))]
# Log-only comparisons c12_quiet_runs.log and v6_rf_checks.log.
compare_tables("24d_quiet_runs",results,
  data.table(bins=18809328,nonN_fraction=.9700,n_runs=1915128,mean_bp=487,joined=31095),"bins")
eligible <- readRDS(file.path(out,"eligibility.rds"))
checks <- eligible[set %in% c("me3late","quietwin"),
                   .(n=.N,mean=round(mean(nonN/nb),4),median=round(median(nonN/nb),4)),by=set]
compare_tables("24d_nonN",checks,data.table(set=c("me3late","quietwin"),n=c(15369,15000),
                  mean=c(.9464,.7251),median=c(.9553,.7204)),"set")
print(eligible[set=="quietwin",.(strict=sum(strict5),ub=sum(ub_outcome),other=sum(near_other & !ub_outcome))])

# Preserve the hashes in the reported prefix length, plus full local MD5s.
measured <- fread(file.path(out,"version_hashes.tsv"))
md5 <- fread(file.path(trace,"results/track_md5.txt"),header=FALSE,
             col.names=c("lib","plotted","rnorm","input","ab"))
for (k in names(md5)[-1]) {
  md5[,(k):=sub(".*=","",get(k))]
  measured[,(k):=substr(get(paste0(k,"_hash")),1,12)]
}
compare_tables("24e1_hash",measured[,.(lib,plotted,rnorm,input,ab)],md5,"lib")
stopifnot(measured[lib=="Ctrl5",ab_size<plotted_size & alternate_ab_hash==plotted_hash])
cat("Candidate universe, random draw, all paired coverage summaries and 48 reported hashes matched\n")
