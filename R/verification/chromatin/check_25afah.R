source("verification/chromatin/compare_printed.R")
source("25_ring1b/ring_windows.R")
out <- "25_ring1b/tables"
origin <- "../reviews/opus_audit/ring1b_propagation"
reference <- file.path(origin,"results")
diffbind <- file.path(reference,"diffbind")
superseded <- file.path(origin,"superseded")
review <- file.path(origin,"verify/results")
logs <- file.path(origin,"logs")
core <- file.path(out,"core")
models <- file.path(out,"models")
lab <- "/data2/rs_256/workdir/DPA/fin_forfigures"
take <- function(path,...) fread(file.path(path,...),na.strings=c("NA",""),integer64="double")
read_effects <- function(path) {
  t <- take(path)
  fields <- tstrsplit(t$key," ",fixed=TRUE)
  t[,peak:=full_key(fields[[1]],fields[[2]],fields[[3]])]
  t[,key:=NULL]
  t
}
# Every reported axis statistic and average was archived to four
# decimal places. Sample, comparison and subset counts are exact.
dir <- file.path(out,"support")
for (label in c("all","auto_no_chr8")) {
  path <- if (label=="all") reference else file.path(reference,label)
  compare_printed(paste0("25af_projection_",label),take(dir,"projections.tsv")[panel==label,!"panel"],
                  take(path,"genotype_axis_projection.tsv"),"library","%.4f",exact="n_min20")
  compare_printed(paste0("25af_pairs_",label),take(dir,"pair_tests.tsv")[panel==label,!"panel"],
                  take(path,"genotype_axis_pair_correlations.tsv"),"contrast","%.4f")
  compare_printed(paste0("25af_ub_",label),take(dir,"ub_effects.tsv")[panel==label,!"panel"],
                  take(path,"genotype_axis_ub_sites.tsv"),c("contrast","ub_summit","ring_subset"),"%.4f",exact="n")
}
a <- take(dir,"axis_tests.tsv")
b <- take(dir,"heldout.tsv")
comparisons <- c("counts_for_eval","call_design","norm","direction","eval_pair")
compare_printed("25ag_axis",a[version=="historical",!"version"],take(reference,"dedup_axis_tests.tsv"),
                c("counts","test","item"),"%.4f")
compare_printed("25ag_replication",b[version=="historical",!"version"],take(reference,"heldout_replication.tsv"),
                comparisons,"%.4f",exact="n_calls")
u <- take(dir,"independent_sites.tsv")
v <- take(dir,"independent_projection.tsv")
compare_printed("25ah_sites",u[version=="historical",!"version"],take(review,"phenotype_ub_sites_verifier.tsv"),
                c("counts","contrast"),"%.4f",exact=c("n_gain","n_loss","n_none","n_other"))
compare_printed("25ah_projection",v[version=="historical",!"version"],take(review,"projection_p4_axis_verifier.tsv"),
                c("counts","library"),"%.4f")
d <- readRDS(file.path(dir,"independent_inputs.rds"))
stopifnot(identical(d$classes$historical,d$classes$corrected))
compare_tables("25ah_ub_corrected",u[version=="corrected",!"version"],
               u[version=="historical",!"version"],c("counts","contrast"))
compare_tables("25ah_axis_corrected",v[version=="corrected",!"version"],
               v[version=="historical",!"version"],c("counts","library"))
changes <- dcast(a,counts+test+item~version,value.var="value")
changes[,endpoint_difference:=whole-historical]
changes[,autosome_difference:=autosomal-historical]
changes[,sign_flip:=sign(historical)!=sign(autosomal)]
print(changes[,.(max_endpoint=max(abs(endpoint_difference)),max_autosome=max(abs(autosome_difference)),
                  flips=sum(sign_flip)),by=test])
fwrite(changes,"verification/chromatin/25ag_test_changes.tsv",sep="\t")
print(b[,.(min_agreement=min(frac_same_dir),max_agreement=max(frac_same_dir)),by=.(version,counts_for_eval)])
cat("One-base offset on the independent ubiquitin summits affected no assignment or estimate.\n")
