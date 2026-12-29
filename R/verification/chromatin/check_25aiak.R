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
# The earlier wide table was exported at five significant figures
# after reading the nine-figure DNA table. Compare keys, assignments
# and counts exactly. Scientific effects are compared at their own
# archived precision before comparing the group averages.
source("25_assays/excess_share.R")
dir <- file.path(out,"support")
old <- take(reference,"ring_dna_summits_with_pair_support.tsv.gz")
sites <- readRDS(file.path(dir,"summit_support.rds"))
old[group=="",group:=NA_character_]
sites[group=="",group:=NA_character_]
fields <- grep("^(mc_|hmc_|total_|Gu_)",names(sites),value=TRUE)
sites[,(fields):=lapply(.SD,reported,9),.SDcols=fields]
compare_printed("25ai_sites",sites,old,c("panel","row"),"%.5g",
                quantities=c(fields,paste0("clfc_p",1:4)))
compare_printed("25ai_dna",take(dir,"dna_by_support.tsv")[version=="printed",!"version"],
                take(reference,"ring_dna_sets_by_support.tsv"),c("frame","set"),"%.4f",
                exact=c("n","n_ctrl_ac","n_other","n_ring_peaks"))
valley <- take(dir,"valley_by_support.tsv")
compare_printed("25aj_valley",valley,take(reference,"valleys_sets_by_support.tsv"),c("early","late","set"),
                "%.4f",exact=c("n","n_early_only"))
z <- valley[set=="R_gain"]
f <- take("44_valleys/tables/fate.tsv.gz")[cut==30 & panel=="ring" & group=="R_gain" &
     state=="early_only" & category=="absolute" & measure=="core_total_interaction"]
stopifnot(nrow(f)==1L,all(z$n==756L),all(z$n_early_only==c(144L,143L,145L,144L)),
          all(round(z$interaction_early_only,3)==c(-13.647,-14.174,-14.291,-14.955)),
          abs(mean(z$interaction_early_only)-f$value)<2e-12,
          all(round(c(f$value,f$lo,f$hi),6)==c(-14.266928,-16.714710,-11.819146)))
print(f[,.(n_min,n_max,value,lo,hi)])
versions <- c("retained", "connected")
for (label in versions) {
  df <- take(dir,paste0(label,"_relative_sites.tsv.gz"))
  old <- take("../investigations/polycomb/results/ring_site_support.tsv.gz")
  fields <- c("landmark","chrom","center","relative_new","ring_gain")
  compare_tables(paste0("25ak_sites_",label),df[,..fields],old[,..fields],"landmark")
  compare_tables(paste0("25ak_counts_",label),take(dir,paste0(label,"_relative_gains.tsv")),
                 take(reference,"polycomb_sites_by_support.tsv"),"relative_new")
}
compare_tables("25ak_connected_to_retained", take(dir,"connected_relative_sites.tsv.gz"),
               take(dir,"retained_relative_sites.tsv.gz"), "landmark")
cat("All site-level support and held-out estimates verified.\n")
