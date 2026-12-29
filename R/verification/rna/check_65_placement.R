# Rscript verification/rna/check_65_placement.R (mariner_env).
# Compare old counts and rounded moments, legal-start support and
# pair counts, deterministic expectations and every verifier draw.
source("verification/rna/overlap_checks.R")
history <- file.path(dirname(placement),"history")
all <- read_o("statistics.tsv",history)
display <- read_o("spatial_display.tsv",history)
# Historic script uses rounded means, SDs and z at 3 places, O/E at
# 4 and bp expectation at 1. Compare all fields, including BH.
for (family in unique(paste(all$study,all$geometry,sep="_"))) {
  source <- switch(family,
    adult_fullpeak=file.path(archive,"adult_candidate.csv"),
    S1G_candidate_fullpeak=file.path(archive,"development_candidate.csv"),
    H2AZ_fullpeak=file.path(run_folder,"260818_H2Az_crosswise/fullpeak_spatial/fullpeak_spatial_H2Az_20x20_combined.csv"),
    H2AZ_summit=file.path(run_folder,"260818_H2Az_crosswise/summit_spatial/summit_spatial_H2Az_20x20_combined.csv"))
  expected <- read.csv(source)
  x <- all[paste(all$study,all$geometry,sep="_")==family,]
  x$QuerySet <- x$query
  x$TargetSet <- x$target
  x <- round65(x,c("null_mean","null_sd","z"),3)
  x <- round65(x,"log2OE_perm",4)
  x <- round65(x,"expected_bp",1)
  check(x[names(expected)],expected,paste("historical",family),hits=c("p_perm","padj"),
       signed=c("z","log2OR","log2FE","log2OE_perm"))
  d <- display[paste(display$study,display$geometry,sep="_")==family,]
  exact <- expected$padj
  stars <- ifelse(exact<.001,"***",ifelse(exact<.01,"**",ifelse(exact<.05,"*","")))
  label <- paste0(sprintf("%+.1f",expected$log2OR),stars)
  limit <- max(.001,quantile(abs(expected$log2OR),.98,na.rm=TRUE))
  check(d[c("label","limit","display_value")],data.frame(label,limit,
    display_value=pmin(limit,pmax(-limit,expected$log2OR))),paste(family,"display"))
}

# Independent upper/lower coordinates and all width-specific masses.
for (family in c("S1G_candidate_fullpeak","H2AZ_fullpeak","H2AZ_summit")) {
  supported <- read_o(paste0(family,"_supported.tsv.gz"),placement)
  widths <- readRDS(file.path(placement,paste0(family,"_widths.rds")))
  for (name in unique(supported$query)) {
    tag <- paste(family,name,sep="_")
    expected <- read_o(paste0(tag,"_records.tsv.gz"),file.path(placement_refs,"mass"))
    observed <- supported[supported$query==name,names(expected)]
    check(observed,expected,paste(tag,"coordinates, support and counts"))
    expected <- read_o(paste0(tag,"_mass.tsv.gz"),file.path(placement_refs,"mass"))
    actual <- do.call(rbind,lapply(unique(expected$target),function(ref)
      data.frame(target=ref,widths[[paste(name,ref,sep=".")]])))
    check(actual[names(expected)],expected,paste(tag,"legal mass"))
  }
}
expected <- read_o("pair_expectations.tsv",final)
x <- read_o("pair_expectations.tsv",placement)
check(x[names(expected)],expected,"all analytic placements",key=c("study","geometry","query","target"),
      atol=1e-10,rtol=1e-10,signed=c("archived_z","archived_log2OR"))
expected <- read_o("sampler.tsv",archive)
s <- read_o("sampler.tsv",placement)
check(s,expected,"original sampler and Monte Carlo discrepancies",key=c("run","query","target"),
      atol=1e-10,rtol=1e-10,signed=c("archive_z","archive_log2OR"),hits="archive_padj")
d <- read_o("bp_odds.tsv",placement)
check(d,read_o("bp_odds.tsv",fixed),"clipped base-pair odds",key=c("run","query","target"),
      signed=c("log2OR","z"))
for (name in c("draws.tsv.gz","simulated.tsv")) {
  check(read_o(name,placement),read_o(name,final),paste("archived",name),atol=1e-10,rtol=1e-10)
}
h <- read_o("position_hashes.tsv",placement)
ref <- read_o("position_hashes.tsv",file.path(placement_refs,"ranks_v2"))
check(h[names(ref)],ref,"every sampled position hash")
stopifnot(nrow(all)==900L,nrow(x)==836L,nrow(s)==100L,sum(h$n)==31788544L)
save_checks("placement")
