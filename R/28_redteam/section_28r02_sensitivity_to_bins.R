# 28_redteam/section_28r02_sensitivity_to_bins.R
# Do the same peaks determine the upper tail in mutants and controls?
# Unit    a plotted adult H2AK119ub library on one specified set of 50 bp bins
# Inputs  28r01 empirical distributions, 24e1 library identifiers
# Outputs 28_redteam/tables/claim1_*quantiles.tsv, claim1_top1pct_composition.tsv and support sizes
# From research/R in mariner_env run
# Rscript 28_redteam/section_28r02_sensitivity_to_bins.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("28_redteam/gain_window.R")
out <- gain_results
libraries <- fread("24_scale/tables/trace/version_hashes.tsv",colClasses=list(character="date"))[,.(lib,genotype,date)]
chromosomes <- c(paste0("chr",1:19),"chrX")
histogram <- rbindlist(lapply(chromosomes,function(chr) {
  readRDS(file.path(out,"bins",paste0(chr,".rds")))$distribution
}))[,.(bins=sum(bins)),by=.(lib,height,lab,masked,up)]
probs <- c(.5,.75,.9,.95,.98,.99,.995,.999)

# 28r02.1  Type 7 percentiles, using every interval with its multiplicity ----
# Adjacent ranks often have the same height. The rank for q lies
# 1 + q*(number of bins - 1) observations along the sorted vector.
percentile <- function(h,q) {
  heights <- h[,.(bins=sum(bins)),by=height][order(height)]
  rank <- 1+q*(sum(heights$bins)-1)
  at <- function(r) heights$height[findInterval(r-1,cumsum(heights$bins))+1L]
  at(floor(rank))+(rank-floor(rank))*(at(ceiling(rank))-at(floor(rank)))
}
control1 <- histogram[lib=="Ctrl1" & !masked]
cat("Ctrl1 lab p99",percentile(control1,.99),"among",sum(control1$bins),"bins\n")

# 28r02.2  Keep the lab and readable sets distinct ----
# Restricting by a control class leaves the genotype contrast unobserved
# during selection. Excluding a gain, in contrast, uses these same mutant
# tracks. The latter is a sensitivity check on the size of the effect.
lab_sets <- function(h) {
  gate <- !h$masked
  auto <- gate & h$lab!=8L
  list(lab_set_p99=gate,
       lab_set_autosomes_excl_ctrl_active_flank_p99=auto & !h$lab %in% c(2L,4L),
       lab_set_autosomes_excl_ctrl_active_flank_ubother_p99=auto & !h$lab %in% 2:4,
       lab_set_ctrl_me3_only_p99=gate & h$lab==6L,
       lab_set_ctrl_ub_other_p99=gate & h$lab==3L,
       lab_set_ctrl_active_p99=gate & h$lab==4L)
}
readable_sets <- function(h) {
  # Here 'h' contains only unambiguously labelled autosomal bins.
  list(all=rep(TRUE,nrow(h)),outside_up=!h$up,quiet=h$lab<=1L,
       me3_only=h$lab==6L,active=h$lab==4L,ub_other=h$lab==3L,
       flank=h$lab==2L,outside_up_and_active=!h$up & !h$lab %in% c(2L,4L))
}

# 28r02.3  Use one common denominator and include every p99 tie ----
gate_rows <- readable_rows <- top_rows <- n_bins <- list()
for (sample in libraries$lib) {
  h <- histogram[lib==sample]
  a <- h[lab<7L]
  total <- sum(a$height*a$bins)
  gate <- lab_sets(h)
  readable <- readable_sets(a)
  gate_values <- lapply(gate,function(use) percentile(h[use],.99))
  gate_rows[[sample]] <- c(list(T_readable_auto=total),gate_values)
  values <- lapply(readable,function(use) percentile(a[use],probs))
  names_q <- unlist(lapply(names(readable),function(k) paste0(k,"_q",probs)))
  readable_rows[[sample]] <- c(list(T=total),as.list(setNames(unlist(values),names_q)))
  threshold <- values$all[probs==.99]
  top <- a[height>=threshold]
  class_fraction <- vapply(0:6,function(k) sum(top$bins[top$lab==k])/sum(top$bins),0)
  top_rows[[sample]] <- c(list(thr=threshold,up_frac=sum(top$bins[top$up])/sum(top$bins)),
                          as.list(setNames(class_fraction,paste0("class",0:6))))
  n_bins[[sample]] <- c(lapply(gate,function(use) sum(h$bins[use])),
                         lapply(readable,function(use) sum(a$bins[use])),
                         list(top=sum(top$bins),tied=sum(top$bins[top$height==threshold])))
}
gate_table <- cbind(libraries,rbindlist(gate_rows))
readable_table <- cbind(libraries,rbindlist(readable_rows))
composition <- cbind(libraries[,.(lib)],rbindlist(top_rows))
support <- cbind(libraries[,.(lib)],rbindlist(n_bins))
stopifnot(all(abs(rowSums(composition[,4:10])-1)<1e-12))
print(gate_table[,.(lib,T_readable_auto,lab_set_p99)])
print(composition)
write_precise(gate_table,file.path(out,"claim1_gate_quantiles.tsv"))
write_precise(readable_table,file.path(out,"claim1_track_quantiles.tsv"))
write_precise(composition,file.path(out,"claim1_top1pct_composition.tsv"))
fwrite(support,file.path(out,"percentile_support.tsv"),sep="\t")
cat("Saved lab and readable percentiles in",out,"\n")
