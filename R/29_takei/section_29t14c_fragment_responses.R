# 29_takei/section_29t14c_fragment_responses.R
# Does normal regional H3K27me2 predict a larger relative H3K27me3 response?
# Unit    A high-versus-low spatial contrast per P12 or adult library.
# Inputs  29t14a H3K27me3 fragment measurements, 29t14b selected summits and weights.
# Outputs 29_takei/tables/transfer/ takei_sites_{median,fraction} effects
#         and per-library measurements with two counting policies.
# From research/R in mariner_env run
# Rscript 29_takei/section_29t14c_fragment_responses.R

library(data.table)
setDTthreads(1L)
source("29_takei/site_responses.R")
out <- transfer
weight_keys <- c("profile","population","predictor","rule")

# 29t14c.1  Trace one high-versus-low comparison to its libraries ----
# Begin with one summit per bin. Positive values mean a larger relative
# increase in the high-imaging group. Each genotype contrast averages
# the four pair differences from its own age.
weights <- fread(file.path(out,"takei_sites_median_weights.tsv.gz"))
chosen <- weights[population=="single" & predictor=="Granule_H3K27me2" & rule=="unweighted"]
counts <- site_counts(chosen)
w <- as.matrix(chosen[,.(first,second)])
means <- crossprod(w,counts)
library_ratios <- log2(means[1L,]/means[2L,])
print(data.frame(library=colnames(counts),upper=means[1L,],lower=means[2L,],log_ratio=library_ratios))
first <- site_response(counts,w,chosen$chrom)
print(first$effects)

# 29t14c.2  Preserve every successful fit and both count definitions ----
# An unmatched spatial model in 29t14b has no weights and no result
# here. Chromosome intervals resample the same locations at both ages.
# Compare the MAPQ30 cohort with one pair per distinct set of endpoints.
for (mode in c("median","fraction")) {
  prefix <- file.path(out,paste0("takei_sites_",mode,"_"))
  weights <- fread(paste0(prefix,"weights.tsv.gz"))
  support <- fread(paste0(prefix,"support.tsv"))
  effects <- samples <- list()
  for (j in seq_len(nrow(support))) {
    key <- support[j,..weight_keys]
    chosen <- weights[key,on=weight_keys]
    stopifnot(nrow(chosen)==support$selected[j],!anyDuplicated(chosen$landmark))
    w <- as.matrix(chosen[,.(first,second)])
    draws <- resample_sides(chosen$chrom)
    for (policy in c("map30","unique")) {
      counts <- site_counts(chosen,policy)
      result <- site_response(counts,w,chosen$chrom,boot=draws)
      stamp <- cbind(key,mode=policy)
      effects[[length(effects)+1L]] <- cbind(stamp,result$effects)
      y <- result$samples[,.(high,low,observed=summary)]
      y[,key:=result$samples$sample]
      samples[[length(samples)+1L]] <- cbind(stamp,y)
    }
  }
  summary <- rbindlist(effects)
  print(summary[population=="single" & predictor=="Granule_H3K27me2" & mode=="map30",
          .(profile,rule,adult,adult_low,adult_high,adult_chr_low,adult_chr_high,interaction)])
  write_precise(summary,paste0(prefix,"effects.tsv"))
  write_precise(rbindlist(samples),paste0(prefix,"samples.tsv.gz"))
  cat("Saved",nrow(summary),"contrasts for",mode,"in",out,"\n")
}
