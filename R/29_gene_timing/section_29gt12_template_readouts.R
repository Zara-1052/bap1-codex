# 29_gene_timing/section_29gt12_template_readouts.R
# Do fragment counts support the location contrasts after changing the read definition?
# Unit    one gene, three regions and independent assay libraries under three count rules
# Inputs  29c12 gene fragment counts and 29gt08 projected gene assignments
# Outputs 29_gene_timing/tables/ gene_fragment samples, estimated effects, age contrasts and ub extension
# From research/R in mariner_env run
# Rscript 29_gene_timing/section_29gt12_template_readouts.R

library(data.table)
setDTthreads(1L)
source("29_gene_timing/gene_count_panels.R")
out <- gene_root
dir.create(file.path(out,"extension"),showWarnings=FALSE)
d <- fixed_promoters()$sites
assigned <- fread(file.path(out,"gene_cross_weights.tsv.gz"))[scheme=="projection"]
stopifnot(identical(d$id10,assigned$id10),identical(d$landmark,assigned$landmark))
w <- as.matrix(assigned[,.(high,low)])
boot <- resample_sides(d$chrom)
marks <- c("early","adult","ac","me1","k4","ub")
me3 <- list()

# 29gt12.1  Recount at a common effective width on each assay ----
# Midpoint, collapsed-endpoint and mononucleosome definitions retain
# their own library totals. Preserve H3K4me3's unmatched control for
# the seven-animal sensitivity before taking the nominal three pairs.
for (mark in marks) {
  panel <- gene_counts(mark,d)
  meta <- panel$meta
  samples <- results <- list()
  for (mode in gene_modes) {
    values <- list()
    for (region in gene_regions) {
      counts <- gene_count_rate(panel,mode,region,d)
      comparison <- between_contrast(counts,w,boot,"ratio")
      values[[region]] <- comparison
      samples[[paste(mode,region)]] <- cbind(mode=mode,area=region,
              meta[,.(key,label,condition,rep,age,sex,collection_date=as.character(collection))],
              high=comparison$upper,low=comparison$lower,contrast=comparison$point)
    }
    for (region in c("tss","interior"))
      values[[paste0("local_minus_",region)]] <- list(
           point=values$local$point-values[[region]]$point,
           sampled=values$local$sampled-values[[region]]$sampled)

    # 29gt12.2  Test the unequal H3K4me3 panel separately ----
    # Pair by nominal collection after dropping control 1 only.
    # The full panel fits three mutants against four controls.
    for (area in names(values)) {
      v <- values[[area]]$point
      draws <- values[[area]]$sampled
      if (mark=="k4") {
        stopifnot(identical(meta$age,c("P68","P50","P60","P60","P50","P60","P60")))
        limits <- independent_limits(list(v[1:4],v[5:7]),c(-1,1))
        genome <- rowMeans(draws[,5:7])-rowMeans(draws[,1:4])
        interval <- as.numeric(quantile(genome,c(.025,.975),type=7))
        results[[paste(mode,area,"seven")]] <- data.table(mode=mode,area=area,pop="seven",
           estimate=mean(v[5:7])-mean(v[1:4]),unpaired_low=limits[1L],unpaired_high=limits[2L],
           chr_low=interval[1L],chr_high=interval[2L])
        v <- v[-1L]
        draws <- draws[,-1L]
      }
      results[[paste(mode,area)]] <- cbind(mode=mode,area=area,pop="nominal",library_effect(v,draws))
      if (mark %in% c("early","adult")) me3[[paste(mode,area)]][[mark]] <- v
    }
  }
  profile <- rbindlist(samples)
  effects <- rbindlist(results,fill=TRUE)
  destination <- if (mark=="ub") file.path(out,"extension") else out
  prefix <- file.path(destination,paste0("gene_fragment_",mark))
  print(effects[mode=="map30",.(area,pop,estimate,unpaired_low,unpaired_high,chr_low,chr_high)])
  write_precise(profile,paste0(prefix,"_samples.tsv"))
  write_precise(effects,paste0(prefix,"_effects.tsv"))
  cat("Saved",mark,"library contrasts at",prefix,"\n")
}

# 29gt12.3  Compare H3K27me3 across ages with the same gene weights ----
age_results <- rbindlist(lapply(names(me3),function(key) {
  panel <- me3[[key]]
  labels <- strsplit(key," ",fixed=TRUE)[[1L]]
  cbind(mode=labels[1L],area=labels[2L],age_effect(panel$early,panel$adult))
}))
print(age_results[mode=="map30",.(area,early,adult,interaction,low,high)])
write_precise(age_results,file.path(out,"gene_fragment_age.tsv"))
cat("Saved",nrow(age_results),"age contrasts in",out,"\n")
