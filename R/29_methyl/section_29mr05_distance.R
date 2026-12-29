# 29_methyl/section_29mr05_distance.R
# Is the response stronger at the active site than in its flanks?
# Unit    a central summit with complete left and right measurements through 50 kb
# Inputs  29s01 shared sites, 29s map30 and 29s11 RNA, 29l2 pooled weights and 29l5 center rates
# Outputs 29_methyl/tables/ spatial contrasts, retained masses, spatial library means and missing flank sites
# From research/R in mariner_env run
# Rscript 29_methyl/section_29mr05_distance.R

library(data.table)
setDTthreads(1L)
source("29_methyl/outcomes.R")
out <- methyl_root
sides <- "29_sides/tables"
d <- four_panel("main")$d
centers <- available_profiles(d,"main")
sites <- fread(file.path(sides,"side_measures.tsv.gz"),select=c("landmark","chrom","center"))
histone <- readRDS(file.path(sides,"map30.rds"))
rna <- readRDS(file.path(sides,"paired_flank_rna.rds"))$flanks
width <- c(inner=2000,near=8000,outer=40000)

# 29mr05.1  Limit the comparison to summits with all six neighbors ----
# The earlier program expected only three outputs from its signal
# reader. The fourth is the offset applied after rescaling.
i <- match(sites$landmark,d$landmark)
stopifnot(!anyNA(i),!anyDuplicated(i),nrow(sites)==4437L,
    identical(d$chrom[i],sites$chrom),all(d$center[i]==sites$center),
    identical(histone$landmark,sites$landmark),histone$pseudo==.25)
omitted <- d[!sites,on="landmark",.(landmark,chrom,center)]
print(head(omitted))
write_precise(omitted,file.path(out,"missing_flanks.tsv"))
local <- centers[c("map30_early_ratio","map30_adult_ratio","rna_exact_ratio")]
names(local) <- c("early","adult","rna_exact")
stopifnot(identical(histone$ids,c(local$early$meta$key,local$adult$meta$key)))

# 29mr05.2  Express both flanks at equal 4,001 bp exposure ----
# Average CPM across the two sides of each site using their
# physical lengths. Adding the offset before this step changes
# its influence as interval width increases.
signal <- lapply(local,function(x)list(local=x$values[i,,drop=FALSE]))
for (region in names(width)) {
  m <- histone$values[[region]]
  t <- rna[[region]]
  ratio <- 4001/width[[region]]
  stopifnot(identical(rownames(t$left),sites$landmark),identical(rownames(t$right),sites$landmark))
  both <- (m$left+m$right)*.5*ratio
  signal$early[[region]] <- both[,1:8]
  signal$adult[[region]] <- both[,9:16]
  held <- local$rna_exact$meta$key
  signal$rna_exact[[region]] <- (t$left[,held]+t$right[,held])*.5*ratio
}
print(vapply(signal$adult,function(y)y[1L,1L],0))
draws <- chromosome_draws(sites$chrom)

# 29mr05.3  Compare regions in the same libraries and chromosome resamples ----
for (population in c("main","direct")) {
  prefix <- paste0("methyl_disjoint_",population,"_")
  mass <- fread(file.path(group_root,paste0(prefix,"weights.tsv.gz")),dec=".")[split== -1L]
  selected <- arm_weights(mass,d$landmark)[i,]
  retained <- colSums(selected)
  print(retained)
  w <- sweep(selected,2L,retained,"/")
  effects <- samples <- list()
  for (metric in c("ratio","meanlog")) for (assay in names(signal)) {
    library <- local[[assay]]$meta
    estimates <- list()
    for (region in names(signal[[assay]])) {
      y <- signal[[assay]][[region]]
      if (metric=="meanlog") y <- log2(y+histone$pseudo)
      obs <- arm_levels(y,w,sites$chrom,draws,metric)
      estimates[[region]] <- obs
      for (j in 1:4) {
        v <- library[,.(sample=key,collection,condition)]
        samples[[length(samples)+1L]] <- cbind(v,log_signal=obs$level[j,],arm=four_arms[j],
              retained=retained[j],mode=metric,outcome=assay,area=region)
      }
    }
    for (region in names(width))
      estimates[[paste0("local_minus_",region)]] <- level_difference(estimates$local,estimates[[region]])
    for (area in names(estimates)) for (label in primary_comparisons) {
      v <- arm_contrast(estimates[[area]],four_comparisons[label,])
      fit <- reference_fit(v$value,library,v$boot)
      effects[[length(effects)+1L]] <- cbind(mode=metric,outcome=assay,area=area,contrast=label,fit$row)
    }
  }
  result <- rbindlist(effects)
  print(result[mode=="meanlog" & area=="local_minus_outer" & contrast %in% primary_comparisons[3:4],
                  .(outcome,contrast,estimate,low,high)])
  write_precise(result,file.path(out,paste0(prefix,"spatial.tsv")))
  write_precise(rbindlist(samples),file.path(out,paste0(prefix,"spatial_samples.tsv.gz")))
}
cat("Saved",nrow(sites),"complete and",nrow(omitted),"excluded summit assignments in",out,"\n")
