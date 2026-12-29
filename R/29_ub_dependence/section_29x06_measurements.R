# 29_ub_dependence/section_29x06_measurements.R
# What does a change in H3K27me3 mean on each of the available scales?
# Unit    a 4,001 or 1,001 bp window in four preparations per genotype at P12 and adult
# Inputs  29x01–02 site and fragment panels, 29c11 midpoint counts, 29r12 independent reference median and 03b tracks
# Outputs 29_ub_dependence/tables/ numerical outcome matrices in assay-specific readouts.rds
# From research/R in mariner_env run
# Rscript 29_ub_dependence/section_29x06_measurements.R

library(data.table)
setDTthreads(1L)
source("29_ub_dependence/h3k27me3_contrasts.R")
out <- exposure_root
tracks <- c(age_tracks("P12"),age_tracks("adult"))
precision <- "29_raw/tables/precision"
rosters <- list(ub=c("primary","external","amount"),ac=c("acetyl","flat"),atac="access")
labels_by_age <- c("early","adult")

# 29x06.1  Take a union of required positions, retaining the original row key ----
# The acetylation and ub analyses need not include the same
# genomic positions or the same eligibility criteria.
for (assay in names(rosters)) {
  queries <- lapply(rosters[[assay]],function(label)exposure_panel(label)$d[,.(landmark,chrom,center,row,me3_d)])
  sites <- unique(rbindlist(queries))
  stopifnot(!anyDuplicated(sites$landmark))
  x <- profile(sites,assay,"local",tracks)
  log_height <- historical_log(1+x)
  stopifnot(max(abs(group_change(log_height[,9:16])-sites$me3_d))<1e-6)
  panel <- list(plot=list(ids=tracks,values=list(ratio=x,meanlog=log_height)))
  metadata <- list()

  # 29x06.2  Resolve the count policy before converting to CPM ----
  # The acetylation analysis measures only the 18,384 eligible
  # summits, while plotted tracks also cover the other cohort.
  if (assay!="atac") {
    policies <- if (assay=="ub") c("map30","unique") else c("map30","unique","mono","all","map30_near")
    target <- if (assay=="ub") sites$landmark else exposure_panel("flat")$d$landmark
    sources <- list()
    for (age in labels_by_age) {
      if (assay=="ub") {
        y <- fragment_panel(age,sites)
        sources[[age]] <- list(metadata=y$depth,counts=y$counts)
      } else {
        u <- fread(file.path(out,paste0("flat_",age,"_sources.tsv")))
        z <- fread(file.path(out,paste0("flat_",age,"_counts.tsv.gz")))
        counts <- list()
        for (mode_name in policies) {
          rule <- sub("_near","",mode_name)
          window <- if (mode_name=="map30_near") "near" else "local"
          current <- z[scope==window & mode==rule][match(target,landmark)]
          stopifnot(identical(current$landmark,target))
          counts[[paste(rule,window,sep="_")]] <- as.matrix(current[,u$key,with=FALSE])
        }
        sources[[age]] <- list(metadata=u,counts=counts)
      }
      metadata[[age]] <- fread(file.path(precision,paste0("raw_",age,"_normalization.tsv")),dec=".")
    }

    # 29x06.3  Divide the raw count by a reference-peak median where available ----
    # The mean-log comparison instead adds 0.25 CPM at each
    # site. Ratios are evaluated later using unlogged CPM.
    for (mode_name in policies) {
      rule <- sub("_near","",mode_name)
      width <- if (mode_name=="map30_near") "near" else "local"
      ids <- depth <- numeric()
      reference <- NULL
      counts <- list()
      for (age in labels_by_age) {
        s <- sources[[age]]$metadata
        stopifnot(all(s$rep==rep(1:4,2L)),identical(s$condition,rep(c("ctrl","mut"),each=4L)))
        ids <- c(ids,s$key)
        depth <- c(depth,s[[rule]])
        counts[[age]] <- sources[[age]]$counts[[paste(rule,width,sep="_")]]
        if (mode_name %in% c("map30","unique")) {
          norm <- metadata[[age]][mode==rule][match(s$key,key)]
          stopifnot(all(norm$depth==s[[rule]]))
          reference <- c(reference,norm$median_ref)
        }
      }
      stopifnot(length(ids)==16L,!anyDuplicated(ids))
      values <- rates(do.call(cbind,counts),depth,reference)
      panel[[mode_name]] <- list(ids=ids,values=values,landmark=target)
    }
  }
  panel$plot$landmark <- sites$landmark
  print(data.table(assay,method=names(panel),positions=vapply(panel,function(p)length(p$landmark),1L)))
  saveRDS(panel,file.path(out,paste0(assay,"_readouts.rds")))
}
cat("Saved per-library readouts in",out,"\n")
