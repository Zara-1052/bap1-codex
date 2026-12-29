# 29_regions/section_29i07_reference_splits.R
# Does the public developmental trajectory persist after removing the apparently shared P7 input?
# Unit    one primary summit measured under a specified allocation of public IP and input units
# Inputs  29i03–04 public regional matrices and 29i06 sequence composition
# Outputs 29_regions/tables/ independent-series correlations, all sequence checks and age-split contrasts
# From research/R in mariner_env run
# Rscript 29_regions/section_29i07_reference_splits.R

library(data.table)
setDTthreads(1L)
source("29_regions/regional_measurements.R")
source("29_reference/reference_alignment.R")
out <- regional_root
d <- regional_sites("primary",c("center","outer"))
seq <- fread(file.path(out,"sequence_composition.tsv.gz"))
stopifnot(identical(seq$landmark,d$landmark))
public <- region_data(d,public_signals,c("center","outer"))
medians <- reference_vector(d)
scales <- c("corrected","IP","input")
measure <- list(center=d$center_me3_d,outer=d$outer_me3_d,
                focal=d$outer_focal_me3_d,early=d$center_e_me3_d)

# 29i07.1  Keep sets of independent inputs explicit ----
# Each entry gives the baseline and P21 input-unit indices, in
# that order. Index 1 combines IPs 1 and 2, which share their own
# input. Index 2 is replicate 3 and includes the P7 control in 29i02.
choices <- list(
 P7=list(all=list(1:4,1:4),no_shared=list(c(1,3,4),1:4),omit3=list(c(1,3,4),c(1,3,4)),
     "12"=list(1L,1L),"3"=list(2L,2L),"4"=list(3L,3L),"5"=list(4L,4L),"34"=list(2:3,2:3),
     "45"=list(3:4,3:4),"123"=list(1:2,1:2)),
 P12=list(all=list(1:3,1:4),common=list(1:3,1:3),"12"=list(1L,1L),"3"=list(2L,2L),
          "4"=list(3L,3L),"34"=list(2:3,2:3),original_A=list(1L,1:2),original_B=list(2:3,3:4)))
roster <- rbindlist(lapply(names(choices),function(age) {
  rbindlist(lapply(names(choices[[age]]),function(name) {
    ids <- choices[[age]][[name]]
    data.table(baseline=age,selection=name,early=paste(ids[[1L]],collapse=","),P21=paste(ids[[2L]],collapse=","))
  }))
}))
print(roster)
write_precise(roster,file.path(out,"regional_input_groups.tsv"))

# 29i07.2  Check separately for an IP effect or an input effect ----
# Report the median, central 80 percent range and rank association
# with local sequence, laboratory response or early signal. Keep
# chromosome intervals only where the original analysis used them.
effects <- list()
agreement <- list()
markers <- d[,.(landmark,chrom,center)]
for (zone in c("center","outer")) {
  x <- relative_chip(pool_tiles(public,zone),medians)
  gc <- seq[[paste0(zone,"_gc")]]
  cpg <- seq[[paste0(zone,"_cpg")]]
  comparison <- c(list(gc=gc,cpg=cpg),measure)
  markers[,(paste0(zone,c("_gc","_cpg"))):=list(gc,cpg)]
  for (age in names(choices)) {
    sets <- choices[[age]]
    for (scale in scales) {
      pre <- input_units(x,age,scale)
      post <- input_units(x,"P21",scale)
      changes <- list()
      for (scheme in names(sets)) {
        indices <- sets[[scheme]]
        y <- ordered_mean(post[,indices[[2L]],drop=FALSE])-ordered_mean(pre[,indices[[1L]],drop=FALSE])
        stopifnot(all(is.finite(y)))
        changes[[scheme]] <- y
        markers[,(paste(zone,age,scale,scheme,sep="_")):=y]
        desc <- data.table(region=zone,baseline=age,scale=scale,selection=scheme,median=median(y),
                       p10=quantile(y,.10),p90=quantile(y,.90))
        for (tag in names(comparison)) {
          jackknife <- tag %in% c("center","focal") && scheme %in% c("all","no_shared","common")
          test <- rank_interval(comparison[[tag]],y,d$chrom,jackknife)
          effects[[length(effects)+1L]] <- cbind(desc,data.table(marker=tag),test)
        }
      }

      # 29i07.3  Check agreement only when neither age reuses an input ----
      # Preserve the original ordered-pair interval selection here.
      # One reversed key is evaluated separately in 29i08.
      for (pair in combn(names(sets),2L,simplify=FALSE)) {
        a <- pair[1L]
        b <- pair[2L]
        overlap <- length(intersect(sets[[a]][[1L]],sets[[b]][[1L]]))+
                   length(intersect(sets[[a]][[2L]],sets[[b]][[2L]]))
        if (overlap>0L) next
        chosen <- paste(a,b,sep="/") %in% c("12/34","123/45","original_A/original_B")
        test <- rank_interval(changes[[a]],changes[[b]],d$chrom,chosen)
        key <- data.table(region=zone,baseline=age,scale=scale,a,b)
        agreement[[length(agreement)+1L]] <- cbind(key,test)
      }
      suffix <- if (scale=="corrected") "" else paste0("_",scale)
      key <- paste0(zone,"_P21m",age,suffix)
      stopifnot(max(abs(changes$all-d[[key]]))<1e-6)
      if (age=="P12") for (half in c("A","B"))
        stopifnot(max(abs(changes[[paste0("original_",half)]]-d[[paste0(key,"_",half)]]))<1e-6)
    }
  }
}
checks <- rbindlist(effects)
independent <- rbindlist(agreement)
print(checks[region=="outer" & marker=="focal" & scale=="corrected" & selection %in% c("all","no_shared","common")])
print(independent[region=="outer" & a=="45" & b=="123"])
write_precise(checks,file.path(out,"regional_age_checks.tsv"))
write_precise(independent,file.path(out,"regional_age_concordance.tsv"))
write_precise(markers,file.path(out,"regional_age_sites.tsv.gz"),digits=8L)
saveRDS(markers,file.path(out,"regional_age_sites.rds"))
cat("Saved",nrow(checks),"age associations and",nrow(independent),"independent checks in",out,"\n")
