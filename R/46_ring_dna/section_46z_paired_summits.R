# 46_ring_dna/section_46z_paired_summits.R
# When the two summits differ, which center carries the larger DNA change?
# Unit: a reciprocal RING1B and H2AK119ub pair with two 401 bp measurements.
# Inputs: 46h lab DNA, 46k properties, 01a pool definitions.
# Outputs: 46_ring_dna/tables/reciprocal_peaks.tsv.gz, paired_members.rds,
# paired_{effects,profiles,signs}.tsv.gz. Working directory: research/R
# Rscript 46_ring_dna/section_46z_paired_summits.R

suppressPackageStartupMessages(library(dplyr))
source("46_ring_dna/pool_effects.R")
source("shared/age_effects.R")
source("shared/precision.R")
tables <- "46_ring_dna/tables"
x <- readRDS(file.path(tables,"properties.rds"))
dna <- readRDS(file.path(tables,"joint.rds"))
pools <- dna_pools()
metrics <- c("core_adult_ring_c","core_adult_ub_c","core_adult_ac_c","core_adult_me3_c","core_adult_atac_c",
  "core_adult_ring_d","core_adult_ub_d","core_adult_ac_d","core_adult_me3_d","core_adult_atac_d",
  "core_adult_k36me2_d","core_adult_z_d","q30_core_primary_d","unique_core_primary_d",
  "q30_core_earlier_batch_d","unique_core_earlier_batch_d","core_P12_ac_c","core_P12_ub_c","core_P12_me3_c",
  "visible_200","logN","core_adult_gst_d")
data.table::setDTthreads(1L)
stopifnot(all(x$center==dna$center))
x$index <- seq_len(nrow(x))-1L
x$logN <- log1p(x$N_core)

# 1. A pair is reciprocal only if each mark's summit is inside the
# other mark's full peak. Verify uniqueness using both source rows.
key <- c("ub_source_row","ring_source_row","chrom")
fields <- c(key,"index","center","direction","ctrl_ac","ctrl_me3","N_core","young_ac")
u <- x[x$panel=="ub" & x$ring_direction!="none",fields]
r <- x[x$panel=="ring" & x$ub_direction!="none",fields]
pairs <- inner_join(u,r,by=key,relationship="one-to-one",suffix=c("_u","_r"))
q <- pairs$index_u+1L
p <- pairs$index_r+1L
stopifnot(!anyDuplicated(q),!anyDuplicated(p),all(pairs$center_r==x$ring_center[q]),
  all(pairs$center_u==x$ub_center[p]),all(pairs$direction_r==x$ring_direction[q]),
  all(pairs$direction_u==x$ub_direction[p]))
pairs <- pairs %>% mutate(distance=abs(center_r-center_u),nonoverlap=distance>=401,
          support=N_core_r>=3 & N_core_u>=3)
pairs$raw_both <- x$q30_near_primary_strict[p]==1 & x$unique_near_primary_strict[p]==1 &
                  x$q30_near_earlier_batch_d[p]>0 & x$unique_near_earlier_batch_d[p]>0
for (field in metrics) pairs[[paste0(field,"_gap")]] <- x[[field]][p]-x[[field]][q]
print(count(pairs,direction_u,direction_r,nonoverlap))

# 2. Always subtract the H2AK119ub-centered measurement from the
# RING1B-centered measurement in the same library before testing a change.
v <- dna$lab[p,"core", ]
u <- dna$lab[q,"core", ]
maps <- list(R=v,U=u,gap=v-u)
for (name in names(maps)) for (mark in dna_marks) {
  signal <- maps[[name]][,paste0(pools$sample_id,"_",mark)]
  base <- paste0(name,"_",mark,"_")
  for (j in 1:4) pairs[[paste0(base,dna_groups[j])]] <- rowMeans(signal[,(j-1L)*4L+1:4])
  for (age in c("P12","adult")) {
    groups <- if (age=="P12") 1:2 else 3:4
    pairs[[paste0(base,age)]] <- pairs[[paste0(base,dna_groups[groups[2]])]]-
                                 pairs[[paste0(base,dna_groups[groups[1]])]]
    for (half in 1:2) {
      i <- c(half,half+2L)+if (age=="adult") 8L else 0L
      pairs[[paste0(base,age,"_B",half)]] <- rowMeans(signal[,i+4]-signal[,i])
    }
  }
}
write_precise(pairs,file.path(tables,"reciprocal_peaks.tsv.gz"))
print(head(pairs %>% filter(nonoverlap,direction_u=="gain",direction_r=="gain") %>%
      select(chrom,center_u,center_r,distance,R_total_adult,U_total_adult,gap_total_adult)))

# 3. The main 401 bp comparison requires disjoint windows. Separate
# distance classes deliberately include closer summits as a sensitivity.
filters <- with(pairs,list(any=!is.na(chrom),no_ctrl_ac=!ctrl_ac_u,ctrl_ac=ctrl_ac_u,
   either_active=ctrl_ac_u | ctrl_ac_r,neither_active=!ctrl_ac_u & !ctrl_ac_r,
   no_6_8_9=!chrom %in% c("chr6","chr8","chr9"),consistent=ctrl_ac_u==ctrl_ac_r,
   raw_gain=raw_both,dense=support,proximal=distance<1000L))
ranges <- data.frame(min=c(1,101,201,401,601,1001),max=c(100,200,400,600,1000,200000))
groups <- list()
for (ring in c("gain","other","loss")) {
  select <- pairs$direction_r==ring
  common <- select & pairs$direction_u=="gain"
  for (name in names(filters)) {
    if (name=="raw_gain" && ring!="gain") next
    i <- which(pairs$nonoverlap & common & filters[[name]])
    if (length(i)>=10L) groups[[paste(ring,name)]] <- i
  }
  for (j in 1:6) {
    i <- which(common & between(pairs$distance,ranges$min[j],ranges$max[j]))
    if (length(i)>=10L) groups[[paste(ring,paste0("distance",j-1L))]] <- i
  }
  for (direction in c("loss","other")) {
    i <- which(select & pairs$nonoverlap & pairs$direction_u==direction)
    if (length(i)>=10L) groups[[paste(ring,paste0("U_",direction))]] <- i
  }
}
saveRDS(groups,file.path(tables,"paired_members.rds"))

# 4. For each population record local marker gaps, sign concordance
# within both adult batches and means with each chromosome removed.
profiles <- signs <- estimates <- headers <- list()
for (key in names(groups)) {
  i <- groups[[key]]
  y <- pairs[i, ]
  parts <- strsplit(key," ",fixed=TRUE)[[1]]
  tag <- data.frame(ring=parts[1],label=parts[2],n=nrow(y),chromosomes=n_distinct(y$chrom),
                    median_distance=median(y$distance))
  headers[[key]] <- tag
  estimates[[key]] <- lapply(maps,function(v) omit_chromosome(y$chrom,v[i,,drop=FALSE]))
  z <- as.matrix(y[paste0(metrics,"_gap")])
  colnames(z) <- metrics
  interval <- genomic_interval(omit_chromosome(y$chrom,z))
  profiles[[key]] <- data.frame(tag,mark=metrics,mean=colMeans(z),median=apply(z,2,median),
                  pos=colSums(z>0),neg=colSums(z<0),lo=interval$lo,hi=interval$hi,row.names=NULL)
  for (mark in dna_marks) {
    field <- paste0("gap_",mark,"_adult")
    change <- y[[field]]
    first <- y[[paste0(field,"_B1")]]
    last <- y[[paste0(field,"_B2")]]
    signs[[length(signs)+1L]] <- data.frame(tag,mark,median=median(change),below=sum(change< -1e-5),
       above=sum(change>1e-5),below_both=sum(first< -1e-5 & last< -1e-5),
       above_both=sum(first>1e-5 & last>1e-5))
  }
}
for (key in grep("^gain ",names(groups),value=TRUE)) {
  ref <- sub("^gain ","other ",key)
  if (is.null(groups[[ref]])) next
  label <- sub("^gain ","contrast ",key)
  estimates[[label]] <- Map("-",estimates[[key]],estimates[[ref]])
  headers[[label]] <- transform(headers[[key]],ring="gain_minus_other",n_ref=length(groups[[ref]]))
}

# 5. The biological fit uses all sixteen DNA pool means. The separate
# genomic intervals use the same paired subtraction in every omission.
results <- list()
for (key in names(estimates)) for (name in names(maps)) {
  means <- estimates[[key]][[name]]
  measurements <- pool_matrix(means[1, ],pools)
  fit <- age_comparisons(t(measurements),pools)
  changes <- vapply(dna_marks,function(mark) {
    s <- means[,paste0(pools$sample_id,"_",mark)]
    rowMeans(s[,13:16])-rowMeans(s[,9:12])
  },numeric(20))
  omit <- changes[-1, ]
  width <- qt(.975,18)*sqrt(18/19*colSums(sweep(omit,2,colMeans(omit))^2))
  results[[length(results)+1L]] <- data.frame(headers[[key]],center=name,mark=dna_marks,
      adult_chr_lo=fit$adult-width,adult_chr_hi=fit$adult+width,fit,measurements,
      row.names=NULL,check.names=FALSE)
}
effects <- bind_rows(results)
print(filter(effects,mark=="total",label=="any",center=="gap") %>%
       dplyr::select(ring,n,adult,adult_lo,adult_hi,adult_chr_lo,adult_chr_hi))
write_precise(effects,file.path(tables,"paired_effects.tsv.gz"))
write_precise(bind_rows(profiles),file.path(tables,"paired_profiles.tsv.gz"))
write_precise(bind_rows(signs),file.path(tables,"paired_signs.tsv.gz"))
cat(nrow(pairs),"reciprocal pairs saved in",tables,"\n")
