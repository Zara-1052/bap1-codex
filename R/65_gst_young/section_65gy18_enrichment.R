# 65_gst_young/section_65gy18_enrichment.R
# How large could the P13 genotype difference be after subtracting nonspecific signal?
# Unit    An adult-defined peak set measured in one GST library.
# Inputs  65gy13 insert shares, 65gy15 aligned-end shares, 65gy17 masked reference
#         and 65gy17b union counts, 65ga04 fragment lengths.
# Outputs 65_gst_young/tables/ enrichment.tsv, background_bound.tsv, bound_check.tsv,
#         enrichment_means.tsv, density_by_library.tsv, unique_background.tsv,
#         and background_consequences.tsv.
# From research/R in mariner_env run
# Rscript 65_gst_young/section_65gy18_enrichment.R

suppressPackageStartupMessages({library(dplyr);library(GenomicRanges)})
source("shared/dyad_counts.R")
source("65_gst_runs/input_tables.R")
source("65_gst_runs/fragment_sets.R")
source("65_gst_young/library_contrasts.R")
young <- function(name) read_gst(name,young_tables)
lengths <- read_gst("fragment_lengths.tsv")
genome <- young("mask_totals.tsv")
aut_bp <- genome$bp[genome$collection=="autosomes"]
aut_nonN <- genome$nonN[genome$collection=="autosomes"]
d <- read_gst("library_size.tsv")
peaks <- young("adult_peak_sets.rds")
x <- gst_counts("adult","q15")
stopifnot(identical(colnames(x),d$track),identical(peaks$rid,gst_region("adult")$rid))

# 1. Is there strong signal at this age even without a genotype
# difference? Divide mean fragment density inside the adult peaks
# by density across all autosomal bases, including Ns.
sites <- c("lab_up","lab_down","lab_ns")
enrichment <- list()
for (label in sites) {
  use <- peaks[[label]]
  width <- sum(peaks$b[use]-peaks$a[use])
  total <- colSums(x[use,])
  e <- (total/width)/(d$frag_q15/aut_bp)
  enrichment[[label]] <- data.frame(site_set=label,n_sites=sum(use),bp=width,track=d$track,
                         grp=d$group,genotype=d$genotype,enrichment=e)
}
observed <- bind_rows(enrichment)
means <- observed %>% group_by(site_set,grp,genotype) %>%
         summarise(mean=mean(enrichment),min=min(enrichment),max=max(enrichment),count=n(),.groups="drop")
print(means %>% filter(genotype=="ctrl"))
write_precise(observed,file.path(young_tables,"enrichment.tsv"))
write_precise(means,file.path(young_tables,"enrichment_means.tsv"))

# 2. Assume the same background density for mutant and control.
# If the control has E times that density and the observed log2
# change is r, the excess over background changes from E-1 to
# E * 2^r - 1. A nonpositive excess gives no log-ratio estimate.
specific <- function(E,r) {
  numerator <- E*2^r-1
  if (numerator<=0) return(-Inf)
  if (E<=1) return(NA_real_)
  log2(numerator/(E-1))
}
results <- young("effects_aggregate.tsv")
bounds <- list()
for (label in sites[1:2]) for (run in runs) {
  E <- means$mean[means$site_set==label & means$grp==run & means$genotype=="ctrl"]
  s <- results[results$site_set==label & results$scale=="lib" & results$run==run,]
  stopifnot(length(E)==1,nrow(s)==1)
  effects <- c(point=s$effect,rep_lo=s$rep_lo,rep_hi=s$rep_hi)
  for (name in names(effects)[!is.na(effects)]) {
    r <- effects[name]
    bounds[[paste(label,run,name)]] <- data.frame(site_set=label,run,ctrl_enrichment=E,
       which=name,observed_log2=r,specific_log2=specific(E,r),row.names=NULL)
  }
}
first <- bind_rows(bounds)
print(first %>% filter(site_set=="lab_up"))
write_precise(first,file.path(young_tables,"background_bound.tsv"))

# 3. The independent check used aligned ends. Exclude Ns, then
# assign background only outside adult peaks. Adding fragment length
# approximates the larger start range that can touch a peak.
fc <- young("fc_libraries.tsv")
fc$group <- fc$grp
measure <- young("fc_shares.rds")
size <- young("adult_visible_bases.tsv.gz")
assignments <- young("union_fragments.tsv")
stopifnot(identical(assignments$lib,fc$lib),identical(size$lab_up,measure$sets$lab_up))
fl <- lengths$mean_frag[match(fc$bam,lengths$bam)]
n <- sum(size$lab_up)
total_bp <- sum(size$width[size$lab_up])
known_bp <- sum(size$visible[size$lab_up])
all_known <- sum(size$visible)
extra <- n*(fl-1)*known_bp/total_bp
density <- data.frame(lib=fc$lib,total=fc$tot_aut/aut_bp,nonN=fc$tot_aut/aut_nonN,
    out=(fc$tot_aut-assignments$all_assignments)/(aut_nonN-all_known),extra)
stopifnot(!anyNA(density))

# Count bases once when two regions overlap. The original sum of
# assignments overcounts templates that appear in multiple regions.
# Preserve the original calculation and test the corrected denominator
# separately before also changing the target to distinct fragments.
union_size <- function(use) {
  gr <- reduce(GRanges(size$chrom[use],IRanges(size$a[use]+1L,size$b[use])))
  bases <- sum(width(gr))
  visible <- vapply(autosomes,function(chr) {
    a <- gr[as.character(seqnames(gr))==chr]
    sum(visibility_counts(read_visibility(chr),start(a)-1L,end(a)))
  },0)
  c(width=bases,known=sum(visible))
}
all_unique <- union_size(rep(TRUE,nrow(size)))
up_unique <- union_size(size$lab_up)
density$out_corrected <- (fc$tot_aut-assignments$all_templates)/(aut_nonN-all_unique["known"])
density$extra_unique <- n*(fl-1)*up_unique["known"]/up_unique["width"]
print(all_unique)
print(up_unique)
write_precise(density,file.path(young_tables,"density_by_library.tsv"))

# 4. Each P13 upper bound is relative to an adult point estimate.
# A ratio of those two quantities is not a confidence interval for
# the ratio. Keep its components and each scale visible.
upper_bounds <- function(label,counts,bp,background) {
  E <- (counts/bp)/background
  share <- log2(counts/fc$tot_aut)
  rows <- list()
  for (run in c("a250917","a260404","a250724","P13","P12")) {
    i <- group_positions(fc,run)
    control <- mean(E[i$ctrl])
    fit <- welch_contrast(share,fc,setNames(1,run))
    effects <- c(point=fit$estimate,upper95=fit$hi)
    for (name in names(effects)[!is.na(effects)]) {
      r <- effects[name]
      rows[[paste(run,name)]] <- data.frame(background=label,run,ctrl_enrichment=control,which=name,
            observed_log2=r,specific_log2=specific(control,r),row.names=NULL)
    }
  }
  for (run in c("a250917","a260404","a250724")) {
    ratio <- rows[["P13 upper95"]]$specific_log2/rows[[paste(run,"point")]]$specific_log2
    rows[[run]] <- data.frame(background=label,run=paste("ratio P13 upper95 /",run,"point"),
                        which="ratio",specific_log2=ratio)
  }
  bind_rows(rows)
}
gain <- assignments$gain_assignments
initial <- bind_rows(
  upper_bounds("total",gain,total_bp,density$total),
  upper_bounds("nonN",gain,known_bp,density$nonN),
  upper_bounds("out",gain,known_bp,density$out),
  upper_bounds("nonN+frag",gain,known_bp+extra,density$nonN),
  upper_bounds("out+frag",gain,known_bp+extra,density$out))
corrected <- bind_rows(
  upper_bounds("out",gain,known_bp,density$out_corrected),
  upper_bounds("out+frag",gain,known_bp+extra,density$out_corrected)) %>%
  mutate(target="original assignments")
unique <- bind_rows(
  upper_bounds("out",assignments$gain_templates,up_unique["known"],density$out_corrected),
  upper_bounds("out+frag",assignments$gain_templates,up_unique["known"]+density$extra_unique,density$out_corrected)) %>%
  mutate(target="distinct templates")
updated <- bind_rows(corrected,unique)
changes <- updated %>% left_join(initial %>% dplyr::select(background,run,which,original=specific_log2),
       by=c("background","run","which"),relationship="many-to-one") %>% mutate(change=specific_log2-original)
print(changes %>% filter(which=="ratio"))
write_precise(initial,file.path(young_tables,"bound_check.tsv"))
write_precise(updated,file.path(young_tables,"unique_background.tsv"))
write_precise(changes,file.path(young_tables,"background_consequences.tsv"))
cat("Saved dilution estimates and alternatives in",young_tables,"\n")
