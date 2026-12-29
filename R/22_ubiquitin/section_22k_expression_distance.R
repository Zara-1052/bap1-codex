# 22_ubiquitin/section_22k_expression_distance.R
# Within quiet chromatin, which RNA levels and distances carry the change?
# Unit: adult H2AK119ub library share, stratified by normal RNA or H3K27ac.
# Inputs: 22b–d annotations and the 22j quality-filter counts.
# Outputs: tables/sensitivity/{expression_*,distance_*} and stratified shares.
# Working directory: research/R
# Rscript 22_ubiquitin/section_22k_expression_distance.R

# BAP1_PEAK_START=workbook uses the reconstructed interval starts from 92o.
# Results then go to 92_provenance/tables/overlay and 92_provenance/figures.
source("92_provenance/overlay_paths.R")
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("22_ubiquitin/bin_annotations.R")
source("22_ubiquitin/composition_sensitivity.R")
out <- overlay_root
dir <- file.path(out,"sensitivity")
meta <- fread("22_ubiquitin/tables/library_key.tsv",colClasses=list(character="date"))[
              stage=="adult" & mark=="ub", .(srr,date,genotype)]
measure <- decode_counts(fread(file.path(dir,"variant_counts.tsv.gz"))[
                            scheme=="main" & variant=="q30_dedup" & mapping=="lab"])
area <- decode_counts(fread(file.path(out,"variant_territory.tsv"))[scheme=="main"])
depth <- class_shares(measure)$depth
territory <- sum(area$bins[area$lab!=7L])
stopifnot(setequal(names(depth),meta$srr))

# 22k.1  Compare expression classes on the same whole-library denominator ----
# Tiers are assigned by the most active overlapping gene in each bin.
# Genic bins below model inclusion are distinct from unmatched symbols.
tier_groups <- function(x,ranking) {
  tier <- x[[ranking]]
  quiet <- x$lab %in% 0:1
  groups <- list(quiet_intergenic=quiet & tier==0L)
  for (t in 1:5) groups[[paste0("quiet_",tier_names[t+1L])]] <- quiet & tier==t
  groups$quiet_genic_expressed_T3 <- quiet & tier==5L
  groups$quiet_genic_low_or_not_T1T2filtered <- quiet & tier %in% 2:4
  for (t in 0:5) groups[[paste0("nonme3_",tier_names[t+1L])]] <- !(x$lab %in% 5:7) & tier==t
  groups
}
rows <- areas <- expression <- list()
for (ranking in c("tierN","tierT")) {
  partitions <- tier_groups(measure,ranking)
  region <- tier_groups(area,ranking)
  total_by_gene <- vapply(partitions,function(use) {
    selected <- measure[use]
    tab <- count_matrix(selected,rep("sites",nrow(selected)),"sites",names(depth))
    tab[,1L] / depth
  },numeric(length(depth)))
  rownames(total_by_gene) <- names(depth)
  quiet_genes <- rowSums(total_by_gene[,paste0("quiet_",tier_names[2:6])])
  stopifnot(max(abs(quiet_genes-class_shares(measure)$shares[,"quiet_genic"]))<1e-12,
            all(measure[[ranking]][measure$lab==0L]==0L),all(measure[[ranking]][measure$lab==1L]>0L))
  dates <- date_shifts(total_by_gene,meta)
  dates[, T3_minus_T1:=quiet_genic_T3_top-quiet_genic_T1_low]
  dates[, T3_minus_intergenic:=quiet_genic_T3_top-quiet_intergenic]
  rows[[ranking]] <- long_shifts(dates,ranking)
  bins <- vapply(region,function(use)sum(as.numeric(area$bins[use])),numeric(1))
  areas[[ranking]] <- data.table(ranking,group=names(bins),bp=50*bins,fraction_of_readable=bins/territory)
  expression[[ranking]] <- cbind(data.table(ranking,srr=names(depth)),as.data.table(total_by_gene))
}
expr <- rbindlist(rows)
expr_summary <- across_dates(expr)
print(expr_summary[group %in% c("quiet_intergenic","T3_minus_T1","T3_minus_intergenic")])
write_precise(expr,file.path(dir,"expression_date_effects.tsv"))
write_precise(expr_summary,file.path(dir,"expression_summary.tsv"))
write_precise(rbindlist(areas),file.path(dir,"expression_territory.tsv"))
write_precise(rbindlist(expression),file.path(dir,"expression_library_shares.tsv"))

# 22k.2  Separate gene context from distance to control acetylation ----
# Outside control H3K27me3 and called H2AK119ub changes, a bin may still
# be an active site, flank or invariant H2AK119ub peak. Define an additional
# restriction to quiet chromatin with no DiffBind peak of any kind.
exclusions <- list(all_readable=function(x)x$lab!=7L,
                   excl_ctrl_me3=function(x)!x$lab %in% 5:7,
                   excl_ctrl_me3_and_diffbind_ub=function(x)!x$lab %in% 5:7 & !x$ovl %in% 1:2,
                   quiet_only_no_diffbind=function(x)x$lab %in% 0:1 & x$ovl==0L)
gene_sets <- list(intergenic=function(x)x$tierN==0L,genic=function(x)x$tierN>0L,
                  genic_T3_top=function(x)x$tierN==5L,genic_other=function(x)x$tierN %in% 1:4)
distance <- density <- aggregate <- list()
for (exclusion in names(exclusions)) {
  for (set in names(gene_sets)) {
    restrict <- function(x) exclusions[[exclusion]](x) & gene_sets[[set]](x)
    values <- measure[restrict(measure)]
    bins <- area[restrict(area)]
    by_bin <- by_distance(values,depth)
    shifts <- long_shifts(date_shifts(by_bin,meta),set)
    shifts[,exclusion:=exclusion]
    setnames(shifts,c("setting","group"),c("gene_set","distance"))
    label <- paste(exclusion,set)
    distance[[label]] <- shifts

    # Density enrichment divides each share by its fraction of all
    # readable bins. A distance band with no usable count remains missing.
    areas_by_distance <- vapply(0:11,function(i)sum(as.numeric(bins$bins[bins$dac==i])),numeric(1))
    enrichment <- sweep(by_bin,2L,areas_by_distance/territory,"/")
    e <- cbind(meta[match(rownames(by_bin),meta$srr)],as.data.table(enrichment))
    g <- e[,lapply(.SD,function(x)exp(mean(log(x),na.rm=TRUE))),by=.(date,genotype),.SDcols=distance_levels]
    long <- melt(g,id.vars=c("date","genotype"),variable.name="distance",
                 variable.factor=FALSE,value.name="enrichment_vs_readable_mean")
    long[,c("exclusion","gene_set","territory_bp"):=list(exclusion,set,
                                            50*areas_by_distance[match(distance,distance_levels)])]
    density[[label]] <- long

    # Recover the earlier unsplit >50 kb band by summing counts within
    # libraries before taking logs. Averaging the four log effects would
    # give different weights to the four distances.
    if (exclusion %in% c("all_readable","quiet_only_no_diffbind") && set %in% c("intergenic","genic")) {
      far <- values[dac>=8L]
      counts <- count_matrix(far,rep("far",nrow(far)),"far",names(depth))
      change <- date_shifts(counts/depth,meta)$far
      aggregate[[label]] <- data.table(exclusion,gene_set=set,distance=">50kb_aggregate",
                                       mean_over_dates=mean(change),per_date=paste(sprintf("%+.3f",change),collapse=","),
                                       n_dates_negative=sum(change<0))
    }
  }
}
distance_effects <- rbindlist(distance)
distance_summary <- across_dates(distance_effects,c("exclusion","gene_set","distance"))
print(distance_summary[exclusion=="quiet_only_no_diffbind" & gene_set=="intergenic" & n_dates>0])
write_precise(distance_effects,file.path(dir,"distance_date_effects.tsv"))
write_precise(distance_summary,file.path(dir,"distance_summary.tsv"))
write_precise(rbindlist(density),file.path(dir,"distance_enrichment_by_genotype.tsv"))
write_precise(rbindlist(aggregate),file.path(dir,"distance_over50kb_aggregate.tsv"))
cat("Saved expression and distance comparisons in",dir,"\n")
