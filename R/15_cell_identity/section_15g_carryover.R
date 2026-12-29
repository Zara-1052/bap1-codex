# 15_cell_identity/section_15g_carryover.R
# Could all apparent granule Eomes come from UBCs carried into this class?
# Unit    Nucleus, then donor by dissection region in the normal adult atlas
# Inputs  15d aggregate tables and retained nine-gene sparse entries, 15e context
# Outputs 15_cell_identity/tables/by_*, codetection*, ambient_* and composition_limits.tsv
# From research/R in cleave run   Rscript 15_cell_identity/section_15g_carryover.R

suppressPackageStartupMessages(library(dplyr))
source("15_cell_identity/atlas_matrix.R")
out <- "15_cell_identity/tables"
inputs <- "15_cell_identity/inputs"
archive <- Sys.getenv("RNA_KOZAREVA_ARCHIVE","")
groups <- read.delim(file.path(out,"kozareva_groups.tsv"))
group_key <- readRDS(file.path(out,"adult_group_index.rds"))
atlas <- if (nzchar(archive)) readRDS(file.path(out,"fresh_atlas_aggregate.rds")) else
  readRDS(file.path(inputs,"atlas_aggregate.rds"))
write_tsv <- function(x,name) {
  readr::write_tsv(x,file.path(out,paste0(name,".tsv")),num_threads = 1,na = "")
  cat(name,nrow(x),"rows\n")
}

# 15g.1  Distinguish molecules attributed to each class from abundance within it
# Aggregate Eomes UMIs and all-gene UMIs independently. Preserve zero counts
# for absent classes. A within-class CPM with no nuclei is undefined.
groups$umis <- atlas$counts["Eomes", , "umi"]
groups$det <- atlas$counts["Eomes", , "detection"]
groups$cell <- with(groups,ifelse(cluster == "Granule","g",ifelse(cluster == "UBC","u","o")))
regional_summary <- function(keys) {
  pieces <- lapply(c("g","u","o"),function(label) {
    groups %>% filter(cell == label) %>% group_by(across(all_of(keys))) %>%
      summarise(across(c(umis,det,umi,n_nuclei),sum),.groups = "drop") %>%
      rename_with(~paste0(label,"_",.x),-all_of(keys))
  })
  d <- Reduce(function(x,y) full_join(x,y,by = keys,relationship = "one-to-one"),pieces)
  d <- d %>% mutate(across(where(is.numeric),~coalesce(.x,0)))
  d$total <- d$g_umis + d$u_umis + d$o_umis
  d$ubc_share <- d$u_umis / d$total
  d$gc_share <- d$g_umis / d$total
  d$ubc_freq <- d$u_n_nuclei / (d$u_n_nuclei + d$g_n_nuclei + d$o_n_nuclei)
  for (prefix in c("g","u","o")) {
    denominator <- d[[paste0(prefix,"_umi")]]
    d[[paste0(prefix,"_cpm")]] <- ifelse(denominator > 0,d[[paste0(prefix,"_umis")]] * 1e6 / denominator,NA_real_)
  }
  d
}
for (keys in list(c("mouse","region"),"region","mouse","sub")) {
  table <- regional_summary(keys)
  if (length(keys) == 2L) dissection <- table
  write_tsv(table,paste0("by_",paste(keys,collapse = "_")))
}
print(filter(dissection,u_n_nuclei == 0) %>% select(mouse,region,g_umis,g_cpm))

# 15g.2  A composition-only counterfactual
# Remove every UBC-attributed Eomes molecule while holding the rest fixed.
# Ignore the small resulting change to total RNA, as in the original argument.
info <- read.delim(file.path(out,"gene_context.tsv.gz"),na.strings = c("","NA"))
eomes <- filter(info,gene == "Eomes")
share <- eomes$frac_UBC
observed <- eomes$adult_log2FoldChange
limit <- data.frame(reference_UBC_share = share,all_UBCs_removed_log2 = log2(1-share),
  observed_log2 = observed,required_share = 1-2^observed,
  required_odds_ratio = (2^(-observed)-1)/(share/(1-share)))
print(limit)
write_tsv(limit,"composition_limits")

# 15g.3  Test co-detection in the targeted matrix
# Select six genes by reference support only. The supplied sparse counts can
# be compared with the group summaries for every gene and class. If the
# raw archive is available, repeat the targeted pass from its own records.
umi <- read.delim(file.path(out,"cluster_umi.tsv.gz"),row.names = 1,check.names = FALSE)
det <- read.delim(file.path(out,"cluster_det.tsv.gz"),row.names = 1,check.names = FALSE)
marker_ids <- rownames(umi)[which(det$UBC >= 350 & umi$UBC / rowSums(umi) >= .45)]
targets <- c(marker_ids,"Eomes","Gabra6","Hcrtr2")
stopifnot(length(marker_ids) == 6L,!anyDuplicated(targets))
write_tsv(data.frame(index = match(targets,rownames(umi)),gene = targets),"codetection_targets")
if (nzchar(archive)) {
  sparse <- atlas_counts(archive,rownames(umi),group_key,targets)$targeted
} else {
  sparse <- readRDS(file.path(inputs,"atlas_targeted.rds"))
}
stopifnot(setequal(sparse$gene,targets),all(sparse$ix >= 1 & sparse$ix <= length(group_key)),
          !anyDuplicated(sparse[c("gene","ix")]))
counts <- matrix(0L,length(group_key),length(targets),dimnames = list(NULL,targets))
counts[cbind(sparse$ix,match(sparse$gene,targets))] <- sparse$umi
x <- groups[group_key + 1L,c("mouse","region","cluster","sub")]
for (measure in c("umi","det")) {
  values <- if (measure == "umi") counts else 1L*(counts > 0)
  grouped <- rowsum(values,x$cluster)
  reference <- if (measure == "umi") umi else det
  stopifnot(all(grouped == t(as.matrix(reference[targets,rownames(grouped)]))))
}
x$eomes <- counts[,"Eomes"]
x$positive <- x$eomes > 0
x$gabra6 <- counts[,"Gabra6"] > 0
x$n_marker <- rowSums(counts[,marker_ids] > 0)
x$marker_u <- rowSums(counts[,marker_ids])
x$label <- ifelse(x$cluster %in% c("Granule","UBC"),x$cluster,"other")
x$eomes_clean <- ifelse(x$n_marker == 0,x$eomes,0)
x$both <- ifelse(x$n_marker == 0 & x$gabra6,x$eomes,0)
codetection <- function(keys) {
  x %>% group_by(across(all_of(keys))) %>%
    summarise(n = n(),eomes = sum(eomes),gabra6 = sum(gabra6),any = sum(n_marker > 0),
              two = sum(n_marker >= 2),markers = sum(marker_u),eomes_no_marker = sum(eomes_clean),
              eomes_no_marker_gabra6 = sum(both),.groups = "drop")
}
totals <- codetection(c("label","positive"))
by_sample <- codetection(c("mouse","region","label","positive"))
print(totals)
write_tsv(totals,"codetection")
write_tsv(by_sample,"codetection_by_sample")
write_tsv(codetection(c("sub","positive")),"codetection_by_subtype")

# 15g.4  Attribute every detected marker UMI in granule cells to carryover
# Assume the contaminating material preserves the relative UBC profile.
# Gene-specific transfer could violate that condition. This bound cannot
# estimate an ambient RNA rate without droplet-background measurements.
granule <- filter(totals,label == "Granule")
ubc <- filter(totals,label == "UBC")
carryover <- sum(ubc$eomes) / sum(ubc$markers) * sum(granule$markers) / sum(granule$eomes)
print(c(maximum_fraction_under_proportional_transfer = carryover))
markers_by_region <- by_sample %>% filter(label == "Granule") %>% group_by(mouse,region) %>%
  summarise(marker = sum(markers),.groups = "drop")
regional <- left_join(dissection,markers_by_region,by = c("mouse","region"),relationship = "one-to-one") %>%
  mutate(marker_cpm = marker / g_umi * 1e6,eomes_ubc_cpm = u_umis / (g_umi+o_umi+u_umi)*1e6)
write_tsv(regional,"ambient_regions")
variables <- c("ubc_freq","marker_cpm","eomes_ubc_cpm")
summary <- data.frame(predictor = variables,regions = nrow(regional),
  correlation = vapply(variables,function(k) cor(regional$g_cpm,regional[[k]],method = "spearman"),numeric(1)),
  maximum_fraction_under_proportional_transfer = carryover)
print(summary)
write_tsv(summary,"ambient_diagnostics")
