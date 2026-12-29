# 75_shared_regions/section_75c_equal_regions.R
# Does the choice of WT control reverse the direction of the apparent TKO response?
# Unit: a matched gene or an anchor with a measured center and flank.
# Inputs: 75b regional profiles, 72a and d group definitions and 73e pairs.
# Outputs: 75_shared_regions/tables/{same_regions,same_correlations}.tsv.gz,
# wt1_late.tsv.gz, paired_names.tsv, region_sets.rds, included_ids.rds and panel_support.tsv
# Working directory: research/R
# Rscript 75_shared_regions/section_75c_equal_regions.R

suppressPackageStartupMessages(library(dplyr))
source("75_shared_regions/region_changes.R")
source("shared/precision.R")
data.table::setDTthreads(1L)
genes <- gene_panel()
anchors <- pc_elements()
pairs <- transfer_pairs()
draws <- rbind(observed=rep(1,19L),pc_draws())
peak_names <- c("pc_late","pc_early","pc_both","pc_late_p7_0","pc_late_p7_2",
                "frank_early","frank_late","gc_early","gc_late","atac_loss","atac_gain",
                "gc_late_pc_late","frank_late_pc_late","frank_early_pc_late","frank_late_pc_early")
gene_names <- c("long","long_both","long_neither","shorter_both","DMV","Brd","Etv","weak_loss","strong_loss")
terms <- c("raw_m","raw_h","raw_s","raw_clip","raw_clip_bias","pub_h","pub_m","ba_h","ba_m",
          "dev_h","dev_m","baDev_h","baDev_m","published_minus_signed")
contrasts <- data.frame(group=c("pc_late","pc_late","frank_late","strong_loss"),
           subtract=c("pc_early","pc_both","frank_early","weak_loss"),
           window=c("spatial","spatial","spatial","gene"))
neutral <- 1e-6

# 1. Rebuild the historic paired groups by symbol within body rows.
# Check them against the selected IDs before using the names. A
# separate valley with the same symbol never qualifies as a body.
by_expression <- selected_genes()$primary
name_check <- list()
for (tail in c("weak_loss","strong_loss")) {
  group <- pairs[pairs$tail==tail, ]
  by_name <- genes$segment=="body" & genes$name %in% group$name
  by_id <- genes$id %in% group$id
  by_expression[[tail]] <- by_name
  name_check[[tail]] <- data.frame(tail,genes[c("id","name","segment")],by_id,by_name)[by_id | by_name, ]
}
assigned <- bind_rows(name_check)
print(count(assigned,tail,by_name,by_id))
write_precise(assigned,file.path(common_tables,"paired_names.tsv"))
panels <- c(element_groups(anchors)[peak_names],by_expression[gene_names])
stopifnot(!any(vapply(panels,is.null,TRUE)))
saveRDS(panels,file.path(common_tables,"region_sets.rds"))

# 2. Start with late Purkinje sites and the first control. Within
# a given anchor, subtract its flank effect from its own core effect.
# A positive value indicates a more positive central TKO change.
data <- shared_profiles()
example <- filter(data,control=="WT1",mode=="r1_or_r2")
paired <- paired_windows(region_effects(example),panels$pc_late)
trace <- data.frame(id=paired$core$id,chrom=paired$core$chrom,
                core=paired$core$raw_h,flank=paired$flank$raw_h,
                spatial=paired$core$raw_h-paired$flank$raw_h)
print(head(trace))
cat(nrow(trace),"paired sites. Mean center, flank and spatial effects in points\n")
print(colMeans(trace[c("core","flank","spatial")]))
write_precise(trace,file.path(common_tables,"wt1_late.tsv.gz"))

# 3. Take the same steps separately for each support and mate
# policy. When testing gene associations keep the paired set fixed
# for the three Spearman coefficients at any one depth threshold.
summarize_profiles <- function(rows) {
  x <- region_effects(rows)
  scores <- results <- associations <- list()
  members <- roster <- list()
  for (name in names(panels)) {
    gene <- name %in% gene_names
    chosen <- paired_windows(x,panels[[name]],gene)
    first <- chosen[[1]]
    members[[name]] <- first$id
    n <- nrow(first)
    roster[[name]] <- data.frame(group=name,available=sum(panels[[name]]),n,
                 chromosomes=n_distinct(first$chrom),reported=n>=15L)
    if (n<15L) next
    if (gene) {
      correlations <- gene_associations(first)
      if (nrow(correlations)) associations[[name]] <- data.frame(group=name,correlations)
    }
    effects <- lapply(chosen,function(z) as.matrix(z[terms]))
    if (!gene) effects$spatial <- effects$core-effects$flank
    for (win in names(effects)) {
      observed <- effects[[win]]
      values <- region_draws(observed,first$chrom,draws)
      key <- paste(name,win)
      scores[[key]] <- values
      # The original 'sites' column counts core occurrences even
      # for a flank row. Use flank_sites for its own denominator.
      results[[key]] <- data.frame(group=name,window=win,n=n,sites=sum(first$n),
              flank_sites=if (gene) NA_integer_ else sum(chosen$flank$n),
              region_intervals(values),pos=colSums(observed>neutral),
              neg=colSums(observed< -neutral),row.names=NULL)
    }
  }
  # 4. Compare groups inside a draw before taking quantiles.
  # The response tails remain exploratory under this second weighting.
  for (i in seq_len(nrow(contrasts))) {
    a <- contrasts$group[i]
    b <- contrasts$subtract[i]
    win <- contrasts$window[i]
    left <- scores[[paste(a,win)]]
    right <- scores[[paste(b,win)]]
    if (is.null(left) || is.null(right)) next
    label <- paste(a,"minus",b,sep="_")
    results[[label]] <- data.frame(group=label,window=win,region_intervals(left-right))
  }
  list(effects=bind_rows(results),correlations=bind_rows(associations),
       ids=members,support=bind_rows(roster))
}
out <- rho <- ids <- support <- list()
parts <- split(data,list(data$control,data$support,data$mode),drop=TRUE)
for (rows in parts) {
  fit <- summarize_profiles(rows)
  key <- as.list(rows[1,c("control","support","mode")])
  label <- paste(key$control,key$support,key$mode)
  out[[label]] <- data.frame(key,fit$effects)
  rho[[label]] <- data.frame(key,fit$correlations)
  ids[[label]] <- fit$ids
  support[[label]] <- data.frame(key,fit$support)
}
estimates <- bind_rows(out)
correlations <- bind_rows(rho)
print(filter(estimates,mode=="r1_or_r2",group=="pc_late",term=="raw_h"))
print(filter(correlations,mode=="r1_or_r2",group=="long_both",mark=="h",minimum==25L))
write_precise(estimates,file.path(common_tables,"same_regions.tsv.gz"))
write_precise(correlations,file.path(common_tables,"same_correlations.tsv.gz"))
write_precise(bind_rows(support),file.path(common_tables,"panel_support.tsv"))
saveRDS(ids,file.path(common_tables,"included_ids.rds"))
cat(nrow(estimates),"effects and",nrow(correlations),"associations saved under",common_tables,"\n")
