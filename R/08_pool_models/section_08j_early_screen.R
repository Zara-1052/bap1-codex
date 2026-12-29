# 08_pool_models/section_08j_early_screen.R
# Does the high-versus-low contrast survive a more stringent P12 rule?
# Unit: one gene per ranking. Variability comes from four observed
# mutant-minus-control contrasts paired by adult sex and batch.
# Inputs: 47l and 47m, 07c adult integer counts, 08e adult decisions.
# Outputs: 08_pool_models/tables/early_screen_{membership.tsv.gz,pools.tsv,
# effects.tsv}, early_screen_denominators.tsv.gz and early_screen.rds.
# Working directory: research/R
# Rscript 08_pool_models/section_08j_early_screen.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
source("shared/decimal_input.R")
source("shared/quantile_bins.R")
source("08_pool_models/early_pools.R")
tables <- "08_pool_models/tables"
activity <- "47_progression/tables"
keys <- c("chrom","start","end","name")
pools <- read.delim("07_regional_counts/tables/adult_samples.tsv")
stopifnot(all(pools$condition==rep(c("control","mutant"),each=4)),
          all(pools$batch==rep(1:2,4)),all(pools$sex==rep(c("female","female","male","male"),2)))
data.table::setDTthreads(2L)
counts <- data.table::fread("07_regional_counts/historical/adult_genes_records.tsv.gz",
                           data.table=FALSE,na.strings="NA")
adult <- readRDS(file.path(tables,"genes_sex_batch_decisions.rds"))
stopifnot(identical(counts$source_idx,adult$source_idx))

# 1. Start from P12 records with both releases and common sites.
# In each screen keep the released direction, then change the
# source of both q-values. The edgeR direction at P12 can be checked
# separately against the newly fitted full spans in 09e.
labels <- tsv_decimal(file.path(activity,"switch_genes.tsv.gz"),
       c("id",keys,"d14","early_class","secondary_class","early_edgeR_mc","early_edgeR_hmc","early"))
historical <- filter(tsv_decimal(file.path(activity,"switch_quintile_ids.tsv.gz")),population=="P12_both")
x <- labels %>% inner_join(counts[c(keys,"source_idx")],by=keys,relationship="one-to-one") %>%
  left_join(historical[c("id","group")],by="id",relationship="one-to-one")
stopifnot(nrow(x)==nrow(labels),all(x$early_class==!is.na(x$group)),!anyDuplicated(x$id))

# 2. For adults require q below .05 and a signed edgeR effect.
# Missing tests, including low typed count or fraction for share,
# can never count as supported positive or negative changes.
i <- match(x$source_idx,adult$source_idx)
for (mark in c("mc","hmc","modc","share")) {
  q <- adult[[paste0(mark,"_edgeR_q")]][i]
  sign <- adult[[paste0(mark,"_edgeR_sign")]][i]
  x[[paste0(mark,"_down")]] <- !is.na(q) & q<.05 & sign<0
  x[[paste0(mark,"_up")]] <- !is.na(q) & q<.05 & sign>0
}
x <- x %>% mutate(early_edge=early=="M-H+" & early_edgeR_mc<.05 & early_edgeR_hmc<.05,
            reverse=mc_up & hmc_down,retain=mc_down & hmc_up)
screen <- with(x,list(historical=early_class,young_transformed=secondary_class,young_edgeR=early_edge))
print(vapply(screen,sum,0))
print(x %>% filter(name=="Xkr4") %>% dplyr::select(name,group,d14,early_class,secondary_class,early_edge,reverse,retain))

# 3. Recompute the external P20 fifths within each screen. Keep
# the complete set of assignments visible even for the denominator-
# restricted share. Check the historical IDs against 47m.
members <- effects <- observations <- denominators <- list()
for (panel in names(screen)) {
  selected <- x[screen[[panel]],]
  group <- quantile_bins(selected$d14,5,drop_duplicates=FALSE)
  if (panel=="historical") stopifnot(all(group==selected$group))
  selected$group <- group
  members[[panel]] <- data.frame(selected,panel)
  record <- counts[match(selected$source_idx,counts$source_idx),]
  stopifnot(all(record$name==selected$name),all(record$chrom==selected$chrom))
  values <- pooled_counts(record,pools$sample_id)
  denominators[[panel]] <- data.frame(panel,selected[c("id","source_idx","group")],
                   min_typed=apply(values$typed,1,min),
                   min_typed_fraction=apply(values$typed/values$depth,1,min),share_ok=values$share_ok)
  # The eight values here are the actual inputs to the paired test.
  print(100*colMeans(values$rates$hmc[group==5,])-100*colMeans(values$rates$hmc[group==1,]))
  fit <- compare_groups(selected,values,pools,panel)
  effects[[panel]] <- fit$effects
  observations[[panel]] <- fit$pools
}
membership <- bind_rows(members)
results <- bind_rows(effects)
libraries <- bind_rows(observations)
print(filter(results,mark %in% c("mc","hmc","modc"),group %in% c("1","5","difference")) %>%
      dplyr::select(panel,mark,group,n,reverse,retain,delta,lo,hi,inside_1_p))
saveRDS(list(genes=membership,results=results,libraries=libraries),file.path(tables,"early_screen.rds"))
write_precise(membership,file.path(tables,"early_screen_membership.tsv.gz"))
write_precise(libraries,file.path(tables,"early_screen_pools.tsv"),10)
write_precise(results,file.path(tables,"early_screen_effects.tsv"),10)
write_precise(bind_rows(denominators),file.path(tables,"early_screen_denominators.tsv.gz"))
cat("Three P12 screens and all adult comparisons in",tables,"\n")
