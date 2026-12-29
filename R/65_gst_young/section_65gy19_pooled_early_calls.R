# 65_gst_young/section_65gy19_pooled_early_calls.R
# Are the few pooled early GST changes concentrated at adult losses or transcription starts?
# Unit    A tested component of the union of adult, P13 and P12 windows.
# Inputs  03a all autosomal gene starts, 65gy01 region labels and 65gy03 fitted tables.
# Outputs 65_gst_young/tables/ young_pooled_calls.tsv, young_pooled_background.tsv,
#         young_pooled_overlap.tsv, nearest_candidates.tsv, union_membership.rds,
#         and pooled_deciles.tsv.
# From research/R in mariner_env run
# Rscript 65_gst_young/section_65gy19_pooled_early_calls.R

suppressPackageStartupMessages({library(GenomicRanges);library(dplyr)})
source("65_gst_runs/input_tables.R")
source("65_gst_runs/fragment_sets.R")
source("65_gst_runs/age_ratios.R")
source("65_gst_young/count_models.R")
genes <- read.delim("03_regions/tables/all_genes.tsv.gz",check.names=FALSE)
peaks <- gst_region("union")
pooled <- age_fit("union","young7v7_run")$table
separate <- c("P13_5v5","P12_2v2","a250917_5v5","a250724_2v2","adult14")
tss <- GRanges(genes$chrom,IRanges(genes$tss+1L,width=1L))

# 1. The two early cohorts differ in date, so start from the
# run-adjusted comparison. Retain components missing an individual
# cohort's test before inspecting the selected subset.
missing <- anti_join(peaks,pooled,by="rid")
cat(nrow(missing),"union regions omitted from the pooled model\n")
all <- pooled %>% inner_join(peaks,by="rid",relationship="one-to-one") %>% mutate(call=padj<threshold)
stopifnot(identical(all$rid,pooled$rid))
for (design in separate) {
  fit <- age_fit("union",design)$table %>% dplyr::select(rid,lfc,padj)
  names(fit)[2:3] <- paste0(c("lfc_","padj_"),design)
  all <- left_join(all,fit,by="rid",relationship="one-to-one")
}
all$has_tss <- overlapsAny(GRanges(all$chrom,IRanges(all$a+1L,all$b)),tss)
called <- all[all$call,]
print(sapply(called[c("lfc",paste0("lfc_",separate))],function(y) c(down=sum(y<0,na.rm=TRUE),missing=sum(is.na(y)))))

# 2. Match each called region to the nearest gene start of any
# biotype. The TSS is start on plus and end−1 on minus in BED
# units. An overlapping TSS outranks a touching gene. Distances
# count intervening bases. Preserve the GTF order for equal distances.
candidates <- lapply(seq_len(nrow(called)),function(i) {
  row <- called[i,]
  k <- which(genes$chrom==row$chrom)
  start <- genes$tss[k]
  inside <- start>=row$a & start<row$b
  distance <- pmax(0L,row$a-start-1L,start-row$b)
  rank <- ifelse(inside,0,distance+1L)
  j <- which(rank==min(rank))
  data.frame(rid=row$rid,gene_id=genes$gene_id[k[j]],nearest_gene=genes$name[k[j]],
       nearest_gene_type=genes$gene_type[k[j]],dist_to_tss=distance[j],overlaps=inside[j],
       ties=length(j),source_order=k[j],first=j==j[1L])
})
nearest <- bind_rows(candidates)
print(subset(nearest,ties>1L))
write_precise(nearest,file.path(young_tables,"nearest_candidates.tsv"))
assigned <- called %>% inner_join(filter(nearest,first),by="rid",relationship="one-to-one") %>% arrange(padj)
print(head(assigned[,c("rid","lfc","padj","nearest_gene","dist_to_tss")]))
write_precise(assigned,file.path(young_tables,"young_pooled_calls.tsv"))

# 3. The exploratory comparison used all other tested union regions.
# A two-sided Fisher p tests the 2-by-2 table. Report the sample
# cross-product odds ratio separately from the conditional estimate.
overlap <- function(hit,feature) {
  a <- sum(hit & feature)
  b <- sum(hit & !feature)
  c <- sum(!hit & feature)
  d <- sum(!hit & !feature)
  cells <- matrix(c(a,b,c,d),ncol=2,byrow=TRUE)
  data.frame(young_calls_with=a,young_calls=a+b,other_with=c,other=c+d,
             odds_ratio=(a*d)/(b*c),fisher_p=fisher.test(cells)$p.value)
}
enrichment <- bind_rows(lapply(c("adult_sig_down","adult_sig_up","in_adult"),function(name) {
  data.frame(feature=name,overlap(all$call,all[[name]]))
}))
print(enrichment)
write_precise(enrichment,file.path(young_tables,"young_pooled_overlap.tsv"))

# 4. Most union components could not have an adult call. Restrict
# that comparison to adult overlaps. Separately compare TSS overlap
# in the full family. Reweight each background to the selected
# young baseMean deciles. Ties are broken by original row order.
settings <- c(adult_sig_down_within_adult_regions="adult_sig_down",tss_in_region_all_tested_union="has_tss")
background <- strata <- list()
for (name in names(settings)) {
  feature <- settings[[name]]
  use <- if (feature=="adult_sig_down") all$in_adult else rep(TRUE,nrow(all))
  d <- all[use,]
  group <- strength_deciles(rank(d$baseMean,ties.method="first"))
  all[[paste0("bin_",feature)]] <- NA_integer_
  all[[paste0("bin_",feature)]][use] <- group
  bins <- data.frame(group,hit=d$call,feature=d[[feature]]) %>% group_by(group) %>%
     summarise(n_calls=sum(hit),n_other=sum(!hit),other_rate=mean(feature[!hit]),.groups="drop") %>%
     mutate(test=name,weight=n_calls/sum(n_calls))
  stopifnot(all(bins$n_other>0))
  strata[[name]] <- bins
  same <- overlap(d$call,d[[feature]])
  background[[name]] <- with(same,data.frame(test=name,calls_with=young_calls_with,calls=young_calls,
      bg_with=other_with,bg=other,rate_calls=young_calls_with/young_calls,rate_bg=other_with/other,
      rate_bg_basemean_matched=sum(bins$weight*bins$other_rate),odds_ratio,fisher_p))
}
print(bind_rows(background))
cat("Median normalized count, called",median(called$baseMean),"tested",median(all$baseMean),
    "median percentile",median(rank(all$baseMean)[all$call]/nrow(all)),"\n")
write_precise(bind_rows(background),file.path(young_tables,"young_pooled_background.tsv"))
write_precise(bind_rows(strata),file.path(young_tables,"pooled_deciles.tsv"))
saveRDS(all,file.path(young_tables,"union_membership.rds"))
cat("Saved",nrow(called),"selected peaks, nearest candidates and background memberships in",young_tables,"\n")
