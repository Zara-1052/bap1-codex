# 47_progression/section_47m_normal_activity.R
# Does an external measure of normal activity separate genes that
# change direction from genes that retain both early signs?
# Unit: one gene, grouped by independent granule-cell measurements.
# Inputs: full-precision 47l switch_genes. Outputs: 47_progression/tables/
# switch_{characteristics,rna,extremes}.tsv, switch_{quintiles,quintile_ids}.tsv.gz,
# all_quintiles.tsv.gz and fifth_omissions.tsv.gz. Working directory: research/R
# Rscript 47_progression/section_47m_normal_activity.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
source("shared/quantile_bins.R")
source("shared/pools.R")
source("47_progression/early_sets.R")
# Select the exact-tie copy from 47l2 or the historical 47l exchange.
tables <- Sys.getenv("BAP1_ACTIVITY_TABLES","47_progression/tables")
g <- readRDS(file.path(tables,"switch_genes.rds"))
markers <- c("d14","normal","gc_specificity","d4","wt_brd","ac_timing")
outcomes <- c("adult_switch","adult_persist","adult_mc_common","adult_hmc_common",
              "adult_total_common","adult_ac","adult_ub","adult_RNA")
autosomes <- paste0("chr",1:19)
populations <- early_sets(g)
stopifnot(!anyNA(populations))
print(colSums(populations))

# 1. Rank the early responders by H3K27ac in healthy P20 cells. No
# adult Bap1 outcome enters the ranking. A tie stays together at the
# lower boundary. The first group contains the minimum as well.
primary <- filter(g,early_class,!is.na(d14)) %>%
  mutate(group=quantile_bins(d14,5))
print(primary %>% group_by(group) %>% summarise(n=n(),switch=sum(adult_switch),
    persist=sum(adult_persist),common_switch=sum(late_raw=="M+H-"),
    adult_mc=mean(adult_mc_common),adult_hmc=mean(adult_hmc_common)))
print(primary %>% filter(name=="Xkr4") %>% dplyr::select(name,d14,group,early,late,panel))

# 2. First describe groups formed using the adult outcome. For a
# transcript estimate, include a gene only if its RNA value is known.
# Use separate denominators for detectable RNA and the two subsets.
characteristics <- g %>% dplyr::select(panel,all_of(properties)) %>%
  tidyr::pivot_longer(-panel,names_to="feature") %>% group_by(panel,feature) %>%
  summarise(n=n(),known=sum(!is.na(value)),median=median(value,na.rm=TRUE),
            mean=mean(value,na.rm=TRUE),q25=quantile(value,.25,na.rm=TRUE),
            q75=quantile(value,.75,na.rm=TRUE),negative=sum(value<0,na.rm=TRUE),
            positive=sum(value>0,na.rm=TRUE),.groups="drop")
rna_direction <- function(t,stage) {
  z <- t[[paste0(stage,"_RNA")]]
  q <- t[[paste0(stage,"_RNAq")]]
  sets <- list(all=!is.na(z),RNA_q05=!is.na(q) & q<.05,RNA_abs025=!is.na(z) & abs(z)>=.25)
  bind_rows(lapply(names(sets),function(band) {
    use <- sets[[band]]
    data.frame(panel=t$panel[1],n=nrow(t),tested=sum(!is.na(z)),stage,specification=band,
               eligible=sum(use),lower=sum(z[use]<0,na.rm=TRUE),higher=sum(z[use]>0,na.rm=TRUE))
  }))
}
rna <- bind_rows(lapply(split(g,g$panel),function(t)
  bind_rows(rna_direction(t,"P12"),rna_direction(t,"adult"))))
print(filter(rna,stage=="adult",specification=="all"))
write_precise(characteristics,file.path(tables,"switch_characteristics.tsv"))
write_precise(rna,file.path(tables,"switch_rna.tsv"))

# 3. Instead of selecting adult results, re-form the fifths independently
# for every eligible population and every available reference. Keep the
# zero-call fifths in every table. Use the same estimands as in step 1.
group_effects <- function(x,marker) {
  x %>% group_by(group) %>%
    summarise(n=n(),minimum=min(.data[[marker]]),maximum=max(.data[[marker]]),
      switch=sum(adult_switch),persist=sum(adult_persist),
      any_switch=sum(late=="M+H-"),any_persist=sum(late=="M-H+"),
      raw_switch=sum(late_raw=="M+H-"),raw_persist=sum(late_raw=="M-H+"),
      across(all_of(properties),~mean(.x,na.rm=TRUE),.names="{.col}_mean"),.groups="drop")
}

# 4. Among observed values only, subtract the lowest fifth from the
# highest. A binary outcome gives a proportion difference. Keep the
# original assignments fixed when omitting one chromosome at a time.
compare_fifths <- function(x,outcome) {
  z <- x[[outcome]]
  high <- x$group==5 & !is.na(z)
  low <- x$group==1 & !is.na(z)
  if (min(sum(high),sum(low))<5) return(NULL)
  h <- mean(z[high])
  l <- mean(z[low])
  omitted <- vapply(autosomes,function(chr) {
    keep <- x$chrom!=chr
    mean(z[high & keep])-mean(z[low & keep])
  },0)
  half <- as.numeric(chromosome_halfwidth(omitted))
  result <- data.frame(outcome,n_high=sum(high),n_low=sum(low),high=h,low=l,delta=h-l,
          lo=h-l-half,hi=h-l+half,drop_min=min(omitted),drop_max=max(omitted))
  list(values=result,drops=data.frame(outcome,chrom=autosomes,delta=omitted))
}
print(compare_fifths(primary,"adult_switch")$values)

# 5. Preserve every assignment, also for markers missing in a subset.
# Only Zhao d14 assignments entered the historical ID exchange.
groups <- pairs <- ids <- omissions <- unavailable <- list()
for (population in names(populations)) for (marker in markers) {
  x <- g[populations[[population]] & !is.na(g[[marker]]),]
  if (nrow(x)<25) next
  x$group <- quantile_bins(x[[marker]],5)
  tag <- paste(population,marker)
  key <- data.frame(population,marker)
  groups[[tag]] <- data.frame(key,group_effects(x,marker))
  ids[[tag]] <- data.frame(key,id=x$id,group=x$group)
  estimates <- lapply(outcomes,function(field) compare_fifths(x,field))
  # Tied cutpoints can yield fewer than five groups. Do not call a
  # fourth group a fifth. The descriptive rows still belong in groups.
  skipped <- vapply(estimates,is.null,TRUE)
  if (any(skipped)) unavailable[[tag]] <- data.frame(key,outcome=outcomes[skipped],
        groups=length(unique(x$group)),low=sum(x$group==1),high=sum(x$group==5))
  if (all(skipped)) next
  pairs[[tag]] <- data.frame(key,bind_rows(lapply(estimates,"[[","values")))
  omissions[[tag]] <- data.frame(key,bind_rows(lapply(estimates,"[[","drops")))
}
quintiles <- bind_rows(groups)
contrasts <- bind_rows(pairs)
membership <- bind_rows(ids)
print(distinct(bind_rows(unavailable),population,marker,groups,low,high))
write_precise(bind_rows(unavailable),file.path(tables,"unavailable_fifths.tsv"))
print(filter(contrasts,population=="P12_both",marker=="d14") %>%
        dplyr::select(outcome,n_high,n_low,delta,lo,hi))
write_precise(quintiles,file.path(tables,"switch_quintiles.tsv.gz"),9)
write_precise(contrasts,file.path(tables,"switch_extremes.tsv"),9)
write_precise(membership,file.path(tables,"all_quintiles.tsv.gz"))
write_precise(membership %>% filter(marker=="d14") %>% dplyr::select(id,group,population),
              file.path(tables,"switch_quintile_ids.tsv.gz"))
write_precise(bind_rows(omissions),file.path(tables,"fifth_omissions.tsv.gz"))
saveRDS(list(summary=quintiles,contrast=contrasts),file.path(tables,"quintiles.rds"))
cat("Comparison tables and every reference group in",tables,"\n")
