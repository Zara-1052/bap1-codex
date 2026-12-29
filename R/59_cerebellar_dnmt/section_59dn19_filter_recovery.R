# 59_cerebellar_dnmt/section_59dn19_filter_recovery.R
# How large a shift could the protected-CH exclusion produce on these measured fragments?
# Unit: a run and rule, then a contrast in a particular normal trajectory.
# Inputs: 59dn17–18 availability and measurements. Where call files are missing,
# use the archived per-class counts, retained effect estimates and support tables.
# Outputs: raw/retained_by_rule.tsv, comparison_scope.tsv, bounds_by_screen.tsv,
# filter_impact.tsv, release_overlap.tsv, derived_contrasts.tsv, and full fits when available.
# Working directory: research/R
# Rscript 59_cerebellar_dnmt/section_59dn19_filter_recovery.R

suppressPackageStartupMessages(library(dplyr))
source("59_cerebellar_dnmt/filter_effects.R")
available <- read.delim(file.path(dnmt_raw,"raw_availability.tsv"))
independent <- file.path(dnmt_raw,"independent")
saved <- file.path(study_archive,"results")
meta <- read.delim(file.path(saved,"raw_metadata.tsv"))
raw_output <- read.delim(file.path(saved,"raw_outputs.tsv"))
has_all <- all(available$source!="summary_only")

# 1. Sample-level counts through distinct repeat across four class
# rows. Count each of those once, then sum the exclusive fragments
# and calls retained by a given filter. The four filter states overlap.
totals <- list()
for (i in seq_len(nrow(available))) {
  run <- available$run[i]
  source <- if (available$source[i]=="full_mates") "fresh" else "archived QC"
  if (source=="fresh") data <- read.delim(file.path(independent,paste0(run,"_qc.tsv"))) else
      data <- read.delim(file.path(saved,"raw_qc.tsv"))
  d <- data[data$run==run,]
  identity <- meta[meta$run_accession==run,]
  stopifnot(nrow(d)==4L,setequal(d$filter,0:3),all(d$pairs==identity$read_count),
            all(d$bases==identity$base_count),all(d$distinct==sum(d$fragments)),
            all(d$pairs>=d$seeds & d$seeds>=d$unique_both & d$unique_both>=d$consistent &
                d$consistent>=d$aligned & d$aligned>=d$distinct))
  if (source=="archived QC") stopifnot(sum(d$cg)==raw_output$calls[raw_output$run==run])
  for (name in names(cutoffs)) {
    selected <- d$filter<cutoffs[name]
    total <- colSums(d[selected,c("fragments","cg","mcg","ch","mch")])
    totals[[length(totals)+1L]] <- data.frame(sample=dnmt_names[i],run,source,filter=name,pairs=d$pairs[1],
        distinct=d$distinct[1],t(total),fraction=total["fragments"]/d$pairs[1],row.names=NULL)
  }
}
retained <- bind_rows(totals)
print(filter(retained,filter %in% c("none","run3")))
write_precise(retained,file.path(dnmt_raw,"retained_by_rule.tsv"))

# 2. If the four call sets survive, compute the per-call results,
# including paired uncertainties of differences. Otherwise use only
# the information that survives in the original tables. A reported
# interval cannot be regenerated from the full-genome point alone.
if (has_all) {
  runs <- lapply(available$run,function(run) readRDS(file.path(independent,paste0(run,"_terms.rds"))))
  combined <- filter_totals(runs)
  calculated <- raw_report(runs)
  overlap <- combined$overlap
  impact <- combined$impact
  support <- calculated$support
  effects <- calculated$effects
  write_precise(support,file.path(independent,"raw_support.tsv.gz"))
  write_precise(effects,file.path(independent,"raw_effects.tsv.gz"))
} else {
  impact <- read.delim(file.path(saved,"filter_impact.tsv")) %>% select(-bound_pp)
  overlap <- read.delim(file.path(saved,"release_overlap.tsv")) %>% select(-agreement)
  support <- read.delim(file.path(saved,"raw_support.tsv.gz"))
  effects <- read.delim(file.path(saved,"raw_effects.tsv.gz"))
}
scope <- data.frame(series=available$run,starting_material=available$source,combined_from_calls=has_all,
                     call_level_intervals_recomputed=has_all)
print(scope)
write_precise(scope,file.path(dnmt_raw,"comparison_scope.tsv"))

# 3. Cross-check denominators against the separate library support
# table. In the logged-pair route the released prefix included the
# complete original site counts independently of raw coverage.
external <- read.delim(file.path(dnmt_raw,"logged_overlap.tsv")) %>%
  group_by(sample,filter) %>% summarize(deposited=sum(geo),.groups="drop")
overlap <- inner_join(overlap,external,by=c("sample","filter"),relationship="one-to-one")
stopifnot(all(overlap$deposited==overlap$geo),all(overlap$agree<=overlap$unit_both))
overlap <- overlap %>% mutate(agreement=agree/unit_both) %>% select(-deposited)
impact$screen <- as.integer(impact$screen)
support$screen <- as.integer(support$screen)
keys <- c("filter","group","screen","sample")
after <- support %>% filter(mode=="observed") %>% select(all_of(keys),dyads,n)
before <- after %>% filter(filter=="none") %>% select(-filter)
population <- inner_join(impact,after,by=keys,relationship="one-to-one") %>%
     left_join(before,by=setdiff(keys,"filter"),relationship="many-to-one",suffix=c("","_before"))
stopifnot(nrow(population)==nrow(impact),all(population$starting_dyads==population$dyads_before),
          all(population$absent==population$dyads_before-population$dyads),
          all(population$removed_calls==population$n_before-population$n),
          all(population$remaining_calls==population$n),all(impact$absent<=impact$touched))
impact$bound_pp <- 100*impact$touched/impact$starting_dyads
bounds <- impact %>% group_by(filter,group,screen) %>% summarize(
       conservative_shift=sum(bound_pp)/2,libraries=n(),.groups="drop")
stopifnot(all(bounds$libraries==4L))
print(filter(bounds,group=="gain"))
write_precise(overlap,file.path(dnmt_raw,"release_overlap.tsv"))
write_precise(impact,file.path(dnmt_raw,"filter_impact.tsv"))
write_precise(bounds,file.path(dnmt_raw,"bounds_by_screen.tsv"))

# 4. Recompute the genotype point from the four individual library
# estimates only. Subtract the unfiltered contrast independently for
# every reported filter. No deleted or missing read is recreated.
terms <- effects %>% filter(filter %in% names(cutoffs),sample %in% dnmt_names[1:4]) %>%
    group_by(filter,mode,group,metric) %>% filter(n_distinct(sample)==4L) %>%
    summarize(control=mean(value[sample %in% dnmt_names[1:2]]),
              deletion=mean(value[sample %in% dnmt_names[3:4]]),.groups="drop") %>%
    mutate(difference=deletion-control) %>%
    tidyr::pivot_longer(c("control","deletion","difference"),names_to="sample",values_to="value")
id <- c("mode","group","metric","sample")
baseline <- terms %>% filter(filter=="none") %>% select(-filter) %>% rename(previous=value)
change <- terms %>% filter(filter!="none") %>% inner_join(baseline,by=id,relationship="many-to-one") %>%
    mutate(filter=paste0(filter,"_minus_none"),value=value-previous) %>% select(-previous)
result <- bind_rows(terms,change)
print(filter(result,mode=="observed",group=="gain",metric=="T",sample=="difference"))
write_precise(result,file.path(dnmt_raw,"derived_contrasts.tsv"))
cat(nrow(result),"contrasts from",if (has_all) "complete call sets" else "supplied library estimates",
    "saved in",dnmt_raw,"\n")
