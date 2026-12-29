# 53_sequence/section_53w_external_effects.R
# Which sequence preferences follow a perturbation in the external data?
# Unit: an estimated percentage or slope within a common genomic support.
# Inputs: 53v per-chromosome moments and 53s He components.
# Outputs: 53_sequence/tables/published_{effects,observed,support}.tsv.gz, published_unsupported.tsv
# and published_endpoint_*.tsv.gz. Working directory: research/R
# Rscript 53_sequence/section_53w_external_effects.R

suppressPackageStartupMessages(library(dplyr))
source("53_sequence/external_effects.R")
tables <- "53_sequence/tables"
data.table::setDTthreads(1L)
reference <- read_moment_panel("published")

# 1. Start with the cortical comparison at P39. Individual observations
# keep the library order in 46g. Two WT and two cKO libraries supply the
# older contrast. The six early controls must not be combined with them.
one <- reference$sets[["li primary both all"]]
example <- omit_chromosomes(reference,one)
print(example$prefix)
estimates <- coefficient_array(example)
print(estimates["common A",1:4,1,1])
value <- report_public(example$prefix,estimates)
print(filter(value$effects,feature=="A",model=="common") %>% select(effect,outcome,value,lo,hi))

# 2. Include the distinct restrictions on depth, tissue and assembly.
# Chromosome intervals condition on the published samples. Each
# technical duplicate belongs to its source animal.
results <- analyze_panel(reference,pools=NULL)
save_estimates(results,"published")
print(results$unsupported)
print(results$effects %>% filter(group=="all",version=="primary",model=="common",
            feature %in% c("A","TM"),effect %in% c("Gu_a1","Li39","PC_effect","He7"),
            outcome %in% c("H","total")) %>%
          select(source,spec,feature,effect,outcome,value,lo,hi,tiles_min) %>% head(28))

# 3. The exact same published measurements are used in the alternative
# retaining the last GTF base. Inspect membership before comparing
# primary and sensitivity estimates on their shared model keys.
extended <- analyze_panel(read_moment_panel("published_ends"),pools=NULL)
extended$effects$group <- sub("_restored$","",extended$effects$group)
key <- c(identity_terms,"model","feature","effect","outcome")
old <- filter(results$effects,group %in% c("P20_low","P20_high"))
both <- inner_join(old,extended$effects,by=key,suffix=c("_old","_new"),relationship="one-to-one") %>%
    mutate(change=value_new-value_old,sign_change=sign(value_new)!=sign(value_old),
           interval_change=(lo_new>0)!=(lo_old>0) | (hi_new<0)!=(hi_old<0))
unshared <- bind_rows(before=anti_join(old,extended$effects,by=key),
                      after=anti_join(extended$effects,old,by=key),.id="definition")
print(both %>% group_by(source) %>% summarise(n=n(),signs=sum(sign_change),
            intervals=sum(interval_change),largest=max(abs(change))))
write_precise(both,file.path(tables,"published_endpoint_effects.tsv.gz"))
write_precise(unshared,file.path(tables,"published_endpoint_unshared.tsv.gz"))
cat(nrow(both),"comparisons and",nrow(unshared),"unshared results in",tables,"\n")
