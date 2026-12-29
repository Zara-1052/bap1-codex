# 68_pairs/section_68nd04_recurrence.R
# How often does a lower H level coincide with a higher H share?
# Unit: percentage of strong, jointly covered dyads per screen and depth definition.
# Inputs: 68nd03 counts of signs on the same site and across mice.
# Outputs: tables/cooccurrence.tsv.gz and cooccurrence_counts.tsv.
# Working directory: research/R
# Rscript 68_pairs/section_68nd04_recurrence.R

suppressPackageStartupMessages(library(dplyr))
source("68_pairs/joint_signs.R")
raw <- data.table::fread(file.path(pair_tables,"cooccurrence_chrom.tsv.gz"),data.table=FALSE,
                         colClasses=c(split="character"))
keys <- c("group","score","min_mod")
counts <- names(raw)[-(1:5)]
stopifnot(!anyDuplicated(raw[c(keys,"split","chrom")]))

# 1. A score difference alone is insufficient. Require positive T
# on every side before comparing shares. Include equalities in the
# denominator, even when neither direction wins.
totals <- raw %>% group_by(group,score,min_mod,split) %>%
  summarise(across(all_of(counts),sum),.groups="drop")
first <- totals %>% filter(group=="loss",score=="TM",split=="11") %>%
  select(min_mod,strong,n,tiles,both_H_lower_S_higher,both_H_higher_S_lower)
print(first)
write_precise(totals,file.path(pair_tables,"cooccurrence_counts.tsv"))

# 2. Subtract opposite directions at the same dyads before the
# omission interval. This retains all ties and the shared denominator.
by_group <- split(raw,interaction(raw[keys],drop=TRUE))
rows <- lapply(by_group,function(x) {
  arms <- split(x,x$split)
  stopifnot(identical(names(arms),"00") || identical(names(arms),age_screens))
  sizes <- vapply(arms,function(a) sum(a$n),0)
  each <- lapply(arms,function(a) {
    stopifnot(nrow(a)==19,setequal(a$chrom,autosomes))
    v <- jack_totals(fill_autosomes(a,counts))
    stopifnot(min(v[,"n"])>0)
    frequency <- 100*v[,counts[-(1:3)]]/v[,"n"]
    gap <- sapply(c(rownames(sample_pairs),"both"),function(label) {
      frequency[,paste0(label,"_H_lower_S_higher")]-frequency[,paste0(label,"_H_higher_S_lower")]
    })
    colnames(gap) <- paste0(colnames(gap),"_direction_difference")
    cbind(frequency,gap)
  })
  metric <- colnames(each[[1]])
  data.frame(x[rep(1,length(metric)),keys],metric,dyads_min=min(sizes),dyads_max=max(sizes),
        summarize_screens(each),row.names=NULL)
})
results <- bind_rows(rows)
print(filter(results,group=="loss",metric=="both_direction_difference"))
write_precise(results,file.path(pair_tables,"cooccurrence.tsv.gz"))
cat("Saved",nrow(results),"recurrence summaries in",pair_tables,"\n")
