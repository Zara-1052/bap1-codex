# 65_gst_exposure/section_65ge05_joint_odds.R
# How much does "nearest GST gain" depend on ranking, eligibility and locus agreement?
# Unit    A gene in each specified comparison of binary adult outcomes.
# Inputs  65ge03–04 complete and aligned gene tables.
# Outputs 65_gst_exposure/tables/{eligibility_joint.tsv,odds_members.tsv.gz}.
# From research/R run
# Rscript 65_gst_exposure/section_65ge05_joint_odds.R

source("65_gst_exposure/local_inputs.R")
d <- read_local("all_symbols.rds")
clean <- read_local("eligibility_analyzed.tsv.gz")
sets <- list("all joint symbols"=d,"coordinate concordant"=subset(d,aligned),
            "no TSS ties"=subset(d,aligned & n_tied==1L),"clean autosomal"=clean)
tests <- data.frame(first=c("GST_nearest_gain","GST_by_position","GST_any_gain",
                            "is_neuronal","is_neuronal","is_neuronal"),
                   second=c(rep("cg_coordination",4),"GST_nearest_gain","GST_by_position"))

# 1. Show the exact four cells and use a two-sided fixed-margin
# interval. The ordinary Fisher interval does not reflect shared pools
# or genomic dependence. Keep these historical DNA q values fixed.
odds <- function(d,first,second,population) {
  x <- d[[first]]
  y <- d[[second]]
  stopifnot(is.logical(x),is.logical(y),!anyNA(x),!anyNA(y))
  counts <- c(sum(x & y),sum(x & !y),sum(!x & y),sum(!x & !y))
  values <- gst_odds(counts[1],counts[2],counts[3],counts[4])
  data.frame(population,first,second,both=counts[1],only_first=counts[2],
      only_second=counts[3],neither=counts[4],conditional_odds=values$OR,
      exact_lo=values$CI_low,exact_hi=values$CI_high,fisher_p=values$fisher_p)
}
print(odds(d,"GST_nearest_gain","cg_coordination","all joint symbols"))
print(odds(d,"GST_by_position","cg_coordination","all joint symbols"))

# 2. Repeat the two rankings and the any-gain rule in each population.
# Dropping every tie changes both the population and the number of
# possible gains. It answers a different question from breaking ties.
summaries <- membership <- list()
for (population in names(sets)) {
  members <- sets[[population]]
  membership[[population]] <- data.frame(population,members[c("gene","cg_coordination",
         "GST_nearest_gain","GST_by_position","GST_any_gain","is_neuronal")])
  for (i in seq_len(nrow(tests))) {
    outcome <- tests[i,]
    summaries[[paste(population,i)]] <- odds(members,outcome$first,outcome$second,population)
  }
}
results <- do.call(rbind,summaries)
print(subset(results,second=="cg_coordination" & first!="is_neuronal"))
write_precise(results,file.path(local_tables,"eligibility_joint.tsv"))
write_precise(do.call(rbind,membership),file.path(local_tables,"odds_members.tsv.gz"))
cat("Saved",nrow(results),"conditional estimates with their contributing genes in",local_tables,"\n")
