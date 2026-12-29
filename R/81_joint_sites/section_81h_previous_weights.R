# 81_joint_sites/section_81h_previous_weights.R
# What do the matched developmental windows and RING1B summits show beyond the center?
# Unit: an interval with its previous weight and held-out DNA assignment.
# Inputs: 81d selected profiles and masks, 79a sample assignments, 45a library roster.
# Outputs: 81_joint_sites/tables/matched_{assignments.tsv.gz,summary.tsv}
# Working directory: research/R
# Rscript 81_joint_sites/section_81h_previous_weights.R

suppressPackageStartupMessages(library(dplyr))
source("81_joint_sites/descriptive_profiles.R")
data.table::setDTthreads(1L)
panel <- read_panel_map()
masks <- panel_masks()
w <- assigned_weights()
jobs <- transfer_map()
pools <- read.delim("45_acquisition/tables/libraries.tsv")
offset <- setNames(pools$offset,pools$sample_id)
definitions <- list(windows=main_bands,profiles=all_bands)

# 1. Each older assignment evaluates one pair at each age. Align labels
# by full sample names. The P12 suffix and adult batch can disagree.
jobs$early <- unname(offset[jobs$P12_control])
jobs$adult <- unname(offset[jobs$adult_control])-8L
stopifnot(all(jobs$early %in% 0:3),all(jobs$adult %in% 0:3),
          all(jobs$early+4L==offset[jobs$P12_mutant]),all(jobs$adult+12L==offset[jobs$adult_mutant]))
print(jobs[c("column","early","adult","P12_control","adult_control")])
w$index <- match(w$row,panel$row)
stopifnot(!anyNA(w$index),identical(masks$row,panel$row))
first <- filter(w,assignment=="w11F",comparison=="original",group=="KR")
lost <- first[!masks$windows[first$index], ]
print(head(lost))
cat(nrow(lost),"windows excluded and",sum(lost$weight),"weight removed\n")

# 2. A profile uses only intervals complete at every band required for
# that profile. Re-normalize within the retained arm before computing
# each assignment-specific pool mean. The combined CH tracks do not
# change with the sex of the held DNA pool.
matched_change <- function(y,assignment,selected) {
  d <- selected[selected$assignment==assignment$column, ]
  measure <- pool_columns(y,assignment$early,assignment$adult)
  x <- measure[d$index, ,drop=FALSE]
  id <- paste(d$comparison,d$group)
  code <- match(id,unique(id))
  keys <- d[!duplicated(id),c("comparison","group")]
  mass <- rowsum(d$weight,code)[,1]
  normalized <- d$weight/mass[code]
  stopifnot(all(is.finite(x)),min(mass)>0,max(abs(rowsum(normalized,code)-1))<1e-10)
  mu <- rowsum(x*normalized,code)
  data.frame(keys,summarize_pools(mu),n=tabulate(code),mass,assignment=assignment$column,row.names=NULL)
}
show <- matched_change(panel_dna("core"),jobs[1, ],w[masks$windows[w$index], ])
print(select(show,comparison,group,n,mass,adult_T,adult_H,adult_share,CAC))

# 3. Retain the one observable value per assignment and pool before
# averaging. Only assignments evaluating a given pair contribute to
# its named columns. All eight contribute to the overall mean.
parts <- list()
for (mask in names(definitions)) {
  eligible <- w[masks[[mask]][w$index], ]
  for (zone in definitions[[mask]]) {
    y <- panel_dna(zone)
    stopifnot(identical(y$row,panel$row))
    per_pair <- lapply(seq_len(nrow(jobs)),function(i) matched_change(y,jobs[i, ],eligible))
    parts[[paste(mask,zone)]] <- data.frame(bind_rows(per_pair),mask,zone)
  }
}
records <- bind_rows(parts)
keys <- c("comparison","mask","group","zone")
stopifnot(all(table(do.call(paste,records[keys]))==8L))
summary <- aggregate_profiles(records,keys,"assignment")
print(summary %>% filter(mask=="windows",zone %in% c("core","mid")) %>%
      select(comparison,group,zone,n,mass,adult_T,adult_H,adult_share,CAC))
write_precise(records,file.path(joint_tables,"matched_assignments.tsv.gz"))
write_precise(summary,file.path(joint_tables,"matched_summary.tsv"))
cat(nrow(records),"arm assignments and",nrow(summary),"means in",joint_tables,"\n")
