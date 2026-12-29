# 29_raw/section_29r17_complete_directions.R
# Was every site labelled consistently positive or negative tested under all eight definitions?
# Unit    a summit with eight attempted date-adjusted count and offset combinations
# Inputs  29r16 individual assignments and historically reported sign calls
# Outputs 29_raw/tables/precision/complete/ corrected sign tables and before-versus-after differences
# From research/R in mariner_env run
# Rscript 29_raw/section_29r17_complete_directions.R

library(data.table)
setDTthreads(1L)
source("29_raw/me3_states.R")
out <- file.path(raw_space,"complete")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
ages <- age_sets

# 29r17.1  Count the tested definitions before requiring a common sign ----
# The model reports a missing effect after a count-based exclusion.
# A missing value cannot provide evidence for the requested direction.
# The original minimum and maximum discarded such records silently.
for (age in ages) {
  prefix <- paste0("raw_",age,"_")
  selections <- readRDS(file.path(raw_space,paste0(prefix,"eight_definitions.rds")))
  historical <- fread(file.path(raw_space,paste0(prefix,"robust_sites.tsv.gz")),na.strings="NA")
  coverage <- selections[,.(attempts=.N,tested=sum(is.finite(logFC)),
         positive=sum(is.finite(logFC) & logFC>0),negative=sum(is.finite(logFC) & logFC<0)),by=landmark]
  stopifnot(identical(coverage$landmark,historical$landmark),all(coverage$attempts==8L))
  print(coverage[,.N,by=.(attempts,tested)])
  corrected <- copy(historical)
  corrected[,always_pos:=coverage$positive==8L]
  corrected[,always_neg:=coverage$negative==8L]
  changed <- historical$always_pos!=corrected$always_pos | historical$always_neg!=corrected$always_neg
  comparisons <- cbind(coverage,historical[,.(chrom,center,primary,new_site,old_pos=always_pos,old_neg=always_neg)],
                 corrected[,.(complete_pos=always_pos,complete_neg=always_neg)])
  print(head(comparisons[changed]))
  stopifnot(!any(changed & coverage$tested==8L),!any(corrected$always_pos & corrected$always_neg))
  write_precise(comparisons[changed],file.path(out,paste0(prefix,"direction_changes.tsv")))
  write_precise(corrected,file.path(out,paste0(prefix,"robust_sites.tsv.gz")))

  # 29r17.2  Preserve all sites in each group's denominator ----
  # The classified gain and loss flags already require a tested
  # model. Their eight-way conjunction is unchanged, as are raw
  # pair orderings calculated directly from measured counts.
  groups <- panel_groups(corrected)
  fields <- grep("^(always_|any_)",names(corrected),value=TRUE)
  summary <- rbindlist(lapply(groups,function(i) {
    cbind(data.table(n=sum(i)),corrected[i,lapply(.SD,sum),.SDcols=fields])
  }),idcol="group")
  differences <- rbindlist(lapply(groups,function(i) data.table(n=sum(i),fully_tested=sum(i & coverage$tested==8L),
     old_pos=sum(historical$always_pos[i]),complete_pos=sum(corrected$always_pos[i]),
     old_neg=sum(historical$always_neg[i]),complete_neg=sum(corrected$always_neg[i]),
     changed=sum(changed & i),gain_changes=sum(corrected$always_gain[i]!=historical$always_gain[i]),
     loss_changes=sum(corrected$always_loss[i]!=historical$always_loss[i]))),idcol="group")
  print(differences[group %in% c("active","primary","primary_new_peak")])
  write_precise(summary,file.path(out,paste0(prefix,"robust_summary.tsv")))
  write_precise(differences,file.path(out,paste0(prefix,"differences.tsv")))
}
cat("Saved complete-case directions separately in",out,"\n")
