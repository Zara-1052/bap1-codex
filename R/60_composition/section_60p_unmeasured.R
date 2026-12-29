# 60_composition/section_60p_unmeasured.R
# What if the reference omits early states or other sources of DNA?
# Unit    Two laboratory compositions constrained across one or more panel sets
# Inputs  60h,k2,l2 reference matrices and P12 bulk profiles
# Outputs 60_composition/tables/{early_tolerance,missing_fraction_sum,missing_fraction_mod}.tsv
# From research/R in mariner_env run   Rscript 60_composition/section_60p_unmeasured.R

suppressPackageStartupMessages(library(dplyr))
source("60_composition/unmeasured_sources.R")
out <- "60_composition/tables"
groups <- list(ATAC = atac_targets,development = frank_targets,regional = regional_targets,
               core_panels = c(atac_targets,frank_targets,regional_targets),all = all_targets)
samples <- mixture_data(mixture_tables("sum"))
early_marker <- tsv_decimal(file.path(out,"P12_marker_profiles.tsv"))
early_target <- tsv_decimal(file.path(out,"P12_target_profiles.tsv"))

# 60p.1  Let bulk early control or both early profiles contribute
# The P12 means are measured bulk tissues. A missing immature granule
# population need not resemble either aggregate.
add_early <- function(s,terms) {
  s$classes <- c(s$classes,terms)
  marker <- early_marker[match(s$lab_marker$panel,early_marker$panel),terms,drop = FALSE]
  target <- early_target[match(s$lab_target$panel,early_target$panel),terms,drop = FALSE]
  s$markers <- cbind(s$markers,as.matrix(marker))
  s$targets <- cbind(s$targets,as.matrix(target))
  s
}
alternatives <- list(no_extra = character(),WT_P12 = "early_control",both_P12 = c("early_control","early_mutant"))
records <- list()
for (version in names(alternatives)) {
  added <- alternatives[[version]]
  s <- if (length(added)) add_early(samples,added) else samples
  for (group in names(groups)) {
    panels <- groups[[group]]
    for (offset in c(0,1,5,100)) {
      fit <- mixture_limit(s,panels,offset = offset)
      best <- mixture_limit(s,panels,offset = offset,goal = "site_error")
      row <- data.frame(extra = version,targets = group,offset_limit = offset,possible = !is.null(fit),
         min_extra = best$residual_allowed,best_tv = best$tv,inferred_offset = best$offset,
         as.list(best$predicted[panels]),row.names = NULL)
      for (term in added) {
        row[[paste0("ctrl_",term)]] <- best$ctrl[[term]]
        row[[paste0("mut_",term)]] <- best$mut[[term]]
      }
      records[[length(records)+1L]] <- row
    }
  }
}
early <- bind_rows(records)
print(filter(early,targets == "ATAC",offset_limit == 1) %>% select(extra,possible,min_extra,best_tv))
readr::write_tsv(early,file.path(out,"early_tolerance.tsv"),num_threads = 1)

# 60p.2  Remove all restrictions on the missing component's profile
# Minimize the larger of the two missing fractions. Independent unknown
# levels across overlapping loci make this a deliberately permissive bound.
for (kind in c("sum","mod")) {
  s <- mixture_data(mixture_tables(kind))
  rows <- list()
  for (name in names(groups)) {
    for (extra in c(NA,0,1,2,3,5)) {
      c <- constraints_for(s,groups[[name]],extra)
      for (limit in c(0,1,5)) {
        estimate <- least_missing(c$reference,c$observed$lo-c$slack,c$observed$hi+c$slack,limit)
        rows[[length(rows)+1L]] <- data.frame(targets = name,offset_limit = limit,marker_extra = extra,estimate)
      }
    }
  }
  result <- bind_rows(rows)
  print(filter(result,targets == "ATAC",offset_limit == 1))
  readr::write_tsv(result,file.path(out,paste0("missing_fraction_",kind,".tsv")),num_threads = 1)
  cat("Saved",nrow(result),"unknown-source bounds for",kind,"in",out,"\n")
}
