# 60_composition/section_60o2_shared_bounds.R
# Does requiring the same positions in every reference class make the ATAC pattern feasible?
# Unit    A panel set and reference-support definition, tested jointly across its loci
# Inputs  60h,k2,l2 target means and strict intersections
# Outputs 60_composition/tables/common_joint_{sum,mod}.tsv
# From research/R in mariner_env run   Rscript 60_composition/section_60o2_shared_bounds.R

suppressPackageStartupMessages(library(dplyr))
source("60_composition/mixture_bounds.R")
out <- "60_composition/tables"
questions <- list(atac = atac_targets,frank = frank_targets,regional = regional_targets,
                  three = c(atac_targets,frank_targets,regional_targets))

# 60o2.1  Remove marker constraints entirely
# Vary the common offset from zero to effectively unrestricted (100 pp).
# Even a free common shift must be compatible with every panel contrast.
for (kind in c("sum","mod")) {
  systems <- support_series(mixture_tables(kind))
  records <- list()
  for (tag in names(systems)) {
    s <- systems[[tag]]
    for (question in names(questions)) {
      panels <- questions[[question]]
      for (cap in c(0,1,5,100)) {
        strict <- mixture_limit(s,panels,offset = cap)
        best <- mixture_limit(s,panels,offset = cap,goal = "site_error")
        stopifnot(!is.null(best))
        records[[length(records)+1L]] <- data.frame(support = tag,panel_set = question,offset_limit = cap,
           possible = !is.null(strict),tv = if (is.null(strict)) NA_real_ else strict$tv,
           slack = best$residual_allowed)
      }
    }
  }
  results <- bind_rows(records)
  print(filter(results,offset_limit == 100,panel_set == "atac"))
  readr::write_tsv(results,file.path(out,paste0("common_joint_",kind,".tsv")),num_threads = 1)
  cat("Saved",nrow(results),"joint tests for",kind,"in",out,"\n")
}
