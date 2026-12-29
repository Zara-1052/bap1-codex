# Rscript verification/rna/check_29m05_design.R
source("verification/rna/marker_checks.R")
source("29_marker/marker_balance.R")
designs <- samples <- selected <- list()
for (historical in c(TRUE,FALSE)) {
  d <- fread(file.path(markers,if (historical) "marker_harmonized.tsv.gz" else "marker_recovered.tsv.gz"),
             na.strings="NA")
  failed <- fread(if (historical) file.path(former,"marker_calls_unsupported.tsv") else
                                      file.path(markers,"marker_checked_calls_unsupported.tsv"))
  versions <- if (historical) c("former_2","former_ub") else c("current_2","extension")
  for (branch in versions) {
    records <- fread(file.path(replay,branch,"fits.tsv"))
    ordered <- list()
    j <- 0L
    for (arms in response_pairs) for (panel in c("all","unique_coding")) for (rule in c("raw","context","start")) {
      j <- j+1L
      choice <- whole_selection(d,arms,panel,rule,historical)
      designs[[length(designs)+1L]] <- check_design(choice,j,branch)
      unsupported <- nrow(failed[first==arms[1L] & other==arms[2L] & population==panel & method==rule])==1L
      stopifnot(unsupported==isFALSE(records$converged[j]))
      if (!unsupported) ordered[[length(ordered)+1L]] <- draw_membership(d$chrom[choice$rows])
    }
    if (branch=="extension") {
      # The same invocation then continued into parts and distribution,
      # checked by 29m11–13. Here check the initial 18 draws only.
      original <- read_check(file.path(replay,branch,"ordered_chromosomes.tsv"))
      selected[[branch]] <- compare_sheet(as.data.frame(rbindlist(ordered)),head(original,18L),branch,atol=0,rtol=0)
    } else selected[[branch]] <- check_draws(ordered,branch)
    folder <- if (branch %in% c("extension","former_ub")) extension else markers
    profiles <- readRDS(file.path(folder,"whole_profiles.rds"))
    for (profile in profiles) samples[[length(samples)+1L]] <- check_library_design(profile$model$x,"sample_design",branch)
  }
}
design <- rbindlist(designs)
libraries <- rbindlist(samples)
fwrite(design,"verification/rna/29m05_matrices.tsv",sep="\t")
fwrite(libraries,"verification/rna/29m08_matrices.tsv",sep="\t")
write_checks(do.call(rbind,unname(selected)),"verification/rna/29m05_draws.tsv")
print(design[,.(models=.N,max_diff=max(largest),outside=sum(outside)),by=branch])
stopifnot(!any(design$outside>0),!any(libraries$changed>0))
