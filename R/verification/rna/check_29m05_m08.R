# Rscript verification/rna/check_29m05_m08.R
# Full 150 bp historical and corrected 200 bp outputs. The 'all' stages
# were available in the source but absent from the original final release.
source("verification/rna/marker_checks.R")
source("29_marker/marker_balance.R")
tests <- list()
for (historical in c(TRUE,FALSE)) for (stage in c("calls","initial","all")) {
  branch <- if (historical) "former" else "current"
  replay_name <- if (stage=="all") {
    if (historical) "former_ub" else "extension"
  } else paste0(branch,"_2")
  reference <- if (stage=="all") file.path(replay,replay_name) else panel_source
  folder <- if (historical) former else if (stage=="all") extension else markers
  prefix <- if (historical) "marker_" else "marker_checked_"
  files <- c("support.tsv","unsupported.tsv","weights.tsv.gz","rates.tsv","means.tsv","examples.tsv")
  if (stage!="calls") files <- c(files,"density.tsv.gz","libraries.tsv.gz","effects.tsv")
  for (suffix in files) {
    name <- paste0(prefix,stage,"_",suffix)
    path <- file.path(folder,name)
    # Shared arm weights and per-assay densities are computed once.
    if (suffix %in% c("support.tsv","unsupported.tsv","weights.tsv.gz"))
      path <- file.path(if (historical) former else markers,paste0(prefix,"calls_",suffix))
    if (suffix=="density.tsv.gz") path <- file.path(if (stage=="all") extension else markers,
                                     paste0("marker_checked_",stage,"_density.tsv.gz"))
    tests[[name]] <- marker_check(path,file.path(reference,name),branch)
  }
}
write_checks(do.call(rbind,unname(tests)),"verification/rna/29m05_m08.tsv")
