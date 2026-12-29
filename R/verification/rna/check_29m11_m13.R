# Rscript verification/rna/check_29m11_m13.R
# The 'all' stage uses new private replays of the original UB extension.
# The same arm weights and peaks serve both measurements.
source("verification/rna/marker_checks.R")
source("29_marker/part_distribution.R")
sites <- fread(file.path(markers,"marker_parts_sites.tsv.gz"),na.strings="NA")
whole <- fread(file.path(markers,"marker_recovered.tsv.gz"),na.strings="NA")
checks <- designs <- samples <- measured_draws <- list()
for (stage in c("initial","all")) {
  folder <- if (stage=="all") extension else markers
  branch <- if (stage=="all") "extension" else "parts_2"
  ref <- if (stage=="all") file.path(replay,branch) else panel_source
  for (suffix in c("groups.tsv","coverage.tsv","support.tsv","unsupported.tsv",
                   "weights.tsv.gz","libraries.tsv.gz","effects.tsv")) {
    source_name <- paste0("marker_parts_",stage,"_",suffix)
    observed <- if (suffix %in% c("libraries.tsv.gz","effects.tsv")) file.path(folder,source_name) else
      file.path(markers,paste0("marker_parts_initial_",suffix))
    checks[[source_name]] <- marker_check(observed,file.path(ref,source_name),stage)
  }
  for (suffix in c("levels.tsv","contrasts.tsv","membership.tsv","examples.tsv","sites.tsv.gz")) {
    name <- paste0("marker_mass_",stage,"_",suffix)
    checks[[name]] <- marker_check(file.path(folder,name),file.path(ref,name),stage)
  }
  sample_designs <- readRDS(file.path(folder,"position_designs.rds"))
  for (x in sample_designs) samples[[length(samples)+1L]] <- check_library_design(x,"design",branch)
  # Match every ordered chromosome request, including the 18 earlier
  # whole-span calls in the composite extension replay.
  members <- list()
  j <- 0L
  if (stage=="all") {
    for (arms in response_pairs) for (panel in c("all","unique_coding")) for (rule in c("raw","context","start")) {
      selected <- whole_selection(whole,arms,panel,rule)
      members[[length(members)+1L]] <- draw_membership(whole$chrom[selected$rows])
    }
    j <- 18L
  }
  for (arms in response_pairs) for (rule in c("raw","position","one_coding")) {
    j <- j+1L
    choice <- part_selection(sites,arms,rule)
    designs[[length(designs)+1L]] <- check_design(choice,j,branch)
    members[[length(members)+1L]] <- draw_membership(sites$chrom[choice$rows])
  }
  data <- fread(file.path(folder,paste0("marker_mass_",stage,"_sites.tsv.gz")),na.strings="NA")
  sets <- position_sets(data)
  labels <- c("me1","adult","ac","k4",if (stage=="all") "ub")
  for (tag in labels) for (gt in c("ctrl","mut")) for (label in names(sets)) {
    positions <- if (label %in% c("all","missing")) "whole" else areas
    for (pos in positions) for (tail_name in c("gain","loss")) {
      use <- sets[[label]] & data$class %in% c(tail_name,"other")
      members[[length(members)+1L]] <- draw_membership(data$chrom[use])
    }
  }
  measured_draws[[branch]] <- check_draws(members,branch)
}
model <- rbindlist(designs)
libraries <- rbindlist(samples)
fwrite(model,"verification/rna/29m11_matrices.tsv",sep="\t")
fwrite(libraries,"verification/rna/29m12_matrices.tsv",sep="\t")
stopifnot(!any(model$outside>0),!any(libraries$changed>0))
write_checks(do.call(rbind,unname(measured_draws)),"verification/rna/29m11_draws.tsv")
write_checks(do.call(rbind,unname(checks)),"verification/rna/29m11_m13.tsv")
