# From research/R run   Rscript verification/rna/check_16mn_draws.R
# replay_16mn.py reconstructs two distinct historical PCG64 streams.
source("verification/rna/check_table.R")
out <- "16_external_rna/stages"
ref <- "verification/rna/reference_16mn"
checks <- list()
for (stage in c("implementation_check","fans_provisional","fans_confirmed","TRAP_KD")) {
  for (measure in if (stage == "TRAP_KD") "exon" else c("exon","body","introns")) {
    for (task in c("","_directional_enrichment")) {
      suffix <- paste0(measure,task,"_draws.tsv")
      label <- paste(stage,suffix,sep = "_")
      regenerated <- read_check(file.path(out,stage,paste0("full_",suffix)))
      recorded <- read_check(file.path(ref,label))
      checks[[label]] <- compare_sheet(regenerated[names(recorded)],recorded,label,atol = 0,rtol = 0)
    }
  }
}
d <- do.call(rbind,checks)
cat(sum(d$rows[d$field == "draws_sha256"]),"complete sets of 1,000 draws\n")
write_checks(d,"verification/rna/16mn_draws.tsv")
