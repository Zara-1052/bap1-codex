# From research/R run   Rscript verification/rna/check_18efg.R
source("verification/rna/local_checks.R")
group <- c("early","late","group","subset")
key <- c(group,"normalization","metric")
checks <- rbind(local_sheet("sample_normalization.tsv"),local_sheet("tile_normalization.tsv"),
  local_sheet("tss_controls.tsv",c("abundance","region","sample")),
  local_sheet("tss_control_sites.tsv","site_id"),
  local_sheet("tss_control_summary.tsv",c("abundance","subset")),
  compare_sheet("18_local_rna/historical/effects.tsv.gz",file.path(ref,"effects.tsv.gz"),"effects.tsv.gz",key,signed = c("effect","lo","hi")),local_sheet("libraries.tsv.gz",c(key,"sample")),
  local_sheet("summit_norm_sensitivity.tsv",key),
  local_sheet("per_site.tsv.gz"),local_sheet("detection.tsv",group))
write_checks(checks,file.path(v,"18efg.tsv"))
