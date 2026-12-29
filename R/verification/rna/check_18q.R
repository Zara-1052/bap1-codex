# From research/R after replay_18q.py run   Rscript verification/rna/check_18q.R
source("verification/rna/local_checks.R")
checks <- rbind(local_sheet("depth_match_samples.tsv"),
  local_sheet("summit_depth_match.tsv",c("group","metric")),
  local_sheet("tile_depth_match.tsv",c("group","metric")),
  local_sheet("illustrative_zero_count_power.tsv"),
  compare_sheet(file.path(out,"depth_checksums.tsv"),file.path(v,"reference_18q.tsv"),"draws"))
write_checks(checks,file.path(v,"18q.tsv"))
