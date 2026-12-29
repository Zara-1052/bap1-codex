# Rscript verification/chromatin/check_near.R from research/R.
# Every 50 bp integrated track value used by 20f and each zero-based
# anchor index must match after restoring the chapter 41 and 42 inputs.
source("verification/chromatin/compare_tables.R")
source("shared/formats.R")
source("20_fragments/site_inputs.R")
registered <- fread("02_chromatin_signals/tables/chromatin_tracks.tsv")
chosen <- registered[role=="primary" & (mark=="ac" & stage %in% c("P12","adult") |
                                       mark=="atac" & stage=="adult")]
stopifnot(nrow(chosen)==30L)
for (panel in c("frank","lineage")) {
  rebuilt <- near_table(panel,chosen$track,"rebuilt")
  supplied <- near_table(panel,chosen$track,"retained")
  stopifnot(all(rebuilt$index_anchor==supplied$index_anchor))
  compare_tables(paste0("20f_rebuilt_",panel),rebuilt,supplied,"index_anchor",chosen$track)
}
