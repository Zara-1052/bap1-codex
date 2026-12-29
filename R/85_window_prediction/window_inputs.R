# 85_window_prediction/window_inputs.R
# The context study returns to every developmental window, including
# the many that do not meet either adult marker rule.
source("80_discordance/chromatin_profiles.R")
source("82_spatial_matches/response_design.R")
window_root <- "85_window_prediction"
window_tables <- file.path(window_root,"tables")
window_fits <- file.path(window_root,"predictions")
dna_bands <- c("core","mid","outer")
chromatin_bands <- c("center1k","outer")
study_inputs <- function() readRDS(file.path(window_tables,"context_input.rds"))
# All columns supplied by 45ae are carried into the review table.
# An explicit smaller list determines what each model can see.
history_fields <- c("chrom","start","end","n","nref","gc","visible","exon_bp","coding_body_bp","repeats_bp",
   "distal","log_tss","log_cgi","flag_k4","flag_ac_loss","flag_both","flag_ring","flag_atac",
   "gain11","gain12","gain21","gain22","d4","d8","d14","P7","P60","k4_12_ref","ac12_d","k27_12_d","ub12_d",
   "cre_P07_diff","cre_P14_diff","cre_P63_mature","P13_pc","P13_pc_d","adult_pc","adult_pc_d",
   "cov_log","cov_change","log_n","log_nref")
context_marks <- function() {
  m <- band_libraries()
  m[m$main & !m$mark %in% c("gst","k36me3"), ]
}
# Return the per-kb signal for counts, or the original mean track
# height. Repeated measurements within genotype have equal weight.
context_signal <- function(sites,m) {
  raw <- lapply(m$name,function(name) {
    scores <- load_band_counts(name)$values
    stopifnot(identical(colnames(scores),all_bands))
    scores[sites$row+1L,c("outer","center1k"),drop=FALSE]
  })
  result <- list()
  for (zone in c("outer","center1k")) {
    kb <- if (zone=="outer") 19 else 1
    v <- lapply(seq_len(nrow(m)),function(i) {
      x <- as.numeric(raw[[i]][,zone])
      if (m$kind[i]=="count") x*(1e6/m$lib[i]/kb) else x
    })
    level <- function(gt) {
      cohort <- v[m$gt==gt]
      log_values(.25+Reduce("+",cohort)/length(cohort))
    }
    ctrl <- level("ctrl")
    mut <- level("mut")
    prefix <- paste(zone,m$arm[1],sep="_")
    result[[paste0(prefix,"_C")]] <- ctrl
    result[[paste0(prefix,"_D")]] <- mut-ctrl
  }
  result
}
