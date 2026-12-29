# 56_pilot/pilot_assays.R
# All pilot inputs stay in genomic order. When comparing an individual
# pilot mouse with the other assay, take the opposite adult batch.
source("56_direction/age_pairs.R")
pilot_folder <- "56_pilot/tables"
pilot_chromosomes <- "56_pilot/chromosomes"
pilot_batch <- c(1L,2L,2L,1L)
pilot_pairs <- list(c(1L,4L),c(2L,3L))
pilot_base <- c("all","ub_gain","ub_other","atac_gain","atac_loss","ac_gain","ac_loss","P20_high","P20_low")
pilot_groups <- c("gain","loss","stable","gain_both","gain_neither","loss_both","loss_neither",
                 "gain_ac_loss","loss_ac_loss","gain_ac","loss_ac")
pilot_modes <- c("both_strands","paired_normal","single_adjusted","exactly_one","has_common_pair","one_each")
pilot_features <- c("offset","A","B","TM","D1","shift_A","shift_TM")
pilot_endpoints <- c("pilot","reference7","reference79","pilot_7","pilot_79","control_T","mutant_T",
       "pilot_T","depth","depth_diff","both","single_raw","single_adj7","single_adj79","shifted_coverage")
pilot_signals <- c("all","both","opposed","Astrong","TMstrong","shift")
pilot_terms <- c("signed","marginal_A","marginal_TM",pilot_features)
paired_only <- c("both_strands","has_common_pair","one_each")
external_terms <- c("reference7","reference79","pilot_7","pilot_79","single_adj7","single_adj79")
pilot_design <- function(code,shift) {
  p <- orientation_scores(0:4095)
  design <- cbind(1,p[code+1L,c("A","B","TM","D1")],p[shift+1L,c("A","TM")])
  dimnames(design) <- list(NULL,pilot_features)
  design
}
# The estimate using both observed sides is their difference. With
# only one side, subtract an external dyad mean first. Its accuracy
# then depends on that reference or on the direction of missingness.
single_strand <- function(level,depth,reference) {
  seen <- depth>0
  stopifnot(all(seen==is.finite(level)),all(is.finite(reference)))
  deviation <- level-reference
  deviation[!seen] <- 0
  difference <- 2*(deviation[,1]-deviation[,2])/rowSums(seen)
  both <- rowSums(seen)==2
  stopifnot(max(abs(difference[both]-level[both,1]+level[both,2]))<1e-8)
  difference
}
pilot_chromosome <- function(chr) readRDS(file.path(pilot_chromosomes,paste0(chr,".rds")))
