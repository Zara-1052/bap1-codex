# 59_cerebellar_dnmt/cerebellar_profiles.R
# Fixed library and group order for the sparse Gabel series. Ages
# refer to external controls, not to additional deletion libraries.
source("56_gabel/gabel_samples.R")
source("45_acquisition/genomic_intervals.R")
dnmt_tables <- "59_cerebellar_dnmt/tables"
dnmt_chromosomes <- "59_cerebellar_dnmt/chromosomes"
dnmt_names <- gabel_labels[1:5]
dnmt_groups <- c("all","gain","stable","loss","gain_KR","gain_Aclow","gain_neither_noac","loss_Aclow")
dnmt_terms <- c("offset","A","B","TM","D1","A21","TM21")
dnmt_contrasts <- rbind(c("gain","stable"),c("gain","loss"),c("gain_KR","stable"),
  c("gain_Aclow","stable"),c("gain_KR","gain_Aclow"),c("gain_KR","gain_neither_noac"),
  c("gain_Aclow","gain_neither_noac"),c("gain_Aclow","loss_Aclow"))
dnmt_panel <- function(chr) readRDS(file.path(dnmt_chromosomes,paste0(chr,".rds")))
dnmt_scores <- function() {
  scores <- read.delim(file.path(dnmt_tables,"scores.tsv.gz"))
  stopifnot(identical(scores$code,0:4095))
  scores
}
dnmt_matrix <- function(data,scores) {
  x <- cbind(1,as.matrix(scores[data$code+1L,c("A","B","TM","D1")]),
              as.matrix(scores[data$near+1L,c("A","TM")]))
  dimnames(x) <- list(NULL,dnmt_terms)
  x
}

# The two marks higher define KR. Aclow denotes lower acetylation.
# Exclude overlapping sets from both. The neither group requires no
# higher K4, no higher RING1B and no lower acetylation.
dnmt_masks <- function(panel,screen) {
  masks <- panel$masks
  arm <- function(name) masks[[paste0(name,screen)]]
  result <- list(all=masks$all00,gain=arm("gain"),stable=arm("stable"),loss=arm("loss"),
      gain_KR=arm("gain_both") & !arm("gain_ac_loss"),
      gain_Aclow=arm("gain_ac_loss") & !arm("gain_both"),
      gain_neither_noac=arm("gain_neither") & !arm("gain_ac_loss"),
      loss_Aclow=arm("loss_ac_loss") & !arm("loss_both"))
  stopifnot(identical(names(result),dnmt_groups),all(lengths(result)==nrow(panel$windows)),
            all(rowSums(do.call(cbind,result[5:7]))<=1L))
  result
}
# A dyad can belong to multiple groups. The eight bits in a column
# encode the memberships under one of the four age screens.
dnmt_member <- function(tags,group,screen) {
  bit <- bitwShiftL(1L,match(group,dnmt_groups)-1L)
  bitwAnd(tags[,screen],bit)>0L
}
