# 55_pool_review/pool_assignments.R
# Whole-pool reassignment keeps sex and batch (P12 suffix) fixed.
# The chromatin measurements never exchange labels. DNA screens,
# calibration, weights and measured outcomes follow the new labels.
source("shared/precision.R")
source("shared/stratified_overlap.R")
source("45_acquisition/trajectories.R")
pool_tables <- "55_pool_review/tables"
grid_file <- function(chr) file.path("55_pool_review/grid",paste0(chr,".rds"))
autosomes <- paste0("chr",1:19)
pairs <- c("F1","F2","M1","M2")
states <- c("total","hmc","mc","cov")
sequence_features <- c("log_n","log_nref","gc","visible","log_tss","log_cgi",
                      "exon_bp","coding_body_bp","repeats_bp")
assays <- c("k4","ring","ac","atac")
metrics <- c("P12_control","adult_control","P12_effect","adult_effect","interaction","M","H")
arms <- c("Ac","KR")
bit_matrix <- as.matrix(expand.grid(rep(list(0:1),4L))[,4:1])
bit_word <- function(x) paste(x,collapse="")
rownames(bit_matrix) <- apply(bit_matrix,1,bit_word)
colnames(bit_matrix) <- pairs
read_grid <- function() dplyr::bind_rows(lapply(autosomes,function(chr) readRDS(grid_file(chr))))

# The two columns point at assigned controls and assigned mutants in
# the 16-pool data. Use one-based indices internally. Pair slots one
# and two alternate by sex, with one pair of slots per screen.
by_pair <- function(stage,exchange) {
  stopifnot(stage %in% c("P12","adult"),length(exchange)==4L,all(exchange %in% 0:1))
  initial <- 1:4+if (stage=="adult") 8L else 0L
  result <- cbind(control=initial+4L*exchange,mutant=initial+4L*(1L-exchange))
  rownames(result) <- pairs
  result
}
slots <- function(k) c(k,k+2L)
dna_states <- function(grid) {
  x <- lapply(states,function(name) as.matrix(grid[paste0(name,0:15)]))
  names(x) <- states
  x
}
# Floor without clipping. Calibrated expectations can exceed the
# observed percentage range. Permit such bins in the strata.
chemistry_bins <- function(profiles) {
  bin <- floor(sweep(profiles,2,c(10,10,5,5),"/"))
  data.table::frankv(as.data.frame(bin),ties.method="dense")
}
# Return control levels and genotype differences in percentage points.
# The reported interaction is adult effect minus P12 effect.
measure_contrast <- function(m,early,adult,w) {
  stopifnot(abs(sum(w)-1)<1e-8,min(w)>=0)
  t <- m$total
  young <- t[,early[2]]-t[,early[1]]
  late <- t[,adult[2]]-t[,adult[1]]
  observed <- cbind(t[,early[1]],t[,adult[1]],young,late,late-young,
        m$mc[,adult[2]]-m$mc[,adult[1]],m$hmc[,adult[2]]-m$hmc[,adult[1]])
  result <- setNames(as.vector(crossprod(w,observed)),metrics)
  data.frame(retained=sum(w>0),ess=1/sum(w*w),as.list(result),check.names=FALSE)
}
