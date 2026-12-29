# shared/older_dyads.R
# Project the mm9 CpG index through the reciprocal two-base mapping from
# chapter 46. Original positions that are not CG in both genomes are omitted.
read_dyad_map <- function(chr) readRDS(file.path("46_ring_dna/maps",paste0(chr,".rds")))

# For a one-based Bismark call, find the last zero-based reference C
# strictly before that number. An offset of one indicates the plus call.
# An offset of two indicates the complementary strand at the same dyad.
bismark_index <- function(pos,mm9) {
  j <- findInterval(pos,mm9,left.open=TRUE)
  offset <- pos-mm9[pmax(j,1L)]
  valid <- j>0L & (offset==1L | offset==2L)
  list(i=j,offset=offset,valid=valid)
}
