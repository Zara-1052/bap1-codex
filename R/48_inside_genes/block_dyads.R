# 48_inside_genes/block_dyads.R
# Match only the sequenced parts that belong to a single gene. Pieces
# must be disjoint within a chromosome, but can share a parent block.
source("48_inside_genes/gene_pieces.R")
source("shared/dyad_counts.R")
source("54_tissue/tissue_dyads.R")
block_membership <- function(pieces,blocks,positions) {
  stopifnot(all(diff(positions)>0),all(pieces$start[-1]>=head(pieces$end,-1)))
  # Find the first piece ending strictly after the plus-strand C.
  piece <- findInterval(positions,pieces$end)+1L
  take <- which(piece<=nrow(pieces) & positions>=pieces$start[piece])
  parent <- match(pieces$block[ piece[take] ],blocks$block)
  stopifnot(!anyNA(parent),all(positions[take]<pieces$end[piece[take]]))
  by_piece <- site_bounds(positions,pieces$start,pieces$end)$n
  count <- as.numeric(rowsum(by_piece,match(pieces$block,blocks$block)))
  stopifnot(all(count==tabulate(parent,nrow(blocks))))
  data.frame(index=take,position=positions[take],piece=piece[take],parent=parent)
}

# An absent block gets a zero numerator and zero count. Division
# turns it into a missing measurement in the final percentage table.
block_sums <- function(values,parent,n) {
  out <- matrix(0,n,ncol(values),dimnames=list(NULL,colnames(values)))
  aggregated <- rowsum(values,parent)
  out[as.integer(rownames(aggregated)), ] <- aggregated
  out
}

# Match by position, not row number. Only the tissues comparison
# additionally requires perfectly matching mm9 and mm10 8-mer flanks.
cortex_at_blocks <- function(chr,positions,lab_reference,index) {
  li_index <- match(positions,lab_reference)
  depths <- levels <- matrix(0,length(positions),4,dimnames=list(NULL,li_samples[1:4]))
  for (id in li_samples[1:4]) {
    sample <- readRDS(file.path("46_ring_dna/li",id,paste0(chr,".rds")))[li_index, ,drop=FALSE]
    depths[,id] <- sample[,"coverage"]
    levels[,id] <- 100*sample[,"modified"]/depths[,id]
  }
  cortex <- readRDS(file.path("54_tissue/cortex",paste0(chr,".rds")))
  neurons <- readRDS(file.path("46_ring_dna/gu",paste0(chr,".rds")))
  stopifnot(identical(cortex$pos,neurons$pos),identical(colnames(cortex$milli),whole_ids),
            identical(colnames(neurons$milli),gu_samples))
  i <- match(positions,cortex$pos)
  stopifnot(!anyNA(i),!anyNA(li_index))
  sorted <- neurons$milli[i, ,drop=FALSE]/10
  whole <- cortex$milli[i, ,drop=FALSE]/10
  p39 <- rowSums(depths<5)==0L
  matching <- readRDS(file.path("53_sequence/agreement",paste0(chr,".rds")))[index]
  tissue <- matching & p39 & complete.cases(sorted) & complete.cases(whole)
  list(P39=p39,tissues=tissue,li=levels,all=cbind(levels,sorted,whole))
}
