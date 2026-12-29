# 29_within_rna/section_29r03_pair_totals.R
# Which intronic pairs are lost when we require a common chromatin block?
# Unit    A tenth-by-block label, then an original tenth or a 25 kb block.
# Inputs  29r01 annotation, 29r02 counts and 17b previous unsplit matrices.
# Outputs 29_within_rna/tables/within_rna_validation.tsv, four block count
#         matrices, boundary losses and unchanged-decile checks.
# From research/R in mariner_env run
# Rscript 29_within_rna/section_29r03_pair_totals.R

library(data.table)
setDTthreads(1L)
source("29_coding/gene_regions.R")
out <- "29_within_rna/tables"
pair_dir <- "29_within_rna/pairs"
earlier <- "17_introns/tables"
units <- fread(file.path(out,"within_rna_units.tsv.gz"))
blocks <- fread(file.path(out,"within_rna_blocks.tsv.gz"))
samples <- fread(file.path(earlier,"intron_pairs_depth.tsv"))
fields <- c("sense","opposite","no_clip_or_insertion","overlap")
segmentation <- fingerprint(file.path(out,"within.saf"))

# 29r03.1  Collect all 14 libraries in biological order ----
# Confirm that the raw counts were made on the same new boundaries.
# The caller outputs labels in SAF order. Reindex by the complete
# label before collecting pieces of one tenth or one measured block.
labels <- samples$sample
receipts <- rbindlist(lapply(labels,function(name)
    fread(file.path(pair_dir,paste0(name,"_depth.tsv")))))
stopifnot(identical(receipts$sample,labels),nrow(receipts)==14L,
          all(receipts$segmentation==segmentation),all(receipts$old_assigned==samples$assigned))
measurements <- list()
for (i in seq_along(labels)) {
  path <- file.path(pair_dir,paste0(labels[i],".tsv"))
  stopifnot(fingerprint(path)==receipts$sha[i])
  x <- fread(path)
  stopifnot(!anyDuplicated(x$GeneID),setequal(x$GeneID,units$label),
            sum(x$sense+x$opposite)==receipts$assigned[i])
  measurements[[labels[i]]] <- x[match(units$label,GeneID),..fields]
}
print(cbind(units[1:4],measurements[[1L]][1:4]))

# 29r03.2  Return to the original tenths before isolating target blocks ----
# Additional boundaries can only remove pairs. Every intact tenth
# must give exactly its earlier count, including zeros. A missing
# alignment block, clipping flag or insertion would violate this test.
intact <- units[unchanged==TRUE,decile_id]
stopifnot(!anyDuplicated(intact))
losses <- checks <- matrices <- list()
for (label in fields) {
  observed <- as.data.table(lapply(measurements,"[[",label))
  stopifnot(min(as.matrix(observed))>=0,identical(names(observed),labels))
  previous <- fread(file.path(earlier,paste0("intron_pairs_",label,".tsv.gz")))
  totals <- rowsum(as.matrix(observed),units$decile_id,reorder=FALSE)
  stopifnot(setequal(rownames(totals),previous$GeneID),!anyDuplicated(previous$GeneID))
  old <- as.matrix(previous[match(rownames(totals),GeneID),..labels])
  delta <- old-totals
  intact_rows <- rownames(totals) %in% intact
  bad <- which(delta<0 | (delta>0 & intact_rows),arr.ind=TRUE)
  if (nrow(bad)) {
    print(head(data.table(tenth=rownames(totals)[bad[,1L]],sample=labels[bad[,2L]],
                           previous=old[bad],split=totals[bad])))
    stop("Unexpected ",label," count after splitting")
  }
  changed <- which(rowSums(delta)>0L)
  losses[[label]] <- cbind(data.table(decile_id=rownames(totals)[changed]),
                            as.data.table(delta[changed,,drop=FALSE]))
  checks[[label]] <- data.table(sample=labels,n_deciles=nrow(totals),n_intact=sum(intact_rows),
    before=colSums(old),after=colSums(totals),removed=colSums(delta),affected=colSums(delta>0L))

  # 29r03.3  Retain even blocks lacking any usable intron ----
  # Labels with block -1 have served the conservation check. Only
  # measured blocks enter the positional comparison in 29r04.
  selected <- units$block>=0L
  by_block <- rowsum(as.matrix(observed[selected]),units$block[selected],reorder=FALSE)
  ix <- match(as.integer(rownames(by_block)),blocks$block)
  stopifnot(!anyNA(ix),!anyDuplicated(ix))
  block_counts <- matrix(0L,nrow(blocks),length(labels),dimnames=list(NULL,labels))
  block_counts[ix,] <- by_block
  stopifnot(all(block_counts[blocks$intron_bp==0L,,drop=FALSE]==0L))
  matrices[[label]] <- block_counts
  result <- cbind(blocks[,.(id,block,intron_bp)],as.data.table(block_counts))
  write_precise(result,file.path(out,paste0("within_rna_",label,".tsv.gz")))
}
stopifnot(all(matrices$no_clip_or_insertion<=matrices$sense))
receipts[,measurements:=length(intact)*length(fields)]
receipts[,assigned_blocks:=colSums(matrices$sense)]
receipts[,opposite:=colSums(matrices$opposite)]
receipts[,unclipped:=colSums(matrices$no_clip_or_insertion)]
receipts[,n_deciles:=uniqueN(units$decile_id)]
receipts[,n_intact:=length(intact)]
summary <- rbindlist(checks,idcol="outcome")
print(summary[,.(old=sum(before),new=sum(after),removed=sum(removed)),by=outcome])
print(receipts[,.(sample,assigned_blocks,opposite,unclipped)])
write_precise(receipts,file.path(out,"within_rna_validation.tsv"))
write_precise(summary,file.path(out,"boundary_losses.tsv"))
write_precise(rbindlist(losses,idcol="outcome"),file.path(out,"affected_tenths.tsv.gz"))
cat("Saved",sum(receipts$measurements),"unchanged-tenth comparisons and all block counts in",out,"\n")
