# 29_coding/section_29c22_peak_support.R
# Which selected internal blocks overlap a called mark in either genotype?
# Unit    a retained block as the union of its unmasked half-open pieces
# Inputs  29c08 block pieces, 29c15 positions, 29c17 weights and the matched-threshold marker BED table
# Outputs 29_coding/tables/within_influence_peaks.tsv.gz and within_influence_blocks.tsv.gz
# From research/R in mariner_env run
# Rscript 29_coding/section_29c22_peak_support.R

library(data.table)
setDTthreads(1L)
source("29_coding/gene_influence.R")
out <- study_tables
source_dir <- Sys.getenv("BAP1_MARKER_DIR","29_marker/tables")
bed <- file.path(source_dir,"marker_same_threshold.bed.tsv.gz")
data <- load_blocks("map30")
d <- data$blocks
parts <- fread(file.path(out,"me1_blocks_parts.tsv.gz"))
targets <- fread(bed)
cat("Marker input",bed,"\n")
write_precise(data.table(path=bed,sha256=fingerprint(bed)),file.path(out,"influence_input.tsv"))

# 29c22.1  Recover the block weights and verify the 36 rotations ----
# Reuse the order of the original eligible blocks. A retained gene
# has equal mass on both sides, even when its selected blocks vary.
w <- block_assignments(d,orientation_weights())
pairs <- as.data.table(tsv_decimal(file.path(out,"within_orientation_initial_pairs.tsv.gz")))[
         match=="sequence" & area=="internal"]
n <- uniqueN(pairs$split)
stopifnot(n==36L,nrow(pairs)==36L*1451L)
for (side in c("high","low")) {
  i <- match(pairs[[side]],d$block)
  stopifnot(!anyNA(i),identical(pairs$id,d$id[i]))
  total <- rowsum(pairs$weight/n,i,reorder=TRUE)
  recovered <- numeric(nrow(d))
  recovered[as.integer(rownames(total))] <- total[,1L]
  cat(side,"maximum difference from pooled table",max(abs(recovered-w[,side])),"\n")
  stopifnot(max(abs(recovered-w[,side]))<1e-12)
}
print(head(pairs[id==pairs$id[1L],.(id,high,low,weight,split)]))

# 29c22.2  Count covered bases only in retained pieces ----
# One block can have several separated pieces. A hit is counted by
# its intersection width. Disjoint marker BEDs prevent counting the
# same base twice. Verify that no sum exceeds the retained length.
index <- match(parts$block,d$block)
stopifnot(!anyNA(index),all(parts$id==d$id[index]),all(parts$end-parts$start==parts$bp))
totals <- rowsum(parts$bp,index,reorder=TRUE)
stopifnot(nrow(totals)==nrow(d),all(totals[,1L]==d$bp))
peaks <- d[,.(id,name,chrom,block,internal,bp)]
conditions <- unique(targets[,.(mark,group)])[order(mark,group)]
for (i in seq_len(nrow(conditions))) {
  condition <- conditions[i]
  intervals <- targets[mark==condition$mark & group==condition$group]
  hits <- matches(parts,intervals)
  overlap <- pmin(parts$end[hits$i],intervals$end[hits$j])-pmax(parts$start[hits$i],intervals$start[hits$j])
  stopifnot(all(overlap>0))
  by_block <- rowsum(overlap,index[hits$i],reorder=TRUE)
  covered_bp <- integer(nrow(d))
  covered_bp[as.integer(rownames(by_block))] <- by_block[,1L]
  stopifnot(all(covered_bp>=0 & covered_bp<=d$bp))
  field <- paste(condition$mark,condition$group,"bp",sep="_")
  peaks[,(field):=covered_bp]
  cat(field,nrow(hits),"piece intersections,",sum(covered_bp),"bases\n")
}

# 29c22.3  Preserve any overlap separately from an acquired peak ----
# A novel overlap means nonzero mutant coverage and no control
# coverage anywhere in that block. It does not require a summit.
for (label in c("adult","ac","ub")) {
  control <- peaks[[paste0(label,"_ctrl_bp")]]
  mutant <- peaks[[paste0(label,"_mut_bp")]]
  peaks[,(paste0(label,"_ever")):=control+mutant>0L]
  peaks[,(paste0(label,"_new")):=mutant>0L & control==0L]
}
selected <- peaks[,.(id,block,internal,adult_ctrl_bp,adult_mut_bp,adult_ever,adult_new)]
selected[,c("high","low"):=list(w[,1L],w[,2L])]
stopifnot(all(selected[high+low>0,internal]))
print(selected[high+low>0,.(blocks=.N,genes=uniqueN(id)),by=.(adult_ever,adult_new)])
fwrite(peaks,file.path(out,"within_influence_peaks.tsv.gz"),sep="\t")
write_precise(selected,file.path(out,"within_influence_blocks.tsv.gz"))
cat("Saved overlap assignments in",out,"\n")
