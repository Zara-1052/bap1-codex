# 39_contact_reviews/section_39m4_loop_versions.R
# Which earlier and revised loop counts describe the same population?
# Unit  a connected loop component, a tested coordinate pair or an arm class
# Inputs  30b candidate groups, 30d refits and 39j1 projected adult loop tables
# Outputs  39_contact_reviews/tables/{finest.tsv.gz,tested_loop_versions.tsv.gz,
#          fates_by_version.tsv,loop_membership_counts.tsv}
# Working directory  research/R. Rscript 39_contact_reviews/section_39m4_loop_versions.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
setDTthreads(1L)
out <- "39_contact_reviews/tables"
candidates <- fread("30_loops/tables/adult_candidates.tsv.gz")
snapshots <- list(lab = readRDS(file.path(out,"projected_loops.rds"))$adult,
                  bed = readRDS(file.path(out,"loop_bed/projected_loops.rds"))$adult)
key <- c("chr1","start1","end1","chr2","start2","end2")

# 39m4.1  Reconstruct the version's representative per connected group ----
# The smallest available resolution wins. Ties use the two anchor starts
# in coordinate order. The old minimum-FDR representative can differ.
chosen <- candidates[order(cluster,resolution,start1,start2)][!duplicated(cluster)]
stopifnot(all(chosen$finest), !anyDuplicated(chosen,by = key))
old <- candidates[historical == TRUE]
chosen[, same_as_old := !is.na(old[chosen, on = key, which = TRUE])]
finest <- chosen[, .(chr1,start1,end1,chr2,start2,end2,resolution,group = cluster,n_in_group = n,same_as_old)]
setorder(finest,chr1,start1,start2)
print(finest[, .N, by = .(resolution,same_as_old)])
write_precise(finest,file.path(out,"finest.tsv.gz"))

# 39m4.2  Separate having a tested coordinate from its direction ----------
# The two versions use the same candidate graph. A mask change before
# edgeR can alter a direction even at a coordinate tested in both runs.
identity <- copy(finest)
tables <- list()
for (version in names(snapshots)) {
    x <- snapshots[[version]]
    position <- finest[x,on = key,which = TRUE]
    stopifnot(!anyNA(position),!anyDuplicated(position))
    set(identity,j = paste0("tested_",version), value = seq_len(nrow(identity)) %in% position)
    set(identity,i = position,j = paste0("direction_",version), value = x$direction)
    expected <- ifelse(x$FDR >= .05,"non_significant",ifelse(x$logFC>0,"up_in_mutant","down_in_mutant"))
    stopifnot(all(expected == x$direction))
    counts <- x[, .N,by = .(both_PC,direction)]
    tables[[version]] <- counts
}
summary <- identity[, .N, keyby = .(tested_lab,tested_bed,direction_lab,direction_bed)]
print(summary)
print(tables$lab)
write_precise(identity,file.path(out,"tested_loop_versions.tsv.gz"))
write_precise(rbindlist(tables,idcol = "version"),file.path(out,"fates_by_version.tsv"))
write_precise(summary,file.path(out,"loop_membership_counts.tsv"))
cat("Saved",nrow(finest),"candidate components and their two test histories in",out,"\n")
