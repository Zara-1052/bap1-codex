# 39_contact_reviews/section_39m1_loop_targets.R
# Which positions were available for the lab's later spatial comparison?
# Unit  a capped chromatin query, an individual loop end or a merged target
# Inputs  30d tested adult loops, 31b mask and genes, 31n capped intervals
# Outputs  39_contact_reviews/tables/{spatial_inputs.rds,spatial_targets.tsv,
#          spatial_queries.tsv,spatial_arms.tsv.gz}
# Working directory  research/R. Rscript 39_contact_reviews/section_39m1_loop_targets.R

source("31_panels/spatial.R")
source("shared/precision.R")
out <- "39_contact_reviews/tables"
dir.create(file.path(out,"spatial_draws"),showWarnings = FALSE)
regions <- readRDS("31_panels/tables/panel_regions.rds")
mask <- regions$mask
loops <- fread("30_loops/tables/lab_loops.tsv.gz")
peaks <- fread("31_panels/historical/capped_inputs.tsv.gz")
marks <- c("K27ac","K27me3","K119ub","ATAC")
query_names <- as.vector(outer(c("up","down"), marks, function(sign,name) paste(name,sign,sep = "_")))

# 39m1.1  Keep the capped inputs of the archived spatial test -------------
# The study first removes an entire interval on any mask overlap. Preserve
# the chromosome-name ordering of the BED files. The simulation draws
# locations in this order, which differs from numerical chromosome order.
load_mark <- function(label) {
    records <- peaks[set == label, ..bed_key]
    unmasked(records,mask)[order(chrom,start,end)]
}
queries <- setNames(lapply(query_names,load_mark),query_names)
consensus <- rbindlist(lapply(paste0(marks,"_consensus"),load_mark))
space <- as_bed(GenomicRanges::setdiff(as_ranges(merge_bed(consensus)),as_ranges(mask)))[order(chrom,start,end)]
summary <- rbindlist(lapply(names(queries),function(name) {
    x <- queries[[name]]
    within <- overlapsAny(as_ranges(x),as_ranges(space),type = "within")
    data.table(query = name,n = nrow(x),whole_in_footprint = sum(within),
                  maximum_width = max(x$end - x$start))
}))
print(summary)
cat("Placement space", nrow(space), "segments and", sum(space$end-space$start), "bases\n")

# 39m1.2  Separate the unique-arm and merged-arm questions ----------------
# A label may belong to the same exact arm in several loops. Coordinates
# use the historical lab convention or the consistent BED refit in 30d.
targets <- annotations <- list()
for (version in c("lab","bed")) {
    selected <- loops[age == "adult" & mask == version]
    arms <- unique_arms(selected,mask,mask_before_merge = FALSE)
    merged <- arm_targets(arms)
    clean_targets <- lapply(merged,unmasked,mask = mask)
    for (name in names(merged)) {
        targets[[paste(version,name,sep = "_")]] <- clean_targets[[name]]
    }
    arms[, masked := hits(arms,mask)]
    annotations[[version]] <- arms
}
arm_data <- rbindlist(annotations,idcol = "version")
target_data <- rbindlist(targets,idcol = "label")
print(target_data[, .N,by = label])
write_precise(summary,file.path(out,"spatial_queries.tsv"))
write_precise(arm_data,file.path(out,"spatial_arms.tsv.gz"))
write_precise(target_data,file.path(out,"spatial_targets.tsv"))
saveRDS(list(queries = queries, targets = targets, footprint = space, arms = annotations),
        file.path(out,"spatial_inputs.rds"))
cat("Saved original and corrected loop definitions in",out,"\n")
