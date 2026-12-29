# 39_contact_reviews/section_39j1_candidate_windows.R
# Do the strongest broad regions correspond to the selected short loop sites?
# Unit  a native loop and its projection onto an ordered 25 kb bin pair
# Inputs  30d current and corrected edgeR refits, 30f anchor classes, 39g2 common grid
# Outputs  39_contact_reviews/tables/{loop_support.tsv,loop_membership.tsv,
#          short_candidates.tsv.gz,*_pc_loops.tsv.gz,projected_loops.rds}
#          and tables/loop_bed/ for the corrected coordinate analysis
# Working directory  research/R. Rscript 39_contact_reviews/section_39j1_candidate_windows.R

suppressPackageStartupMessages(library(data.table))
source("39_contact_reviews/loop_windows.R")
setDTthreads(1L)
out <- "39_contact_reviews/tables"
original <- "30_loops/tables"
grid <- readRDS(file.path(out,"grid.rds"))
loops <- fread(file.path(original,"lab_loops.tsv.gz"))
regions <- c("hub","ordinary","top10","hub_ring")
stages <- c("adult","P13")
versions <- c("lab","bed")
dir.create(file.path(out,"loop_bed"),showWarnings = FALSE)

# 39j1.1  Apply the two coordinate histories before asking about contacts -
# The lab's start in GRanges includes one extra left base. The second
# version uses the intended BED span for masking and labeling. Each
# carries its own within-resolution differential fit and loop identifiers.
primary <- loops[age == "adult" & mask == "lab"]
adult <- fread(file.path(original,"adult_anchor_labels.tsv.gz"))
example <- classify_review_loops(primary, adult, TRUE)
example <- project_loops(example, grid)
print(example[both_PC == TRUE][1:3, .(loop_id, chrom, start1, end1, start2, end2, left, right, short)])
print(example[both_PC == TRUE, .N, by = .(direction, eligible_bases, short)])

# 39j1.2  Count overlaps with each broad ranking before collapsing pixels -
# The "gain" and "loss" summaries describe the earlier lab calls. The
# contact comparison in 39j2 uses all candidates regardless of direction.
for (version in versions) {
    destination <- if (version == "lab") out else file.path(out,"loop_bed")
    support <- overlap <- pairs <- candidates <- list()
    for (stage in stages) {
        if (stage == "adult" && version == "lab") {
            data <- example
        } else {
            marks <- fread(file.path(original, paste0(stage,"_anchor_labels.tsv.gz")))
            assigned <- classify_review_loops(loops[age == stage & mask == version], marks, version == "lab")
            data <- project_loops(assigned,grid)
        }
        candidates[[stage]] <- data
        pc <- data[both_PC == TRUE]
        write_precise(pc, file.path(destination, paste0(stage,"_pc_loops.tsv.gz")))
        subsets <- list(all = pc, gain = pc[direction == "up_in_mutant"], loss = pc[direction == "down_in_mutant"])
        for (name in names(subsets)) {
            selected <- subsets[[name]]
            for (region in regions) {
                hits <- selected[[paste0("left_",region)]] + selected[[paste0("right_",region)]]
                overlap[[length(overlap)+1L]] <- data.table(stage, subset = name, feature = region,
                          all = nrow(selected), valid = sum(selected$eligible_bases),
                          short = sum(selected$eligible_bases & selected$short),
                          one_or_both = sum(hits > 0L & selected$eligible_bases), both = sum(hits == 2L),
                          both_short = sum(hits == 2L & selected$short))
            }
        }

        # 39j1.3  Keep unique eligible 100 kb to <1 Mb pixels per group ---
        # Separate CTCF groups can share a projected window pair when two
        # native calls differ in labels. Deduplicate within each group.
        for (label in loop_panels) {
            all <- data[which(data[[label]])]
            valid <- all[eligible_bases & short]
            selected <- unique(valid[, ..loop_keys])
            pairs[[length(pairs)+1L]] <- cbind(selected, panel = label, selection = stage)
            support[[length(support)+1L]] <- data.table(selection = stage, panel = label, candidates = nrow(all),
                short = sum(all$short), valid_short = nrow(valid), unique = nrow(selected),
                chromosomes = uniqueN(selected$chrom))
        }
    }
    totals <- rbindlist(support)
    crosswalk <- rbindlist(overlap)
    print(totals[panel %in% c("both_PC","all")])
    print(crosswalk[feature == "hub"])
    write_precise(totals,file.path(destination,"loop_support.tsv"))
    write_precise(crosswalk,file.path(destination,"loop_membership.tsv"))
    write_precise(rbindlist(pairs),file.path(destination,"short_candidates.tsv.gz"))
    saveRDS(candidates,file.path(destination,"projected_loops.rds"))
    cat("Saved",version,"masks, labels and projected contacts in",destination,"\n")
}
