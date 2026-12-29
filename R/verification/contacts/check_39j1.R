# Independently link both anchor annotations and all qualifying memberships
# to the exact lab snapshots. Include all testing denominators, directions,
# TSS distances and within-resolution FDR calls. Additional columns are
# traceability keys from 30d.
source("verification/contacts/synthesis_contact_checks.R")
checks <- list(contact_review("loop_support.tsv",c("selection","panel")),
   contact_review("loop_membership.tsv",c("stage","subset","feature")),
   contact_review("short_candidates.tsv.gz", c("chrom","left","right","panel","selection"),original = "data"))
all <- readRDS(file.path(output,"projected_loops.rds"))
corrected <- readRDS(file.path(output,"loop_bed/projected_loops.rds"))
keys <- c("chr1","start1","end1","chr2","start2","end2","resolution")
for (stage in c("adult","P13")) {
    file <- if (stage == "adult") "F2_classified.tsv.gz" else "P13_classified.tsv.gz"
    prior <- fread(file.path(review,"data/lab",file))
    checks[[stage]] <- check_columns(all[[stage]],prior,stage,
            tolerance = 1e-9, exact = c(keys,"span","anchor1_distance_to_tss","anchor2_distance_to_tss"))
    checks[[paste0(stage,"PC")]] <- contact_review(paste0(stage,"_pc_loops.tsv.gz"), "loop_id",original = "data")
    finest <- fread(file.path("../reviews/audit_contacts/loops",paste0(stage,"_refits.tsv.gz")))[rule == "finest"]
    checks[[paste0(stage,"BED")]] <- check_columns(corrected[[stage]],finest,paste(stage,"corrected masks"),
                keys, fields = c("logFC","logCPM","PValue","FDR","direction"), tolerance = 1e-9)
}
write_comparisons(checks,"39j1.tsv")
