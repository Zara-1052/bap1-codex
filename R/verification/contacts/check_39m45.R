# Confirm dated snapshots before comparing with the later workbook and
# current lab tables. Preserve the October P13 source as a distinct cohort.
source("verification/contacts/synthesis_contact_checks.R")
old <- file.path(review,"data/lab")
lab <- file.path(Sys.getenv("LAB_RS","/data2/rs_256"),"hic/cool")
keys <- c("chr1","start1","end1","chr2","start2","end2")
tests <- list()
tests$finest <- check_columns(fread(file.path(output,"finest.tsv.gz")),fread(file.path(old,"F2_finest.tsv.gz")),
                              "December 20 finest components",keys)
original <- fread(file.path(old,"F2A.csv.gz"))
rows <- readRDS(file.path(output,"projected_loops.rds"))$adult
tests$volcano <- check_columns(rows,original,"2A lab refit",keys,tolerance = 1e-9)
prior <- fread("../reviews/audit_contacts/loops/adult_refits.tsv.gz")[rule == "finest"]
tested <- fread(file.path(output,"tested_loop_versions.tsv.gz"))
tests$earlier <- check_columns(tested[tested_bed == TRUE],prior,"earlier finest comparison",keys,fields = keys)
tests$status <- check_columns(tested[tested_lab == TRUE],original[,direction_lab := direction],
                              "all directions",keys,fields = "direction_lab")
counts <- fread("30_loops/tables/panelF.tsv")[rule == "lab",.(loop_class = class,n = loops,
             pct_lost = 100*lost/loops,pct_invariant = 100*below_cutoff/loops,pct_gained = 100*gained/loops,OR_lost,fisher_p)]
tests$fates <- check_columns(counts,fread(file.path(old,"F2F.csv")),"F2F","loop_class",
                            relative = 1e-12,exact = "n")
pairs <- fread(file.path(output,"shared_spans.tsv"))
summaries <- fread(file.path(output,"shared_summary.tsv"))
tests$archived <- check_columns(pairs[stage == "adult" & version == "lab" & polycomb_def == "either_anchor" & method == "grid20"],
                fread(file.path(old,"F3C.csv")), "December 20 at 02 UTC", c("polycomb_def","anchor"))
results <- file.path(lab,"edger_differential/loops_edger/results")
for (age in c("adult","P13")) {
    selection <- if (age == "adult") "lab" else "earlier"
    rule <- if (age == "adult") "touching" else "grid20"
    expected <- fread(file.path(results,paste0("F3C_shared_anchor_pairs_",age,".csv")))
    estimates <- fread(file.path(results,paste0("F3C_shared_anchor_summary_",age,".csv")))
    tests[[age]] <- check_columns(pairs[stage == age & version == selection & method == rule],
                     expected,paste(age,selection,rule),c("polycomb_def","anchor"))
    tests[[paste0(age,"_p")]] <- check_columns(summaries[stage == age & version == selection & method == rule],
                   estimates,paste(age,"signed ranks"),"polycomb_def",relative = 1e-12,
                   exact = c("n_shared","n_shorter","n_longer"))
}
# Recompute strict BED clustering by sorted running end without reduce().
data <- fread(file.path(output,"shared_span_groups.tsv.gz"))
p <- data[method == "overlap"]
setorder(p,stage,version,polycomb_def,chrom,start,end)
ids <- c("stage","version","polycomb_def","chrom")
p[, group := cumsum(start >= shift(cummax(end), fill = -1L)), by = ids]
p[, joined := paste0(chrom,":",min(start),"-",max(end)), by = c(ids,"group")]
tests$strict <- check_columns(p[,.(anchor = joined)],p,"strict overlap memberships",fields = "anchor")
write_comparisons(tests,"39m45.tsv")
