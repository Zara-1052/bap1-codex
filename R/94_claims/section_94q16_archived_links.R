# 94_claims/section_94q16_archived_links.R
# Could readers reach the supporting evidence in each version of the report?
# Unit    A path, image, section target or script name in an archived document
# Inputs  94q01 versions, archived Markdown files, retained software and input paths
# Outputs 94_claims/tables/links/ with the scope, locations and outcomes of each check
# From research/R on EC2 run   Rscript 94_claims/section_94q16_archived_links.R

suppressPackageStartupMessages(library(dplyr))
source("94_claims/publication_links.R")
out <- "94_claims/tables/links"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
report <- "OPUS_REPORT.md"
handoff <- "OPUS_HANDOFF.md"
readme <- "investigations/ub_composition/README.md"
instructions <- "investigations/ub_composition/REPRODUCE.md"
advice <- "reviews/opus_fable/README.md"
docfix <- "reviews/opus_audit/docfix"
work <- Sys.getenv("BAP1_WORK", "/data2/codex/work")

# 94q16.1  Recover both initial definitions of a link
# The first link search used the newer handoff already available at
# 16:24, while the value checklist used the earlier 16:15 freeze.
first <- check_documents("66f9a0f", "initial", c(report, handoff, "README.md", readme, instructions, advice))
second <- check_documents("37c62a1", "reviewer", c(report, handoff, readme, instructions, advice, "README.md"))
print(count(first, file, status))
print(count(second, status))
write_review(first, file.path(out, "initial_links.tsv"))
write_review(second, file.path(out, "reviewer_links.tsv"))

# 94q16.2  Locate the scripts and external inputs named in the commands
# The first checker looked only in two code folders. Keep its unsuccessful
# searches, then search the assay-specific subdirectory as well.
named <- c("../../code/opus/bam_fragments.py", "../fragments/README.md", "../../manifests/inputs.tsv")
absolute <- c(file.path(work, c("retained/fragments", "retained/opus/fragments_me3_adult",
                               "retained/contacts/pc1_bins.parquet")),
  "/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi",
  "/data2/codex/repos/early-modality/data/PI/adult", "/data/rs_256/genomewide_plots",
  file.path(work, c("environments/astra", "environments/mariner_env", "cache/mpl")))
tree <- git_read(c("ls-tree", "-r", "-t", "--name-only", original_version("66f9a0f")))
exists <- c(vapply(named, function(p) relative_target(instructions, p) %in% tree, TRUE), file.exists(absolute))
references <- data.frame(file = instructions, line = 0L, target = c(named, absolute),
                         status = ifelse(exists, "ok", "MISSING"))
jobs <- Sys.glob(file.path(work, "retained/opus/fragments/jobs*.txt"))
jobs_row <- data.frame(file = instructions, line = 0L, target = "work/retained/opus/fragments/jobs*.txt",
                       status = if (length(jobs)) sprintf("ok (%d files)", length(jobs)) else "MISSING")
text <- archive_lines("66f9a0f", instructions)
calls <- unlist(regmatches(text, gregexpr("code/[[:alnum:]_]+[.]py", text, perl = TRUE)))
folders <- c(dirname(instructions), "investigations/temporal_order", file.path(dirname(instructions), "other_assays"))
locations <- bind_rows(lapply(calls, function(target) {
  files <- file.path(folders, target)
  found <- files %in% tree
  data.frame(target, first_search = any(found[1:2]), resolved = files[which(found)[1]])
}))
missed <- filter(locations, !first_search) %>% transmute(file = instructions, line = 0L,
                                                        target, status = "MISSING")
print(filter(locations, !first_search))
write_review(locations, file.path(out, "script_locations.tsv"))
write_review(bind_rows(references, jobs_row, missed), file.path(out, "named_paths.tsv"))

# 94q16.3  Recheck anchors and links in the revised articles
# The later link scanner skipped fenced examples and disambiguated duplicate
# headings. The verifier also checked its own notes after the figure review.
revised <- check_documents("567546c", "revised",
   c(readme, instructions, "investigations/ub_composition/other_assays/README.md",
     file.path(docfix, "README.md")))
own <- check_documents("f29e5be", "revised", file.path(docfix, "verify/README.md"))
final <- check_documents("f162843", "final", c(report, "reviews/opus_audit/SUMMARY.md"))
print(count(revised, file, status))
print(count(own, status))
print(count(final, file, status))
write_review(revised, file.path(out, "revised_links.tsv"))
write_review(own, file.path(out, "verification_links.tsv"))
write_review(final, file.path(out, "last_links.tsv"))
cat("Saved historical Markdown and path checks in", out, "\n")
