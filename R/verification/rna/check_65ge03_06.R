# Rscript verification/rna/check_65ge03_06.R in mariner_env from research/R.
source("verification/rna/exposure_checks.R")
checks <- list()
all <- read_local("all_symbols.rds")
exc <- read_local("eligibility_exceptions.tsv")
peaks <- read_local("peak_members.tsv.gz")
joint <- read_local("eligibility_joint.tsv")
d <- read_local("eligibility_analyzed.tsv.gz")
# The historical count export handed ten significant digits to the review.
printed <- print_fields(d,10,c("mc_delta","hmc_delta","modc_delta"))
checks$analyzed <- compare_local("eligibility_analyzed.tsv.gz",printed)
for (name in c("initial","updated")) {
  ref <- if (name=="initial") initial_check else updated_check
  checks[[paste(name,"all")]] <- compare_local(paste(name,"all symbols"),all,ref("all_symbols.tsv.gz"))
  checks[[paste(name,"assignments")]] <- compare_local(paste(name,"all peaks"),peaks,ref("peak_members.tsv.gz"))
  checks[[paste(name,"exceptions")]] <- compare_local(paste(name,"exception rows"),exc,ref("exceptions_unrounded.tsv"))
  checks[[paste(name,"joint")]] <- compare_local(paste(name,"unrounded joint"),joint,
                                         ref("joint_unrounded.tsv"),tol=1e-8)
}
checks$printed <- compare_local("eligibility_exceptions.tsv",print_fields(exc,10))
checks$tables <- compare_local("eligibility_joint.tsv",joint,tol=1e-8)
# Inputs before inspecting the ties. Confirm the named handoff fields
# independently of the conditional estimator chosen for the four odds.
fields <- c("gene","chrom","start","end","mc_diff","hmc_diff","mc_q","hmc_q",
            "cg_coordination","GST_nearest_gain","GST_any_gain","is_neuronal")
portable <- read_panel_file("74_measured_gene_universe_corrected.tsv.gz")
checks$handoff <- compare_local("portable data",all,portable[fields],keys="gene")
original <- read4("74_measured_gene_universe_corrected.tsv",file.path(old_audit,"portable_correction"))
checks$source <- compare_local("earlier R export",all,original[fields],keys="gene")
labels <- read_local("local_by_ranges.tsv.gz")
checks$direct <- compare_sheet(data.frame(gene=labels$gene,n=labels$n,gain=labels$gain>0),
      data.frame(gene=d$gene,n=d$n_local_clean,gain=d$GST_local_clean_gain),
      "all 15348 per-gene overlaps",key="gene")
# Check every chosen peak row. The R source used GenomicRanges as
# well. The independent comparison here uses coordinate inequalities.
links <- read_local("range_links.tsv.gz")
k <- which(links$clean & links$same)
expected <- peaks$input_row[peaks$local & peaks$clean & peaks$SYMBOL %in% d$gene]
checks$links <- compare_sheet(data.frame(peak_row=sort(links$peak_row[k])),
         data.frame(peak_row=sort(expected)),"unmasked local assignment identities")
error <- read_local("../historical/first_width_failure.tsv")$reason
original_stop <- readLines("../logs/audit_gst_local_recount.log")
stopifnot(paste("Error:",error) %in% original_stop,
     nrow(links)==94078L,sum(links$width[k]>401)==155L,sum(links$width[k]>401 & links$gain[k])==1L)
test <- read_local("common_odds.tsv")
expected <- data.frame(eligible=14562L,common=11756L,shared_groups=74L,gain_pct=50.82945,
       other_pct=32.92032,odds=2.133639,lo=1.759134,hi=2.587871,chi_square=61.177,p=5.217e-15)
places <- c(0,0,0,5,5,6,6,6,3,18)
for (j in seq_along(test)) test[[j]] <- round(test[[j]],places[j])
checks$mantel <- compare_local("published Mantel output",test,expected,tol=0)
finish_gst(checks,"e03_06")
