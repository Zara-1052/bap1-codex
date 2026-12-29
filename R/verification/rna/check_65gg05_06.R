# Rscript verification/rna/check_65gg05_06.R in mariner_env from research/R.
source("verification/rna/gene_checks.R")
checks <- list()
for (file in c("GST_cache_version_overlap.tsv","GST_gene_cache_missing.tsv.gz",
        "coord_definition_membership.tsv.gz","independent_q_dedup_wrong_intervals.tsv")) {
  by <- if (grepl("version",file)) c("source","key") else NULL
  checks[[file]] <- compare_audit(file,by=by,hits=c("dmr_qvalue","dmr_qvalue_mc","dmr_qvalue_hmc"))
}
file <- "coordinated_GST_enrichment_revisions.tsv"
d <- query_genes(file)
checks$estimates <- compare_audit(file,d[1:4,],tol=1e-8)
same <- read_panel_file("74_pairwise_associations_corrected.tsv")[1:2,]
fields <- c("GST_up_coord","GST_up_other","GST_other_coord","GST_other_other","n")
checks$paired <- compare_sheet(d[5:6,fields],setNames(same[c("a_and_b","a_only","b_only","neither","n")],fields),
                              "65p03 unique paired populations")
checks$paired_IDs <- compare_sheet(subset(query_genes("joint_assignments.tsv.gz"),
      unique_pair,select=c("gene","coordinated")),setNames(read_panel_file(
      "74_measured_gene_universe_corrected.tsv.gz")[c("gene","cg_coordination")],c("gene","coordinated")),
      "65p03 paired gene identities",key="gene")
finish_gst(checks,"g05_06")
finish_arrays(list(tails("legacy determinants",d$Fisher_p[1:4],audit_data(file)$Fisher_p),
   tails("65p03 paired Fisher tails",d$Fisher_p[5:6],same$p_value)),"g05_06_tails")
