# Rscript verification/rna/check_65gg12_15.R in mariner_env from research/R.
source("verification/rna/gene_checks.R")
model_refs <- "verification/rna/iterations/gst/gene_models"
checks <- list()
for (file in c("emseq_60_02_denominator_sensitivity.tsv","emseq_60_02_focal_summary.tsv")) {
  checks[[file]] <- compare_audit(file,tol=1e-8)
}
lab <- read.delim(file.path(repositories,"emseq-repo/results/sections/60_mecp2/mecp2_no_meth_genes.tsv"))
x <- query_genes("emseq_60_02_focal.tsv")
checks$em <- compare_audit("60_02 original handoff",x,by="gene_name",reference=lab)
members <- query_genes("emseq_60_02_members.tsv.gz")
for (d in split(members,paste(members$population,members$quantity))) {
  file <- paste0(d$population[1],"_",d$quantity[1],".tsv.gz")
  checks[[file]] <- compare_audit(file,d,reference=read4(file,model_refs))
}

for (file in c("global_pair_label_correction.tsv","mediation_algebra.tsv",
               "compartment_shift_sign_records.tsv.gz","compartment_shift_sign_crosswalk.tsv",
               "baseline_coupling.tsv","stoichiometric_slopes_revision.tsv")) {
  by <- switch(file,"compartment_shift_sign_crosswalk.tsv"=c("legacy_group","actual_sign_state"),
           "stoichiometric_slopes_revision.tsv"=c("comparison","group"),NULL)
  checks[[file]] <- compare_audit(file,by=by,tol=1e-10)
}
checks$pool <- compare_audit("64 measurements",query_genes("global_pool_totals.tsv"),
        by="sample_id",reference=read_lab("64_global_methylation_summary.tsv"))
checks$paired <- compare_audit("64 tests",query_genes("global_statistics.tsv"),
        by="modality",reference=read_lab("64_statistics.tsv"))
values <- query_genes("global_figure.tsv")
pair <- audit_data("global_pair_label_correction.tsv")
target <- unlist(pair[c("5mC_pct","5hmC_pct","modC_pct","untyped_pct","unmethylated_pct")])
checks$figure <- compare_sheet(data.frame(pair=values$pair,delta=values$delta_pp),
        data.frame(pair=rep(pair$correct_label,5),delta=target),"64 paired plot")
path <- query_genes("mediation_paths.tsv")
lab <- read_lab("90_mediation_comparison.tsv")
checks$path <- compare_sheet(data.frame(e=path$indirect,p=path$proportion),
             data.frame(e=lab$indirect_effect,p=lab$proportion_mediated),"section 90 paths")
checks$baseline <- compare_audit("baseline identities and means",query_genes("baseline_genes.tsv.gz"),
        reference=read4("baseline.tsv.gz",model_refs))
slopes <- query_genes("slope_genes.rds")
checks$slopes <- compare_audit("matched slope identities and means",slopes$matched,
        reference=read4("slopes.tsv.gz",model_refs))
lab <- read_lab("diffbind_gene_level_all_marks.tsv")
neuronal <- read_lab("72_neuronal_gene_set_go_derived.tsv")$gene
expected <- data.frame(chrom=lab$chr,start=lab$start,end=lab$end,name=lab$gene,
         is_neuronal=lab$gene %in% neuronal,m=lab$mc_diff,h=lab$hmc_diff)
checks$old_slope <- compare_sheet(slopes$legacy,expected,"legacy slopes",key="name")
omissions <- rbind(query_genes("baseline_omissions.tsv")[autosomes],
                   query_genes("slope_omissions.tsv")[autosomes])
checks$omissions <- compare_audit("all 247 genomic deletions",omissions,tol=1e-10,
        reference=read4("omissions.tsv",model_refs))
finish_gst(checks,"g12_15")
