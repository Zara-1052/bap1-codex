# Rscript verification/external/check_97cf12.R
# Record the actual release candidates used in the conference checks.
# A matching table identifies a compatible calculation. It does not
# identify the exact source file of a compressed or cropped screenshot.
source("shared/precision.R")
root <- file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),"mariner_hi-c")
base <- file.path(root,"biomodal/downstream")
scripts <- file.path(base,"scripts/viz_sections")
plots <- file.path(base,"plots/visualizations")
number <- c(5,7,10,11,12,20,24,29,33,77,79,80,83,84,87,93)
programs <- unlist(lapply(number,function(k) Sys.glob(file.path(scripts,sprintf("section_%02d_*.R",k)))))
programs <- c(programs,file.path(scripts,c("_shared_config.R","_figure_config.R")),
              file.path(root,"poster/pub_browser",c("pub_browser.R","syt1_pawr_methylation.yaml")))
ref_names <- c("coordinated_changes","dmr_chromatin_state_annotation","chromatin_state_summary",
    "coordinated_rnaseq_expression","atac_gene_level_annotation","compartment_gene_assignment",
    "compartment_fisher_tests","dnmt3a_feature_matrix","diffbind_gene_level_all_marks",
    "diffbind_logistic_model_coefficients","mecp2_dmr_overlap_summary","77_aging_peak_summary",
    "demethylation_ratio_all_genes","mecp2_coordinated_genes","84_aging_methylation_overlap")
originals <- file.path(plots,"tables",paste0(ref_names,".tsv"))
inputs <- c(file.path(root,"tads/tad-pc-analysis/inputs/late/diffPC/diffcompartments.txt"),
            file.path(root,"peaks/mecp2",c("MeCP2_annotated.txt","MeCP2_up.bed","MeCP2_down.bed")),
            file.path(root,"tads/adult_timepoint_rna-seq-BAP1_WT_KO_v2_Results.xlsx"),
            "../discussion/URS-methylation.pdf")
graphics <- c("93*/93a_dual_volcano","93*/93b_quadrant_scatter","07_effect_size_distributions",
     "93*/93d_chromatin_direction_bar_combined","93*/93e_k119ub_forest","80*/80c_compartment_enrichment",
     "79*/79f_syt1_browser","20b_methylation_vs_expression_scatter","20d_mc_expression_heatmap",
     "12e_atac_integration_heatmap","83*/83a_mecp2_volcano","83*/83c_dmr_overlap",
     "83*/83d_aging_peak_counts","83*/83f_aging_methylation_overlap")
panels <- vapply(graphics,function(p) Sys.glob(file.path(plots,p,paste0(basename(p),".svg"))),"")
idx <- read.delim("verification/external/iterations/97/conference1/panels.tsv")
stopifnot(nrow(idx)==length(panels))
indices <- c(92,93,94,103,104,105,114,115,116,117,127,128,129,130)
stopifnot(identical(as.numeric(idx$reference),indices))
digest <- function(p) digest::digest(file=p,algo="sha256")
sets <- c(programs,originals,inputs,unname(panels))
stopifnot(all(file.exists(sets)))
manifest <- data.frame(file=sets,bytes=file.size(sets),sha256=vapply(sets,digest,""))
record <- data.frame(idx,svg_candidate=unname(panels),svg_sha=vapply(panels,digest,""),
     section=c(1,1,1,1,5,3,7,4,4,4,6,6,6,6),
     comparison=ifelse(idx$reference==114,"compatible shape only","reported numbers"))
embedded <- file.path("verification/external/iterations/97/conference1",record$file)
stopifnot(all(vapply(embedded,digest,"")==record$sha256))
write_precise(record,"verification/external/97cf12_panels.tsv")
write_precise(manifest,"verification/external/97cf12_sources.tsv")
cat(nrow(idx),"embedded panels and",nrow(manifest),"source and comparison identities\n")
