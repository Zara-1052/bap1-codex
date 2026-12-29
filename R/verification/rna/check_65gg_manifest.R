# Rscript verification/rna/check_65gg_manifest.R in mariner_env from research/R.
source("verification/rna/gene_checks.R")
code <- file.path(downstream,"scripts/viz_sections")
emseq <- file.path(repositories,"emseq-repo")
original <- normalizePath(old_genes)
research <- normalizePath("..")
projects <- dirname(research)
parent <- file.path(research,"investigations")
sections <- c(11,22,23,24,25,29,59,60,62,64,65,67,71,74,75,76,77,78,79,83,84,86,90,91,93)
scripts <- unlist(lapply(sections,function(id) {
  matches <- list.files(code,pattern=paste0("^section_",id,"_.*[.]R$"),full.names=TRUE)
  stopifnot(length(matches)>0L)
  matches
}))
reported <- c("mecp2_gene_level_correlation","mecp2_coordinated_genes","59_quadrant_master",
             "60_mecp2_status_stats","diffbind_gene_level_all_marks","mecp2_dmr_overlap_summary",
             "65_mecp2_bound_no_methylation_genes","65_fisher_context_dependence","67_statistics",
             "71_statistics","71_model_comparison","71_variance_partition",
             "74_pairwise_fisher","75_peak_annotation_distribution","77_aging_peak_summary",
             "77_aging_overlap","77_shared_peak_fold_comparison","84_aging_methylation_overlap",
             "90_per_gene_pc1_assignment","90_mediation_comparison","90_pc1_regression_coefficients",
             "91_per_gene_shift_stoichiometry","91_shift_methylation_summary",
             "91_stoichiometric_ratios","compartment_gene_assignment","72_neuronal_gene_set_go_derived",
             "78_stoichiometry_slopes","64_global_methylation_summary","64_statistics",
             "62_variance_partition","baseline_hmc_predictor_all_genes","baseline_hmc_model_comparison",
             "dnmt3a_feature_matrix","dnmt3a_exclusive_model_comparison","62_model_comparison_summary")
inputs <- c(scripts,file.path(code,"_shared_config.R"),
   file.path(downstream,c("scripts/preprocess_k119ub_bigwig.R","data/k119ub_gene_signal.tsv",
     "peaks/MeCP2_ctrl_adultvsyoung_diffbind_results.txt","peaks/MeCP2_mut_adultvsyoung_diffbind_results.txt",
     "modality/old/DMR_Genes_CG/DMR_mc_control__mutant_20260121_172049.bed")),
   file.path(chip_dir,"mecp2",c("MeCP2_annotated.txt","MeCP2_up.bed","MeCP2_down.bed")),
   file.path(repositories,"early-modality/viz_sections/section_102_k119ub_peak_methylation.R"),
   file.path(emseq,"scripts/sections",c("60_mecp2/60_01_methylation_scale.R",
     "60_mecp2/60_02_k119ub_unmethylated.R","60_mecp2/60_03_reconciliation.R","_shared_config.R")),
   file.path(emseq,"results/sections/60_mecp2",c("mecp2_signal_mass_balance.tsv",
     "60_02_gene_universe.tsv","mecp2_no_meth_genes.tsv","60_02_fisher_summary.tsv")),
   file.path(parent,c("spatial/legacy/adult_genes.tsv.gz","counts/results/genes_sex_batch_equivalence.tsv.gz",
        "counts/results/genes_sex_batch_models.tsv.gz","noncg/results/GST401_inputs.parquet")),
   file.path(work,"retained/noncg/legacy/signals.parquet"),
   bed_file("genes",c("mc","hmc")),fraction_file("genes",c("mc","hmc")),
   file.path(lab_tables,paste0(reported,".tsv")),file.path(downstream,"docs/figures",
     paste0("figure",3:5,"_findings.md")),list.files(original,pattern="[.](py|R)$",full.names=TRUE))
inputs <- sort(unique(inputs),method="radix")
stopifnot(all(file.exists(inputs)),all(startsWith(inputs,projects)))
manifest <- data.frame(source_relative_to_codex_root=substring(inputs,nchar(projects)+2L),
              bytes=file.size(inputs),sha256=vapply(inputs,digest::digest,file=TRUE,algo="sha256",character(1)))
write_precise(manifest,file.path(gst_checks,"65gg_sources.tsv"))
old <- read4("sources.tsv",old_genes)
checks <- list(files=compare_sheet(manifest,old,"all input files",key="source_relative_to_codex_root"))
metadata <- reticulate::import("importlib.metadata")
platform <- reticulate::import("platform")
packages <- c("numpy","pandas","scipy","pyarrow","scikit-learn","statsmodels","matplotlib")
versions <- data.frame(software=c("Python","platform",packages,"R"),version=c(platform$python_version(),
         platform$platform(),vapply(packages,function(id) metadata$version(id),""),R.version.string))
write_precise(versions,file.path(gst_checks,"65gg_software.tsv"))
before <- read4("software.tsv",old_genes)
print(data.frame(versions,previous=before$version))
checks$software <- compare_sheet(versions[versions$software!="platform",],before[before$software!="platform",],
                                 "installed interpreter and package versions",key="software")
finish_gst(checks,"g_manifest")
