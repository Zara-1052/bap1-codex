# From research/R   Rscript verification/rna/check_65pversions.R
# Data releases, external programs and historical label checks.
source("verification/rna/meth_panel_checks.R")
source("65_methylation_panels/chromatin_context.R")
lab <- file.path(dirname(modality),"scripts/viz_sections")
sections <- c(3,5,7,10,22,30,33,56,62,63,68,69,70,72)
program <- setNames(vapply(sections,function(j) {
  path <- Sys.glob(file.path(lab,sprintf("section_%02d_*.R",j)))
  stopifnot(length(path)==1L)
  path
},""),sections)
contains <- function(id,text) any(grepl(text,readLines(program[[as.character(id)]],warn=FALSE),fixed=TRUE))
eligibility <- c(selected_gene_bar=contains(3,"significant genes"),
  paired_fdr=contains(5,"genes significant in both"),effect_label=contains(7,"all %d sig."),
  resample=contains(63,"set.seed(42)"),cluster=contains(63,'clustering_method = "ward.D2"'),
  marks=contains(69,"meth_diff * modality"),double_count=contains(70,"Both (5hmC dot)"))
print(eligibility)
stopifnot(all(eligibility))
data <- c(file.path(chip_dir,chip_files),file.path(chip_dir,"mecp2/MeCP2_annotated.txt"),
          file.path(dirname(modality),"data/k119ub_gene_signal.tsv"),
          file.path(lab_tables,c("chromatin_state_summary.tsv","diffbind_gene_level_all_marks.tsv",
                 "72_neuronal_gene_set_go_derived.tsv","63_cluster_assignments.tsv","63_peak_signal_matrix.tsv",
                 "56_mecp2_peak_annotated.tsv","polycomb_gene_classification.tsv","polycomb_fisher_tests.tsv",
                 "polycomb_per_chromatin_state_enrichment.tsv","polycomb_methylation_magnitude.tsv",
                 "68_modc_mecp2_by_mark_stats.tsv","68_per_gene_modc_mecp2_mark.tsv",
                 "69_mc_hmc_mecp2_by_mark_stats.tsv","70_sig_category_by_mark_stats.tsv")),
          unlist(lapply(c("genes","promoters","tss"),function(id) vapply(marks,function(m) bed_file(id,m),""))),
          vapply(marks,function(m) fraction_file("promoters",m),""),
          read5("track_inventory")$path)
saved <- c(count_data,model_data,"01_measurements/tables/library_qc.rds","06_reported_regions/tables/adult_genes.rds",
  "06_reported_regions/historical/annotations/gene_calls.rds","07_regional_counts/tables/adult_genes.rds",
  "09_endpoint_effects/tables/adult_genes_effects.tsv.gz","70_purkinje/tables/neuronal_mappings.tsv.gz",
  file.path(tables,c("tested.rds","annotated.rds","sample_order.tsv")),
  file.path(assay_tables,c("legacy56/dmr_assignments.rds","legacy56/measured.rds","legacy62/state_labels.tsv.gz",
                         "legacy62/peaks.rds","legacy86/gene_ub.tsv.gz","legacy86/gene_marks.rds")))
svg <- c(Sys.glob(file.path(dirname(lab_tables),"6[89][a-d]_*/*.svg")),
         Sys.glob(file.path(dirname(lab_tables),"70[a-d]_*/*.svg")),
         Sys.glob(file.path(dirname(lab_tables),"63_mecp2_master_heatmap/63*/*.svg")))
stopifnot(length(svg)==16L)
original <- c(list.files(file.path(source5,"code"),full.names=TRUE,pattern="\\.(R|py|sh)$"),
              list.files(file.path(source5,"verify/code"),full.names=TRUE,pattern="\\.(R|py)$"),
              "../reviews/audit_methylation/correct_gene_handoff.R")
receipt <- function(family,paths) {
  stopifnot(all(file.exists(paths)))
  data.frame(family,path=unname(paths),bytes=file.size(paths),
      sha256=unname(vapply(paths,function(p) digest::digest(file=p,algo="sha256"),"")))
}
records <- rbind(receipt("release",data),receipt("rebuilt",saved),receipt("SVG",svg),
                 receipt("lab source",c(program,file.path(lab,"_shared_config.R"))),receipt("audit source",original))
write_precise(records,file.path(proof5,"65p_inputs.tsv"))
print(table(records$family))
missing <- file.path(lab_tables,"62_mecp2_peak_chromatin_signal.tsv")
cat("Original heatmap cache exists",file.exists(missing),"\n")
r <- c("dplyr","data.table","tidyr","GenomicFeatures","TxDb.Mmusculus.UCSC.mm10.knownGene","GenomicRanges",
        "IRanges","digest","reticulate","splines")
v <- data.frame(environment="mariner_env",package=c("R",r),
              version=c(as.character(getRversion()),vapply(r,function(k) as.character(packageVersion(k)),"")))
metadata <- reticulate::import("importlib.metadata")
p <- c("pyBigWig","numpy","pandas","scipy","statsmodels","pyarrow","matplotlib")
v <- rbind(v,data.frame(environment="astra",package=c("Python",p),
    version=c(reticulate::py_config()$version_string,vapply(p,function(k) metadata$version(k),""))))
print(v)
write_precise(v,file.path(proof5,"65p_versions.tsv"))
