# 16_external_rna/section_16y_deferred_trap.R
# Deferred. Are the Brd4-associated genes independently enriched in tagged ribosomes?
# Unit    An external reference library, then a tested common gene
# Inputs  16a candidate manifests and 16j planned groups. The 27 individual
#         STAR results and the resulting 16k models were never available here.
# Outputs 16_external_rna/tables/deferred_trap_status.tsv, conditional estimates only
#         if supplied measurements exist
# From research/R in mariner_env run   Rscript 16_external_rna/section_16y_deferred_trap.R

suppressPackageStartupMessages(library(dplyr))
source("16_external_rna/public_models.R")
source("16_external_rna/gene_adjustment.R")
source("16_external_rna/match_columns.R")
source("16_external_rna/block_sampling.R")
out <- "16_external_rna/tables"
models <- "16_external_rna/models/exon"
manifest <- bind_rows(lapply(c("sample_manifest.tsv","sample_manifest_background.tsv"),function(file)
  read.delim(file.path(out,file),quote = ""))) %>% filter(assay %in% c("TRAP_CD1","TRAP_background"))
planned <- read.delim(file.path(out,"planned_trap_comparisons.tsv"))
normal <- read.delim("14_perturbations/tables/zhao_published_normal_transcripts.tsv.gz",quote = "",
                     na.strings = c("","NA")) %>% filter(!is.na(gid))
counts <- data.table::fread(file.path(out,"star_counts_primary.tsv.gz"),data.table = FALSE,nThread = 1)
core <- data.table::fread("16_external_rna/stages/TRAP_KD/full_exon_joint_gene_effects.tsv.gz",
                           data.table = FALSE,nThread = 1)
deferred <- "16_external_rna/deferred"
status <- manifest %>% transmute(run_accession,assay,condition,rep,
      counted = run_accession %in% names(counts),planned_contrast = run_accession %in% planned$run_accession)
print(count(status,assay,condition,counted))
readr::write_tsv(status,file.path(out,"deferred_trap_status.tsv"))
cat(sum(!status$counted),"individual references without STAR counts\n")

# 16y.1  Conditional sample-identity checks
# Match each GFP, input or no-IVE IP group to its own published columns.
# A pooled track has no within-group fingerprint. Exclude it from this test.
check_labels <- function(label,assay_id,condition_id,columns,log_cpm) {
  ids <- filter(manifest,assay == assay_id,condition == condition_id)$run_accession
  stopifnot(length(ids) == length(columns),all(ids %in% colnames(log_cpm)))
  published <- normal %>% group_by(gid) %>% summarise(across(all_of(columns),mean),.groups = "drop") %>%
    filter(gid %in% rownames(log_cpm))
  a <- as.matrix(published[columns])
  b <- log_cpm[published$gid,ids]
  keep <- rowMeans(a) > -1 & rowMeans(b) > -1
  matched <- match_expression(a[keep, ],b[keep, ])
  data.frame(group = label,published = columns,run_accession = matched$ordered,
             n_genes = sum(keep),residual_correlation = matched$correlation)
}

# 16y.2  Restrict the common RNA response to genes measured on normal TRAP
# The requested extra model adds a control log CPM and a response covariate.
# Keep tested GFP enrichment separate from the age comparison.
compare_ip <- function(common,ip) {
  source <- inner_join(common,ip,by = "gid",relationship = "many-to-one")
  stream <- pcg64(56481L)
  rows <- list()
  for (age in rna_ages) {
    x <- filter(source,stage == age)
    groups <- list(all_IP_tested = x,GFP_IP_enriched = filter(x,GFP_IP_logFC >= 1),
                   GFP_IP_enriched_q05 = filter(x,GFP_IP_logFC >= 1,GFP_IP_q < .05),
                   GFP_IP_not_enriched = filter(x,GFP_IP_logFC <= 0))
    for (label in names(groups)) {
      d <- groups[[label]]
      if (nrow(d) < 15L) next
      base <- baseline_design(d,paste0(rna_panels,"_baseline"))
      context <- cbind(base,as.matrix(d[c(normal_terms,specificity_terms,"normalTRAP")]))
      residual <- adjust_changes(d,c("bap1",rna_panels),context)
      raw <- vapply(rna_panels,function(panel) cor(d$bap1,d[[panel]]),numeric(1))
      partial <- vapply(rna_panels,function(panel) cor(residual$bap1,residual[[panel]]),numeric(1))
      rows[[length(rows)+1L]] <- data.frame(stage = age,group = label,panel = rna_panels,n = nrow(d),
                                            raw_pearson = raw,partial_pearson = partial)
      ci <- correlation_difference(residual,residual$bap1,residual$brd4,residual$etv1,stream)$interval
      rows[[length(rows)+1L]] <- data.frame(stage = age,group = label,panel = "brd4_minus_etv1",n = nrow(d),
        raw_pearson = raw["brd4"]-raw["etv1"],partial_pearson = partial["brd4"]-partial["etv1"],
        ci_low = ci[1],ci_high = ci[2])
    }
  }
  bind_rows(rows)
}

# 16y.3  Only actual individual captures can supply these comparisons
# If the deposited series is later counted, use the 16j memberships and
# the 16k count model for each planned group. No retrieval is attempted.
required <- file.path(models,paste0(unique(planned$contrast),"_effects.tsv.gz"))
if (all(status$counted) && all(file.exists(required))) {
  dir.create(deferred,recursive = TRUE,showWarnings = FALSE)
  x <- as.matrix(counts[-1])
  rownames(x) <- sub("\\..*$","",counts$gene_id)
  stopifnot(!anyDuplicated(rownames(x)))
  log_cpm <- log2(sweep(1e6*x,2,colSums(x),"/")+.25)
  matched <- list()
  for (day in c("d4","d8")) {
    matched[[paste0(day,"_GFP")]] <- check_labels(paste0(day,"_GFP"),"TRAP_CD1",day,
                                   paste0("GFP_",day,"_",seq_len(if (day == "d4") 6L else 7L)),log_cpm)
    matched[[paste0(day,"_input")]] <- check_labels(paste0(day,"_input"),"TRAP_background",paste0(day,"_input"),
                                   paste0("input_",day,"_",1:4),log_cpm)
    matched[[paste0(day,"_noIVE_IP")]] <- check_labels(paste0(day,"_noIVE_IP"),"TRAP_background",
                             paste0(day,"_nogfp_IP"),paste0("IP_",day,"_",1:3),log_cpm)
  }
  readr::write_tsv(bind_rows(matched),file.path(deferred,"trap_normal_background_fingerprints.tsv"))
  response <- public_matrix("exon","trap_d8_vs_d4")
  published <- normal %>% group_by(gid) %>% summarise(published = mean(normal_d8_minus_d4),.groups = "drop")
  joint <- inner_join(published,response,by = "gid",relationship = "one-to-one")
  agreement <- data.frame(n = nrow(joint),pearson = cor(joint$published,joint$logFC),
    spearman = cor(joint$published,joint$logFC,method = "spearman"),
    sign_agreement = mean(sign(joint$published) == sign(joint$logFC)))
  readr::write_tsv(agreement,file.path(deferred,"raw_trap_normal_published_agreement.tsv"))
  extended <- response %>% transmute(gid,normalTRAP = logFC,normalTRAP_baseline = control_CPM) %>%
     filter(normalTRAP_baseline >= 1,is.finite(normalTRAP))
  common <- inner_join(core,extended,by = "gid",relationship = "many-to-one")
  ip <- public_matrix("exon","trap_d8_GFP_minus_noIVE_IP") %>%
    transmute(gid,GFP_IP_logFC = logFC,GFP_IP_q = FDR)
  readr::write_tsv(compare_ip(common,ip),file.path(deferred,"raw_trap_IP_enriched_sensitivity.tsv"))
} else cat("Only the availability table was generated. No individual TRAP background test is supported.\n")
