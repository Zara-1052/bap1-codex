# 16_external_rna/section_16p_library_scores.R
# Does the common-gene association recur among individual libraries?
# Unit    One physical RNA library, conditional on gene weights from the other study
# Inputs  10d/e normalized counts, 16j memberships, 16k TMM values and 16o residuals
# Outputs 16_external_rna/stages/*/full_*_{bap1_library,external_library,external_direct}_signatures.tsv
# From research/R in cleave run   Rscript 16_external_rna/section_16p_library_scores.R

suppressPackageStartupMessages(library(dplyr))
source("16_external_rna/public_models.R")
source("16_external_rna/gene_adjustment.R")
source("16_external_rna/external_scores.R")
out <- "16_external_rna/stages"
tests <- data.frame(stage = c(rep("fans_confirmed",3),"TRAP_KD"),
                    measure = c("exon","body","introns","exon"))
laboratory <- lapply(setNames(rna_ages,rna_ages),rna_libraries)
weights_for <- function(phase,measure) {
  data.table::fread(file.path(out,phase,paste0("full_",measure,"_residual_weights.tsv.gz")),
                    nThread = 1,data.table = FALSE)
}

# 16p.1  Score each adult Bap1 library by the residual Brd4 response
# A positive score means relatively more RNA among genes increased after
# Brd4 knockdown. The genotype comparison is mutant minus control.
weights <- weights_for("TRAP_KD","exon")
adult <- filter(weights,stage == "adult")
lab <- laboratory$adult
genes <- intersect(adult$gid,rownames(lab$counts))
brd4 <- response_weights(adult$brd4[match(genes,adult$gid)])
log_counts <- log2(lab$counts[genes, ]+1)
scores <- drop(crossprod(log_counts,brd4))
print(scores)
print(library_effect(scores,lab$metadata))

# 16p.2  Reverse the measurement and allow for shared controls
# For Etv1 minus Top1/Top2b, the shared controls carry coefficients of
# -1/6 and +1/6 on the same CPM scale. Their contribution cancels exactly.
external <- public_libraries("exon",rna_panels,"TRAP_KD")
public_ids <- intersect(adult$gid,rownames(external$common))
bap1 <- response_weights(adult$bap1[match(public_ids,adult$gid)])
fixed <- drop(crossprod(external$common[public_ids, ],bap1))
etv1 <- external$groups$etv1
top <- external$groups$top1_2b
print(fixed[intersect(etv1$control,top$control)])
print(shared_difference(fixed,fixed,etv1,top))

# 16p.3  Repeat across common populations and retain individual scores
# Measurement-specific TMM normalization is used within each contrast and
# for direct comparisons with disjoint samples. The common CPM comparison
# is also included for those disjoint contrasts.
for (i in seq_len(nrow(tests))) {
  phase <- tests$stage[i]
  measure <- tests$measure[i]
  weights <- weights_for(phase,measure)
  panels <- intersect(rna_panels,names(weights))
  external <- public_libraries(measure,panels,phase)
  results <- lapply(rna_ages,function(age) {
    reciprocal_scores(filter(weights,stage == age),age,panels,external,laboratory[[age]])
  })
  for (field in c("bap1_library","external_library","external_direct","individual")) {
    values <- bind_rows(lapply(results,"[[",field))
    path <- file.path(out,phase,paste0("full_",measure,"_",field,"_signatures.tsv"))
    readr::write_tsv(values,path,na = "")
    cat(path,nrow(values),"rows\n")
  }
}
