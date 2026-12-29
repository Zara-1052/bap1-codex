# 16_external_rna/section_16s_library_influence.R
# Is one external library responsible for the common-gene correlation?
# Unit    A biological library, omitted simultaneously from every affected panel
# Inputs  16k exon logCPM, 16o joint genes and 10d/e Bap1 normalized expression
# Outputs 16_external_rna/stages/TRAP_KD/core_library_scores.tsv, core_leaveone_*
# From research/R in cleave run   Rscript 16_external_rna/section_16s_library_influence.R

suppressPackageStartupMessages(library(dplyr))
source("16_external_rna/public_models.R")
source("16_external_rna/gene_adjustment.R")
source("16_external_rna/external_scores.R")
out <- "16_external_rna/stages/TRAP_KD"
panels <- rna_panels
external <- public_libraries("exon",panels,"TRAP_KD")
joint <- data.table::fread(file.path(out,"full_exon_joint_gene_effects.tsv.gz"),data.table = FALSE,nThread = 1)

# 16s.1  Remove one physical run from its treatment or control arm
# This diagnostic uses arithmetic logCPM differences and holds the full
# fitted normalization, covariates and gene set fixed. It does not re-fit
# edgeR dispersion using the smaller sample.
omit_library <- function(values,group,bap1,q) {
  response <- function(exclude) {
    kd <- setdiff(group$treated,exclude)
    control <- setdiff(group$control,exclude)
    difference <- rowMeans(values[,kd])-rowMeans(values[,control])
    residual <- difference-q %*% crossprod(q,difference)
    as.numeric(cor(bap1,residual))
  }
  complete <- response(character())
  omitted <- vapply(colnames(values),response,numeric(1))
  list(complete = complete,omitted = omitted)
}

# 16s.2  Keep the original edgeR-based weights for scoring each library
# The coefficients measured here are the scores used in the reciprocal
# tests, before computing any treatment-group mean.
scores <- details <- summaries <- list()
for (age in rna_ages) {
  genes <- filter(joint,stage == age)
  design <- cbind(baseline_design(genes,paste0(panels,"_baseline")),
                  as.matrix(genes[c(normal_terms,specificity_terms)]))
  weights <- adjust_changes(genes,c("bap1",panels),design)
  rownames(weights) <- weights$gid
  decomp <- svd(design,nv = 0)
  valid <- decomp$d > max(decomp$d)*max(dim(design))*.Machine$double.eps
  q <- decomp$u[,valid,drop = FALSE]
  residual <- as.numeric(genes$bap1-q %*% crossprod(q,genes$bap1))
  public <- list()
  for (panel in panels) {
    values <- external$tmm[[panel]][genes$gid, ]
    group <- external$groups[[panel]]
    stopifnot(identical(colnames(values),group$meta$run_accession))
    score <- drop(crossprod(values,response_weights(weights$bap1)))
    scores[[length(scores)+1L]] <- data.frame(stage = age,study = "external",panel,sample = names(score),
      condition = group$meta$condition,rep = group$meta$rep,n_genes = nrow(genes),score = unname(score))
    public[[panel]] <- omit_library(values,group,residual,q)
  }
  lab <- rna_libraries(age)
  ids <- intersect(genes$gid,rownames(lab$counts))
  values <- log2(lab$counts[ids, ]+1)
  for (panel in panels) {
    score <- drop(crossprod(values,response_weights(weights[ids,panel])))
    condition <- lab$metadata$condition[match(names(score),lab$metadata$sample)]
    scores[[length(scores)+1L]] <- data.frame(stage = age,study = "Bap1",panel,sample = names(score),
      condition = ifelse(condition == "mut","perturbed","control"),rep = NA_integer_,
      n_genes = length(ids),score = unname(score))
  }

  # 16s.3  A shared control changes both correlations in a paired difference
  # If a run is unique to panel A keep panel B at its complete estimate.
  compare <- public
  for (pair in combn(panels,2,simplify = FALSE)) {
    a <- public[[pair[1]]]
    b <- public[[pair[2]]]
    ids <- union(names(a$omitted),names(b$omitted))
    difference <- vapply(ids,function(id) {
      first <- if (id %in% names(a$omitted)) a$omitted[[id]] else a$complete
      second <- if (id %in% names(b$omitted)) b$omitted[[id]] else b$complete
      first-second
    },numeric(1))
    compare[[paste(pair,collapse = "_minus_")]] <- list(complete = a$complete-b$complete,omitted = difference)
  }
  for (name in names(compare)) {
    case <- compare[[name]]
    condition <- if (name %in% panels) external$groups[[name]]$meta$condition else "one physical library"
    details[[length(details)+1L]] <- data.frame(stage = age,panel = name,
      omitted_sample = names(case$omitted),omitted_condition = condition,
      pearson = unname(case$omitted),n_genes = nrow(genes),complete_pearson = case$complete)
    summaries[[length(summaries)+1L]] <- data.frame(stage = age,comparison = name,complete = case$complete,
       min_leaveout = min(case$omitted),max_leaveout = max(case$omitted),n_genes = nrow(genes))
  }
}
summary <- bind_rows(summaries)
print(summary)
readr::write_tsv(bind_rows(scores),file.path(out,"core_library_scores.tsv"),na = "")
readr::write_tsv(bind_rows(details),file.path(out,"core_leaveone_library_detail.tsv"))
readr::write_tsv(summary,file.path(out,"core_leaveone_library_summary.tsv"))
cat("Saved individual scores and influence estimates under",out,"\n")
