# 16_external_rna/section_16k_count_models.R
# Which genes respond when external RNA libraries are the replicates?
# Unit    A gene × physical library, tested within one explicit contrast
# Inputs  16c exon counts, 16d body and intronic counts and 16j memberships
# Outputs 16_external_rna/models/*/{effects,logCPM,normalization,fit} per contrast
# From research/R in mariner_env run   Rscript 16_external_rna/section_16k_count_models.R

suppressPackageStartupMessages(library(edgeR))
out <- "16_external_rna/models"
tables <- "16_external_rna/tables"
stages <- "16_external_rna/stages"
count_files <- c(exon = "star_counts_primary.tsv.gz",body = "body_counts_body.tsv.gz",
                 introns = "body_counts_introns.tsv.gz")
read_members <- function(stage) {
  d <- read.delim(file.path(stages,stage,"public_contrast_membership.tsv"),check.names = FALSE)
  stopifnot(!anyDuplicated(d[c("contrast","run_accession")]),
            all(d$condition %in% c("control","perturbed")))
  d
}
core <- read_members("TRAP_KD")
provisional <- read_members("fans_provisional")
small <- read_members("implementation_check")
confirmed <- read_members("fans_confirmed")
for (field in names(confirmed)) {
  stopifnot(identical(confirmed[[field]],core[[field]][core$contrast != "brd4"]))
}
matrices <- lapply(count_files,function(file) {
  d <- read.delim(file.path(tables,file),row.names = 1L,check.names = FALSE)
  x <- as.matrix(d)
  stopifnot(all(x >= 0),!anyNA(x),all(x == round(x)))
  x
})
print(sessionInfo())

# 16k.1  Work through the Brd4 treatment contrast
# Inspect the control libraries and unfiltered counts before any processing.
# The effect is perturbed minus control. The developmental and background
# comparisons have no external counts and never enter the models.
brd4 <- core[core$contrast == "brd4", ]
print(brd4[c("run_accession","condition","rep")])
example <- matrices$exon[,brd4$run_accession]
annotation <- read.delim("10_rna/tables/gencode_vM10_genes_bed_coordinates.tsv")
candidates <- annotation$gene_id[annotation$gene_symbol %in% c("Brd4","Bap1","Eomes","Etv1")]
print(example[candidates, ,drop = FALSE])

# 16k.2  Model one measurement at a time
# Filter on the design, recalculate library sizes over tested rows, then
# estimate TMM factors and robust dispersion. One BH family per test and
# contrast. The nominal replicate number is a technical sensitivity only.
fit_response <- function(measured,group,nominal_block = FALSE) {
  group$condition <- factor(group$condition,levels = c("control","perturbed"))
  ctrl <- group$condition == "control"
  if (nominal_block) {
    # Only the Etv1 comparison had the six corresponding label pairs.
    # The confirmed Top1/Top2b controls do not span labels seven to twelve.
    stopifnot(identical(sort(group$rep[ctrl]),1:6),identical(sort(group$rep[!ctrl]),1:6))
    group$nominal_replicate <- factor(group$rep)
    design <- model.matrix(~ nominal_replicate + condition,data = group)
  } else design <- model.matrix(~ condition,data = group)
  treatment <- match("conditionperturbed",colnames(design))
  stopifnot(!is.na(treatment),all(table(group$condition) >= 2L),nrow(design) > ncol(design))
  raw <- measured[,group$run_accession,drop = FALSE]
  y <- DGEList(counts = raw,group = group$condition)
  keep <- filterByExpr(y,design = design)
  not_tested <- rownames(y)[!keep]
  y <- y[keep, ,keep.lib.sizes = FALSE]
  y <- calcNormFactors(y,method = "TMM")
  y <- estimateDisp(y,design,robust = TRUE)

  # Compare the published-style likelihood-ratio test with the robust
  # quasi-likelihood F test, retaining identical gene order.
  fit_lrt <- glmFit(y,design)
  fit_ql <- glmQLFit(y,design,robust = TRUE)
  lrt <- topTags(glmLRT(fit_lrt,coef = treatment),n = Inf,sort.by = "none")$table
  ql <- topTags(glmQLFTest(fit_ql,coef = treatment),n = Inf,sort.by = "none")$table
  stopifnot(identical(rownames(lrt),rownames(ql)),identical(rownames(lrt),rownames(raw)[keep]))
  normalized <- cpm(y,normalized.lib.sizes = TRUE)
  log_cpm <- cpm(y,normalized.lib.sizes = TRUE,log = TRUE,prior.count = 2)
  effects <- data.frame(gene_id = rownames(lrt),lrt[c("logFC","logCPM","LR","PValue","FDR")],
    QL_logFC = ql$logFC,QL_F = ql$F,QL_PValue = ql$PValue,QL_FDR = ql$FDR,
    control_CPM = rowMeans(normalized[,ctrl,drop = FALSE]),
    perturbed_CPM = rowMeans(normalized[,!ctrl,drop = FALSE]),
    mean_logCPM_difference = rowMeans(log_cpm[,!ctrl,drop = FALSE])-rowMeans(log_cpm[,ctrl,drop = FALSE]),
    n_control = sum(ctrl),n_perturbed = sum(!ctrl))
  group$raw_assigned_fragments <- colSums(raw)
  group$filtered_assigned_fragments <- y$samples$lib.size
  group$norm_factor <- y$samples$norm.factors
  list(effects = effects,logCPM = data.frame(gene_id = rownames(log_cpm),log_cpm),
       normalization = group,excluded = data.frame(gene_id = not_tested),
       fit = list(dge = y,design = design,fit_lrt = fit_lrt,fit_ql = fit_ql))
}
brd4_response <- fit_response(matrices$exon,brd4)
print(brd4_response$fit$design)
print(brd4_response$effects[brd4_response$effects$gene_id %in% candidates, ])
print(head(brd4_response$excluded))

# 16k.3  Save model inputs, exclusions and unrounded results
# The provisional and confirmed Etv1 accessions are identical. They remain
# separately labeled to keep the chronology of control selection visible.
save_model <- function(result,folder,name) {
  dir.create(folder,recursive = TRUE,showWarnings = FALSE)
  for (field in c("effects","logCPM","normalization","excluded")) {
    extension <- if (field == "normalization") ".tsv" else ".tsv.gz"
    path <- file.path(folder,paste0(name,"_",field,extension))
    readr::write_tsv(result[[field]],path,num_threads = 1)
  }
  saveRDS(result$fit,file.path(folder,paste0(name,"_fit.rds")))
  d <- result$effects
  data.frame(folder,contrast = name,tested = nrow(d),excluded = nrow(result$excluded),
             n_lrt_q01 = sum(d$FDR < .01),n_ql_q01 = sum(d$QL_FDR < .01))
}
summaries <- list(save_model(brd4_response,file.path(out,"exon"),"brd4"))

# 16k.4  FANS measurements cover intronic fragments as well as exons
# Keep the two-per-group programming check in a separate location. It was
# only an implementation exercise and provides no scientific comparison.
for (measure in names(matrices)) {
  counts <- matrices[[measure]]
  # The final exon pass included Brd4. Body and intron models stopped at
  # the confirmed FANS stage. Preserve its row numbers in the design, too.
  membership <- if (measure == "exon") core else confirmed
  for (label in setdiff(unique(membership$contrast),"brd4")) {
    cat(format(Sys.time(),tz = "UTC"),measure,label,"\n")
    group <- membership[membership$contrast == label, ]
    result <- fit_response(counts,group)
    summaries[[length(summaries)+1L]] <- save_model(result,file.path(out,measure),label)
  }
  for (blocked in c(FALSE,TRUE)) {
    folder <- if (blocked) paste0(measure,"_nominal_block") else measure
    result <- fit_response(counts,provisional,blocked)
    summaries[[length(summaries)+1L]] <- save_model(result,file.path(out,folder),"etv1_provisional")
  }
  diagnostic <- fit_response(counts,small)
  summaries[[length(summaries)+1L]] <- save_model(diagnostic,file.path(out,"implementation_check",measure),
                                                   "etv1_provisional")
}
summary <- do.call(rbind,summaries)
print(summary)
readr::write_tsv(summary,file.path(tables,"public_model_counts.tsv"))
cat("Saved",nrow(summary),"models under",out,"\n")
