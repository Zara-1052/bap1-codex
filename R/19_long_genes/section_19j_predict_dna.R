# 19_long_genes/section_19j_predict_dna.R
# Does early RNA improve prediction of adult DNA change on held-out chromosomes?
# Unit    One unselected long gene evaluated on its held-out chromosome
# Inputs  19e 100 kb measured genes and covariates
# Outputs 19_long_genes/tables/lab100_forecast_{regime}_{method}_*.tsv.gz
# From research/R in mariner_env run   Rscript 19_long_genes/section_19j_predict_dna.R

suppressPackageStartupMessages(library(dplyr))
source("19_long_genes/forecast_models.R")
out <- "19_long_genes/tables"
# Recover the study's import of the ten-digit table rebuilt in 19e.
pd <- reticulate::import("pandas",convert = FALSE)
genes <- reticulate::py_to_r(pd$read_table(file.path(out,"lab100_genes.tsv.gz")))
methods <- c("trees","ridge")
early <- c("PC1","enh","gene","ac","ub","me3","exons","share","total")
current <- c("PC1","enh","gene","ac","ub","me3","exons","atac")
sequence <- c("log_length","density","common_fraction")
normal <- c("normal_ex","P14_ex","P7_ex","adult_GC_defined_specificity","d8_enh","d14_enh","d14_gene",
            "d4_signal","d8_signal","d14_signal","wt_brd_signal","enh_touch","d8_gene")
states <- c("P7_diff2_vs_GCP_logFC","P14_defined_vs_diff2_logFC","adult_vs_P14_defined_logFC")
responses <- paste0("adult_",outcomes,"_diff")
cat("Extra Trees library",reticulate::py_to_r(reticulate::import("sklearn",convert = FALSE)[["__version__"]]),"\n")

# 19j.1  Define nested predictor sets before fitting
# "Prior" includes early changes. "Current" additionally includes the
# contemporaneous adult phenotype. The latter is a descriptive benchmark.
base_names <- c("prior_no_RNA","prior_no_DNA","prior_no_structure","prior_no_ac","prior_no_ub","prior_no_me3",
                "plus_late_no_RNA","plus_current_no_RNA","plus_current_no_DNA","plus_late_no_adult_RNA",
                "plus_current_no_adult_RNA","plus_current_no_adult_structure","plus_current_no_adult_ub",
                "plus_current_no_adult_ac","initial","prior","initial","initial","sequence","reference_states")
comparisons <- data.frame(
  addition = c("before_RNA","before_DNA","before_pc","before_ac","before_ub","before_me3",
               "after_late_RNA","after_recent_RNA","after_recent_DNA","late_RNA","recent_RNA",
               "recent_pc","recent_ub","recent_ac","prior_all","recent_all","RNA_only","DNA_only","reference","initial"),
  base = base_names,
  full = c(rep("prior",6),"plus_late","plus_current","plus_current","plus_late",rep("plus_current",4),
           "prior","plus_current","initial_RNA","initial_DNA","reference_states","initial"))
feature_sets <- function(regime) {
  level <- if (regime == "control") "base" else "mean"
  expression <- if (regime == "DESeq2") "p12_RNA" else "early_exons_diff"
  reference <- c(sequence,normal,if (regime == "state") states)
  initial <- c(reference,paste0("early_",early,"_",level))
  changes <- paste0("early_",early,"_diff")
  changes[early == "exons"] <- expression
  now <- unlist(lapply(current,function(x) paste0("adult_",x,"_",c("mean","diff"))))
  full <- c(initial,changes)
  sets <- list(sequence = sequence,reference_states = reference,initial = initial,
    initial_RNA = c(initial,expression),initial_DNA = c(initial,tail(changes,2)),prior = full,
    plus_late = c(full,"adult_exons_mean","adult_exons_diff"),plus_current = c(full,now))
  omit <- list(RNA = expression,DNA = tail(changes,2),structure = changes[1:3],ac = changes[4],ub = changes[5],
               me3 = changes[6],adult_RNA = "adult_exons_diff",adult_structure = paste0("adult_",early[1:3],"_diff"),
               adult_ub = "adult_ub_diff",adult_ac = "adult_ac_diff")
  for (i in seq_len(nrow(comparisons))) {
    base <- comparisons$base[i]
    if (base %in% names(sets)) next
    terms <- sets[[comparisons$full[i]]]
    removed <- omit[[sub("^.*_no_","",base)]]
    stopifnot(length(removed) > 0,all(removed %in% terms))
    sets[[base]] <- setdiff(terms,removed)
  }
  sets
}

# 19j.2  Common complete cases keep every increment paired
# Include genes in none of the original contact panels. This excludes the
# Brd4/Etv1 comparisons that motivated the prediction analysis.
cohort <- function(regime,sets) {
  support <- if (regime == "independent") genes$full_support & genes$measured else genes$main
  selected <- support & genes$panel == "other" & is.finite(genes$p12_mean) & genes$p12_mean >= 10
  if (regime == "expressed") selected <- selected & genes$p12_mean >= 100 & genes$adult_mean >= 100
  candidates <- genes[which(selected), ]
  fields <- unique(c(unlist(sets,use.names = FALSE),responses))
  available <- complete.cases(candidates[fields])
  list(data = candidates[available, ],audit = data.frame(gid = candidates$gid,chrom = candidates$chrom,available))
}
example <- cohort("mean",feature_sets("mean"))
print(table(example$audit$available))
print(head(example$data[c("gid","chrom","early_exons_diff","adult_share_diff")]))

# 19j.3  Hold out one complete chromosome at a time
# Only training genes determine means, standard deviations and fitted
# coefficients or trees. Prediction gain uses the same observed outcomes.
forecast <- function(regime,method) {
  sets <- feature_sets(regime)
  population <- cohort(regime,sets)
  d <- population$data
  y <- as.matrix(d[responses])
  header <- data.frame(cohort = regime,method,n = nrow(y),input_n = nrow(population$audit))
  predictions <- select(d,gid,chrom)
  estimated <- features <- scores <- gains <- chromosome <- list()
  for (name in names(sets)) {
    fields <- sets[[name]]
    x <- as.matrix(d[fields])
    storage.mode(x) <- "double"
    z <- predict_by_chromosome(x,y,d$chrom,method)
    estimated[[name]] <- z
    predictions[paste(name,outcomes,sep = "_")] <- as.data.frame(z)
    features[[name]] <- data.frame(header,model = name,p = length(fields),features = paste(fields,collapse = ","))
    errors <- colMeans((y-z)^2)
    scores[[name]] <- data.frame(header,model = name,outcome = outcomes,q2 = 1-errors/population_variance(y),
      rmse = sqrt(errors),rho = diag(cor(z,y,method = "spearman")),row.names = NULL)
    cat(format(Sys.time(),tz = "UTC"),regime,method,name,round(scores[[name]]$q2,4),"\n")
  }
  predictions[paste0("observed_",outcomes)] <- as.data.frame(y)
  for (i in seq_len(nrow(comparisons))) {
    item <- comparisons[i, ]
    result <- prediction_gain(estimated[[item$base]],estimated[[item$full]],y,d$chrom)
    before <- scores[[item$base]]$q2
    after <- scores[[item$full]]$q2
    stopifnot(max(abs(result$overall-(after-before))) < 1e-10)
    gains[[i]] <- data.frame(header,item,outcome = outcomes,q2_base = before,q2_full = after,gain = result$overall,
      lo = result$overall-result$half,hi = result$overall+result$half,positive = colSums(result$by_chrom > 0),
      row.names = NULL)
    chromosome[[i]] <- data.frame(header,item,outcome = rep(outcomes,each = 19L),chrom = autosomes,
      count = as.integer(table(factor(d$chrom,autosomes))),gain = as.vector(result$by_chrom),
      omitted = as.vector(result$omitted),row.names = NULL)
  }
  prefix <- file.path(out,paste0("lab100_forecast_",regime,"_",method,"_"))
  write_long(population$audit,paste0(prefix,"eligibility.tsv.gz"))
  for (field in c("features","score","gain","chromosome","prediction")) {
    table <- switch(field,features = bind_rows(features),score = bind_rows(scores),gain = bind_rows(gains),
                    chromosome = bind_rows(chromosome),prediction = predictions)
    write_long(table,paste0(prefix,field,".tsv.gz"),digits = 10L)
  }
}

# 19j.4  Separate model-class and population sensitivities
# Only the mean specification used Extra Trees. The six linear variants
# include the earlier tests of state, adult selection and expression level.
for (method in methods) {
  regimes <- if (method == "trees") "mean" else c("mean","control","DESeq2","state","independent","expressed")
  for (regime in regimes) forecast(regime,method)
}
