# 14_perturbations/section_14d_library_scores.R
# Do the published loss and gain signatures recur across individual animals?
# Unit    One fixed panel score per Bap1 library
# Inputs  10d and 10e normalized counts, 14b panels and 14c Bap1 measurements
# Outputs 14_perturbations/tables/signature_library_{background,scores,models}*
# From research/R in cleave run   Rscript 14_perturbations/section_14d_library_scores.R

suppressPackageStartupMessages(library(dplyr))
source("14_perturbations/library_scores.R")
out <- "14_perturbations/tables"
versions <- c(verified = "_verified",parent_id = "_parent_id",strict = "_strict",historical = "")
effects <- read.delim(file.path(out,"bap1_effects.tsv.gz"),quote = "",na.strings = c("","NA"))
panels <- lapply(versions,function(suffix) {
  read.delim(file.path(out,paste0("published_gene_sets",suffix,".tsv")),quote = "",na.strings = c("","NA"))
})
libraries <- list(adult = rna_libraries("adult"),p12 = rna_libraries("p12"))

# 14d.1  Assign all eligible genes to joint length/abundance cells
# Use the same assignments for every signature at one stage. Unlike 14c,
# the comparison is one fixed set versus every other eligible gene, and the
# expression binning uses log2(baseline) with no pseudocount.
assign_cells <- function(eligible) {
  genes <- eligible$genes
  genes$length_class <- as.integer(quantile_band(log10(genes$length))) - 1L
  genes$expression_class <- as.integer(quantile_band(log2(genes$baseline))) - 1L
  eligible$genes <- genes
  eligible
}
populations <- lapply(names(libraries),function(stage) {
  assign_cells(eligible_rna(effects,stage,libraries[[stage]]))
})
names(populations) <- names(libraries)
selected <- filter(panels$verified,panel == "brd4_loss",direction == "loss")$gid
adult <- populations$adult
print(with(adult$genes,table(length_class,expression_class)))
print(head(filter(adult$genes,gid %in% selected)))

# 14d.2  Equal-weight selected genes and their matched backgrounds
# If k selected genes share a cell, give the average over its controls
# weight k. A cell lacking controls contributes to the raw score only.
score_signature <- function(population,ids) {
  genes <- population$genes
  log_rna <- population$log_counts
  chosen <- genes$gid %in% ids
  if (sum(chosen) < 3L) return(NULL)
  raw <- colMeans(log_rna[chosen, ,drop = FALSE])
  cell <- interaction(genes$length_class,genes$expression_class,drop = TRUE,lex.order = TRUE)
  strata <- split(seq_len(nrow(genes)),cell)
  rows <- list()
  used <- logical(nrow(genes))
  weighted_background <- setNames(numeric(ncol(log_rna)),colnames(log_rna))
  for (indices in strata) {
    target <- indices[chosen[indices]]
    background <- indices[!chosen[indices]]
    if (!length(target) || !length(background)) next
    used[target] <- TRUE
    weighted_background <- weighted_background + length(target) * colMeans(log_rna[background, ,drop = FALSE])
    rows[[length(rows) + 1L]] <- data.frame(
      length_class = genes$length_class[target[1]],expression_class = genes$expression_class[target[1]],
      n_selected = length(target),n_background = length(background))
  }
  if (!any(used)) stop("No matched controls for ",ids[1])
  matched <- colMeans(log_rna[used, ,drop = FALSE]) - weighted_background / sum(used)
  list(raw = raw, matched_background = matched,n = c(raw = sum(chosen),matched_background = sum(used)),
       background = bind_rows(rows), used = genes$gid[used],omitted = genes$gid[chosen & !used])
}
brd4 <- score_signature(adult,selected)
print(head(brd4$background))
print(brd4$matched_background)
print(library_effect(brd4$matched_background,libraries$adult$metadata))

# 14d.3  Distinguish shared, exclusive and unmodified lists
# The contact list brd4_loss and the loss subset of brd4 remain distinct.
# Add the published loss-set intersections and both exclusive directions.
signature_sets <- function(published) {
  keys <- published %>% distinct(panel,direction) %>% arrange(panel,direction)
  sets <- list()
  for (i in seq_len(nrow(keys))) {
    key <- keys[i, ]
    ids <- published$gid[published$panel == key$panel & published$direction == key$direction]
    sets[[paste(key$panel,key$direction,sep = "/")]] <- ids
  }
  for (pair in combn(c("etv1","top1_2b","brd4"),2,simplify = FALSE)) {
    a <- sets[[paste0(pair[1],"/loss")]]
    b <- sets[[paste0(pair[2],"/loss")]]
    sets[[paste0(pair[1],"_only_vs_",pair[2],"/loss")]] <- setdiff(a,b)
    sets[[paste0(pair[2],"_only_vs_",pair[1],"/loss")]] <- setdiff(b,a)
    sets[[paste0(pair[1],"_and_",pair[2],"/loss")]] <- intersect(a,b)
  }
  sets
}

# 14d.4  Compare two complete signatures within each library
# Subtract the per-sample losses from gains first. This preserves the
# covariance when estimating differences between two signatures.
compare_scores <- function(scores,measure,stage,metadata) {
  main <- c("etv1","brd4","top1_2b")
  gain_minus_loss <- results <- list()
  model_row <- function(panel,direction,score) {
    data.frame(stage,panel,direction,measure,n_genes = NA_integer_,library_effect(score,metadata))
  }
  for (panel in main) {
    gain <- scores[[paste0(panel,"/gain")]][[measure]]
    loss <- scores[[paste0(panel,"/loss")]][[measure]]
    gain_minus_loss[[panel]] <- gain - loss
    results[[panel]] <- model_row(panel,"gain_minus_loss",gain-loss)
  }
  for (pair in combn(main,2,simplify = FALSE)) {
    a <- pair[1]
    b <- pair[2]
    label <- paste0(a,"_minus_",b)
    full <- gain_minus_loss[[a]] - gain_minus_loss[[b]]
    loss <- scores[[paste0(a,"/loss")]][[measure]] - scores[[paste0(b,"/loss")]][[measure]]
    results[[label]] <- bind_rows(model_row(label,"signature_difference",full),
                                  model_row(label,"loss_difference",loss))
  }
  bind_rows(results)
}
for (version in names(versions)) {
  sets <- signature_sets(panels[[version]])
  results <- values <- background <- list()
  for (age in names(populations)) {
    population <- populations[[age]]
    metadata <- libraries[[age]]$metadata
    scores <- lapply(sets,function(genes) score_signature(population,genes))
    for (key in names(scores)) {
      score <- scores[[key]]
      if (is.null(score)) next
      parts <- strsplit(key,"/",fixed = TRUE)[[1]]
      header <- data.frame(stage = age,panel = parts[1],direction = parts[2])
      background[[length(background)+1L]] <- data.frame(header,score$background)
      for (measure in c("raw","matched_background")) {
        signal <- score[[measure]]
        results[[length(results)+1L]] <- data.frame(header,measure,n_genes = unname(score$n[measure]),
                                                     library_effect(signal,metadata))
        values[[length(values)+1L]] <- data.frame(header,measure,sample = names(signal),score = unname(signal))
      }
    }
    for (measure in c("raw","matched_background")) {
      results[[length(results)+1L]] <- compare_scores(scores,measure,age,metadata)
    }
  }
  tables <- list(models = bind_rows(results),scores = bind_rows(values),background = bind_rows(background))
  print(filter(tables$models,panel == "brd4_loss",measure == "matched_background"))
  for (name in names(tables)) {
    label <- paste0("signature_library_",name,versions[[version]],".tsv")
    readr::write_tsv(tables[[name]],file.path(out,label),num_threads = 1,na = "")
    cat(label,nrow(tables[[name]]),"rows\n")
  }
}
