# Full-precision stage comparisons for the two ATAC reanalyses.
# Input and probability criteria are in verification/rna/PRECISION.md.
source("verification/rna/atac_checks.R")
original_model <- function(program,index) {
  source <- if (program=="v6_de") "64_repeat" else "64_models"
  file.path("verification/rna/iterations",source,program,sprintf("fit_%02d.rds",index))
}
model_evidence <- function(file,program,index,variant=NULL) {
  observed <- readRDS(file)
  archived <- readRDS(original_model(program,index))
  label <- paste(program,index,if (is.null(variant)) basename(file) else variant)
  if (!identical(observed$rows,archived$rows) ||
      !identical(rownames(observed$values),rownames(archived$values)) ||
      !identical(dimnames(observed$design),dimnames(archived$design)) ||
      !identical(names(observed$values),names(archived$values)))
      stop("Row, sample or design identity mismatch in ",label)
  list_or_factor <- function(x) if (is.data.frame(x)) x else data.frame(size=as.numeric(x))
  checks <- list()
  checks$design <- compare_sheet(as.data.frame(observed$design,check.names=FALSE),
    as.data.frame(archived$design,check.names=FALSE),paste(label,"design"),atol=0,rtol=0)
  checks$scale <- compare_sheet(as.data.frame(list_or_factor(observed$factors)),as.data.frame(list_or_factor(archived$factors)),
              paste(label,"size factors"),atol=1e-12,rtol=1e-12)
  checks$disp <- compare_sheet(data.frame(value=observed$dispersion),
              data.frame(value=archived$dispersion),paste(label,"dispersion"),atol=1e-9,rtol=1e-9)
  if (!is.null(archived$threshold)) checks$threshold <- compare_sheet(
              data.frame(value=observed$threshold),data.frame(value=archived$threshold),
              paste(label,"independent filter"),atol=1e-12,rtol=1e-12)
  x <- observed$values
  y <- archived$values
  probabilities <- intersect(names(x),c("pvalue","padj","PValue","FDR"))
  effect <- setdiff(names(x),probabilities)
  checks$estimate <- compare_sheet(x[effect],y[effect],paste(label,"fit"),atol=1e-9,rtol=1e-9,
                                   signed=c("log2FoldChange","logFC"))
  for (field in probabilities) {
    stopifnot(identical(x[[field]]<.05,y[[field]]<.05),identical(x[[field]]<.5,y[[field]]<.5))
  }
  checks$prob <- compare_sheet(x[probabilities],y[probabilities],paste(label,"probability"),
                    atol=0,rtol=1e-8,hits=probabilities,signed=probabilities)
  cat(label,nrow(x),"tested input rows\n")
  do.call(rbind,checks)
}
