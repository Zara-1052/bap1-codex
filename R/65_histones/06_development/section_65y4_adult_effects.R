# 65_histones/06_development/section_65y4_adult_effects.R
# At a developmental peak, is adult H2AK119ub higher or lower in mutants?
# Unit    One fixed peak or summit tested over twelve adult libraries.
# Inputs  65y library sizes and 65y3 paired midpoint count matrix.
# Outputs 65_histones/06_development/tables/{norm.tsv,tests.tsv.gz,
#         model_inputs.rds} and four RDS files in models/.
# From research/R in mariner_env run
# Rscript 65_histones/06_development/section_65y4_adult_effects.R

suppressPackageStartupMessages(library(edgeR))
source("shared/precision.R")
out <- "65_histones/06_development/tables"
dir.create(file.path(out,"models"),showWarnings=FALSE)
counts <- read.delim(file.path(out,"counts.tsv.gz"),check.names=FALSE)
samples <- read.delim(file.path(out,"libraries.tsv"),check.names=FALSE)
meta <- samples[samples$reference=="lab",]
meta$condition <- factor(meta$condition,levels=c("control","mutant"))
design <- model.matrix(~factor(collection_date)+condition,meta)
rownames(design) <- meta$sample
print(design)
balance <- with(meta,table(condition,collection_date))
stopifnot(all(balance[1,]==balance[2,]),qr(design)$rank==5L,colnames(design)[5]=="conditionmutant")
data.table::setDTthreads(1L)

# 1. Filter on pooled abundance only, without using the genotype labels.
# A region absent from adult peak calls can still carry enough fragments.
measurements <- function(region) {
  d <- counts[counts$region==region,]
  matrix <- as.matrix(d[meta$sample])
  rownames(matrix) <- d$dev_id
  stopifnot(is.integer(matrix),all(matrix>=0L),identical(colnames(matrix),rownames(design)))
  keep <- rowSums(matrix)>=24L
  print(table(development=d$group,retained=keep))
  list(y=matrix,keep=keep,dev_id=d$dev_id,region=region)
}
full <- measurements("full")
summit <- measurements("summit")
saveRDS(list(full=full,summit=summit,meta=meta,design=design),file.path(out,"model_inputs.rds"))

# 2. The primary library size counts every distinct high-quality
# autosomal fragment. TMM additionally recenters on the measured
# intervals. Estimate variability afresh in each region and method.
fit <- function(d,method) {
  library <- DGEList(d$y[d$keep,],lib.size=meta$unique)
  library <- calcNormFactors(library,method=method)
  scaling <- data.frame(region=d$region,method,sample=meta$sample,gt=meta$condition,
                        n=library$samples$lib.size,factor=library$samples$norm.factors)
  library <- estimateDisp(library,design,robust=TRUE)
  model <- glmQLFit(library,design,robust=TRUE,legacy=FALSE)
  statistics <- glmQLFTest(model,coef="conditionmutant")$table
  stopifnot(identical(rownames(statistics),as.character(d$dev_id[d$keep])),
            all(is.finite(as.matrix(statistics))),all(sign(statistics$logFC)==sign(model$coefficients[,5])))
  # Keep every excluded row for downstream denominators. Adjust the
  # eligible tests in one population and normalization family at a time.
  results <- data.frame(region=d$region,method,dev_id=d$dev_id,eligible=d$keep,
                        coefficient=NA_real_,p=NA_real_,q=NA_real_)
  results$coefficient[d$keep] <- statistics$logFC
  results$p[d$keep] <- statistics$PValue
  results$q[d$keep] <- p.adjust(statistics$PValue,method="BH")
  labels <- with(results,ifelse(!eligible,"low",ifelse(q<.05,ifelse(coefficient>0,"up","dn"),"unresolved")))
  print(table(development=counts$group[counts$region==d$region],adult=labels))
  cat(d$region,method,"common dispersion",library$common.dispersion,"\n")
  raw <- list(design=design,y=d$y,keep=d$keep,samples=library$samples,
       dispersion=library$tagwise.dispersion,common=library$common.dispersion,
       coefficients=model$coefficients,statistics=statistics)
  saveRDS(raw,file.path(out,"models",paste0(d$region,"_",method,".rds")))
  list(norm=scaling,tests=results)
}
# 3. Follow the primary result through the other three fits.
baseline <- fit(full,"none")
print(head(baseline$tests))
fits <- list(baseline,fit(full,"TMM"),fit(summit,"none"),fit(summit,"TMM"))
write_precise(do.call(rbind,lapply(fits,"[[","norm")),file.path(out,"norm.tsv"))
write_precise(do.call(rbind,lapply(fits,"[[","tests")),file.path(out,"tests.tsv.gz"))
cat("Saved four fits and full-resolution test probabilities in",out,"\n")
print(sessionInfo())
