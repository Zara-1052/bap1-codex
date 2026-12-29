# 65_histones/01_runs/section_65b3_selected_pca.R
# Does the P12 genotype separate before selecting regions by its own differential test?
# Unit    Eight libraries represented by a common matrix of chromatin signals.
# Inputs  65b full or summit DiffBind fit, with all tested rows and one contrast.
# Outputs 65_histones/01_runs/early_ub/<pass>/pca/ plots, scores and transformed input matrices.
# From research/R in diffbind run   Rscript 65_histones/01_runs/section_65b3_selected_pca.R

suppressPackageStartupMessages(library(DiffBind))
source("shared/precision.R")
folder <- "65_histones/01_runs/early_ub"
stage <- Sys.getenv("HISTONE_COUNT","full")
stopifnot(stage %in% c("full","summit"))
saved <- readRDS(file.path(folder,stage,"fit.rds"))
object <- saved$object
samples <- read.delim(file.path(folder,"samples.tsv"))
out <- file.path(folder,stage,"pca")
dir.create(out,showWarnings=FALSE)
data.table::setDTthreads(1L)

# 1. In DiffBind 3.16, passing contrast=1 selects significant
# peaks. Omitting the contrast in dba.plotPCA retains all active
# peaks. The lower-level pv.getPlotData instead defaults to the
# first contrast when called without a contrast number.
model <- object$binding
selected <- DiffBind:::pv.getPlotData(object,contrast=1,th=.05,method=DBA_DESEQ2,
                                      bUsePval=FALSE,bLog=FALSE)
sets <- list(all=model,called=selected$binding)
print(vapply(sets,nrow,integer(1)))
print(head(model))
print(head(selected$binding))

# 2. Trace the transformation that produced the package panels.
# Exclude all-zero rows. For positive-count data with a maximum
# above one, values at or below one become zero after taking logs.
# The later three-mark comparison instead uses log2(x+1).
score <- function(x,name) {
  pc <- prcomp(t(x),center=TRUE,scale.=FALSE)
  percentage <- 100*pc$sdev^2/sum(pc$sdev^2)
  sample <- rownames(pc$x)
  j <- match(sample,samples$SampleID)
  stopifnot(!anyNA(j),!anyDuplicated(j))
  data.frame(set=name,sites=nrow(x),sample,genotype=samples$Condition[j],run=samples$dated_peaks[j],
    PC1=pc$x[,1],PC2=pc$x[,2],PC1_pct=percentage[1],PC2_pct=percentage[2],row.names=NULL)
}
all_scores <- measurements <- list()
for (name in names(sets)) {
  d <- sets[[name]]
  x <- as.matrix(d[,-(1:3)])
  active <- rowSums(x>0)>0
  values <- x[active,,drop=FALSE]
  if (max(values)>1) values <- log2(pmax(values,1))
  measurements[[name]] <- list(intervals=d[,1:3],included=active,values=values)
  # With six significant summit windows and eight samples the
  # package does not create a contrast PCA.
  if (nrow(values)>=ncol(values)) all_scores[[name]] <- score(values,name)
}
saveRDS(measurements,file.path(out,"inputs.rds"))
scores <- do.call(rbind,all_scores)
print(scores)
write_precise(scores,file.path(out,"scores.tsv"))
png(file.path(out,"all.png"))
dba.plotPCA(object,attributes=DBA_CONDITION)
dev.off()
if ("called" %in% names(all_scores)) {
  png(file.path(out,"called.png"))
  dba.plotPCA(object,contrast=1)
  dev.off()
}

# 3. Recover the superseded R script's two data selections.
# Its labels said all and selected. Both calls went through
# pv.getPlotData, then log2 was applied a second time. This
# illustrates why a check of the actual sample-by-site input matters.
if (stage=="full") {
  first <- DiffBind:::pv.getPlotData(object,attributes=DBA_CONDITION,method=DBA_DESEQ2,
                                    th=.05,bLog=TRUE)
  second <- DiffBind:::pv.getPlotData(object,contrast=1,method=DBA_DESEQ2,
                                     th=.05,bUsePval=FALSE,bLog=TRUE)
  obsolete <- function(result,name) {
    x <- as.matrix(result$binding[,-(1:3)])
    score(log2(x+1),name)
  }
  historical <- rbind(obsolete(first,"all consensus sites"),
                      obsolete(second,"contrast=1, FDR<0.05 sites"))
  write_precise(historical,file.path(out,"historical_scores.tsv"))
  print(historical)
}
cat("Saved both PCA populations, coordinates and scores in",out,"\n")
