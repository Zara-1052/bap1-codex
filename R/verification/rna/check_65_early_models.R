# From research/R after 65b and 65b2–5, plus replay_65_early_ub.R twice
# Rscript verification/rna/check_65_early_models.R in diffbind
suppressPackageStartupMessages({library(DESeq2);library(DiffBind)})
source("verification/rna/histone_checks.R")
source("64_atac/peak_intervals.R")
checks <- list()
replay <- "verification/rna/iterations/65_early_ub"
compare_reports <- function(x,y,label) {
  stopifnot(nrow(x)==nrow(y),identical(x$seqnames,y$seqnames),all(x$start==y$start),all(x$end==y$end))
  prob <- c("p.value","FDR")
  fields <- setdiff(names(x),prob)
  x$strand <- as.character(x$strand)
  y$strand <- as.character(y$strand)
  x$seqnames <- as.character(x$seqnames)
  y$seqnames <- as.character(y$seqnames)
  stopifnot(identical(x$FDR==0,y$FDR==0),identical(x$p.value==0,y$p.value==0))
  rbind(compare_sheet(x[fields],y[fields],label,atol=1e-9,rtol=1e-9,signed="Fold"),
        compare_sheet(x[prob],y[prob],label,atol=0,rtol=1e-8,hits=prob))
}
for (stage in c("full","summit")) {
  native <- file.path(early65,stage)
  direct <- file.path(early65,"direct",stage)
  file <- if (stage=="full") "rerun_full_results.txt.gz" else "rerun_401_results.txt.gz"
  lab <- read65(file,file.path(original65,"rerun"))
  a <- read65("report.tsv.gz",native)
  b <- read65("report.tsv.gz",direct)
  checks[[paste0(stage,".native")]] <- compare_reports(a,lab,paste(stage,"native vs historical"))
  checks[[paste0(stage,".direct")]] <- compare_reports(b,a,paste(stage,"raw R reconstruction vs DiffBind"))
  package <- readRDS(file.path(native,"fit.rds"))
  object <- package$object
  dds <- object$DESeq2$DEdata
  refit <- readRDS(file.path(direct,"fit.rds"))
  stopifnot(identical(dimnames(refit$raw),dimnames(counts(dds))),
        identical(dimnames(refit$design),dimnames(model.matrix(design(dds),as.data.frame(colData(dds))))),
        object$contrasts[[1]]$contrastType=="simple",object$DESeq2$fitType=="local",
        identical(object$contrasts[[1]]$contrast,c("Condition","mut","ctrl")))
  checks[[paste(stage,"raw")]] <- compare_sheet(as.data.frame(refit$raw),as.data.frame(counts(dds)),
                                 paste(stage,"input counts"),atol=0,rtol=0)
  checks[[paste(stage,"design")]] <- compare_sheet(as.data.frame(refit$design),
      as.data.frame(model.matrix(design(dds),as.data.frame(colData(dds)))),paste(stage,"design"),atol=0,rtol=0)
  checks[[paste(stage,"scale")]] <- compare_sheet(data.frame(size=refit$scale),
      data.frame(size=DESeq2::sizeFactors(dds)),paste(stage,"size factors"),atol=1e-12,rtol=1e-12)
  checks[[paste(stage,"disp")]] <- compare_sheet(data.frame(d=refit$dispersion),
      data.frame(d=DESeq2::dispersions(dds)),paste(stage,"local dispersion"),atol=1e-9,rtol=1e-9)
  wald <- as.data.frame(DESeq2::results(dds,contrast=c("Condition","mut","ctrl")))
  checks[[paste(stage,"wald")]] <- compare_sheet(refit$wald,wald,paste(stage,"unshrunk test"),
       signed="log2FoldChange",atol=1e-9,rtol=1e-9)
  checks[[paste(stage,"prob")]] <- compare_sheet(refit$wald[c("pvalue","padj")],
         wald[c("pvalue","padj")],paste(stage,"Wald probabilities"),atol=0,rtol=1e-8,hits=c("pvalue","padj"))
  # Use the package default plot transformation as reference. Its
  # contrast path orders mutant columns first and rounds the displayed
  # per-library matrix before computing the scores.
  plots <- read65("scores.tsv",file.path(native,"pca"))
  for (sample in unique(plots$set)) {
    input <- if (sample=="all") object else DiffBind:::pv.getPlotData(object,contrast=1L,
        method=DBA_DESEQ2,th=.05,bNormalized=TRUE,bUsePval=FALSE,bPCA=TRUE,bLog=FALSE)
    visible <- DiffBind:::pv.pcmask(input,bLog=TRUE)
    score <- visible$pc$x
    expected <- data.frame(PC1=score[,1L],PC2=score[,2L])
    z <- plots[plots$set==sample,]
    checks[[paste(stage,sample,"PCA")]] <- compare_sheet(z[c("PC1","PC2")],expected,
                          paste(stage,sample,"plot coordinates"),atol=1e-9,rtol=1e-9)
  }
}
folder <- file.path(early65,"sensitivity")
for (i in 1:4) {
  scale <- if (i<=2L) 1L else 2L
  x <- readRDS(file.path(folder,paste0("model_Reads_default_",scale,".rds")))
  y <- readRDS(file.path(replay,"mate_counting_test",paste0("fit_",i,".rds")))
  mode <- if (i%%2L==1L) "filtered" else "all"
  stopifnot(all(x$design==y$design),all(x$scale==y$factors),all(x$dispersion==y$dispersion,na.rm=TRUE),
            identical(is.na(x$dispersion),is.na(y$dispersion)))
  checks[[paste("mate",i)]] <- compare_sheet(x[[mode]],y$values,paste("historical half-count test",i),atol=0,rtol=0)
}
pca <- read65("historical_scores.tsv",file.path(early65,"full/pca"))
old <- read65("pca_scores.tsv",file.path(replay,"pca_all_vs_db"))
pca <- round65(round65(pca,c("PC1","PC2"),2L),c("PC1_pct","PC2_pct"),1L)
checks$abandoned <- compare_sheet(pca,old,"superseded double-log PCA",atol=0,rtol=0)
write_checks(do.call(rbind,checks),"verification/rna/65_early_models.tsv")
