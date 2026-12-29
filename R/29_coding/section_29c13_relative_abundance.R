# 29_coding/section_29c13_relative_abundance.R
# Does the number of coding genes with histone gain or loss depend on the normalization and interval rule?
# Unit    One protein-coding gene or RefSeq union per assay and model.
# Inputs  29c07 eligible genes, 29c12 gene-by-library counts and full autosomal depths.
# Outputs 29_coding/tables/ coding_<assay>_models, offsets, diagnostics and exclusions.
# From research/R in mariner_env run
# Rscript 29_coding/section_29c13_relative_abundance.R

suppressPackageStartupMessages(library(edgeR))
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_coding/tables"
genes <- fread(file.path(out,"coding_genes.tsv.gz"),na.strings="NA")
reference <- fread(file.path(out,"coding_references.tsv.gz"),na.strings="NA")
requested <- strsplit(Sys.getenv("BAP1_POLYCOMB_MARKS","me1,adult,early,normal,ac"),",",fixed=TRUE)[[1L]]
stopifnot(all(requested %in% c("me1","adult","early","normal","ac","ub")))
population <- list(coding=genes[eligible==TRUE,id],ref_clean=reference[eligible==TRUE,id],
                   ref_raw=reference[reported==TRUE,id],ref_width=reference[reported==TRUE,id])

# 29c13.1  Define the model populations before filtering low counts ----
# For balanced assays, positive means mutant above control. In the
# developmental comparator it means P94 above P12. Control and
# mutant replicates are matched by number in the pair sensitivity.
design_for <- function(meta,assay,rule) {
  first <- if (assay=="normal") "P12" else "ctrl"
  second <- if (assay=="normal") "P94" else "mut"
  n <- nrow(meta)%/%2L
  stopifnot(all(meta$condition==rep(c(first,second),each=n)),all(meta$rep==rep(seq_len(n),2L)))
  group <- as.integer(meta$condition==second)
  date <- factor(meta$collection)
  sex <- factor(meta$sex)
  pair <- factor(meta$rep)
  if (assay!="normal") {
    stopifnot(all(date[seq_len(n)]==date[n+seq_len(n)]),all(sex[seq_len(n)]==sex[n+seq_len(n)]))
  }
  if (assay=="normal" || rule=="group") X <- model.matrix(~group) else
    if (rule=="pair") X <- model.matrix(~pair+group) else
      if (assay %in% c("early","me1","ac")) X <- model.matrix(~date+sex+group) else
        X <- model.matrix(~date+group)
  rownames(X) <- meta$key
  stopifnot(qr(X)$rank==ncol(X),tail(colnames(X),1L)=="group")
  X
}

# 29c13.2  The primary model uses the full high-quality fragment depth ----
# Retain counts from all eligible rows for TMM. The minimum signal
# filter applies after that step. Include even the omitted low-count
# rows in the size of the multiple-testing family.
estimate <- function(model,counts,depth,X) {
  stopifnot(identical(colnames(counts),rownames(X)),!anyDuplicated(rownames(counts)),
            all(depth>0),all(counts>=0L),all(is.finite(counts)))
  keep <- rowSums(counts)>=15L
  d <- DGEList(counts[keep,,drop=FALSE],lib.size=depth)
  fit <- glmQLFit(d,design=X,robust=TRUE,legacy=FALSE)
  test <- glmQLFTest(fit,coef=ncol(X))
  z <- test$table
  stopifnot(identical(rownames(z),rownames(counts)[keep]),all(is.finite(z$logFC)),
            all(is.finite(z$PValue)),length(fit$dispersion)==1L)
  q <- p.adjust(z$PValue,method="BH",n=nrow(counts))
  point <- data.table(model=model,id=rownames(z),logFC=z$logFC,p=z$PValue,q=q)
  audit <- data.table(model=model,n=nrow(counts),fitted=sum(keep),positive=sum(z$logFC>0),
          negative=sum(z$logFC<0),gain=sum(q<.05 & z$logFC>0),loss=sum(q<.05 & z$logFC<0),
          median=median(z$logFC),dispersion=fit$dispersion,shrinkage=median(fit$df.prior),
          ql=median(fit$s2.post),df_min=min(test$df.total),df_median=median(test$df.total))
  list(point=point,audit=audit,design=X,excluded=rownames(counts)[!keep])
}

# 29c13.3  Alter only the specified parts of the primary fit ----
# The two adult methylation marks additionally use three RefSeq
# alternatives. H3K4me3 has an unpaired control and no such model.
for (assay in requested) {
  set.seed(901891L)
  folder <- if (assay=="ub") file.path(out,"extension") else out
  prefix <- file.path(folder,paste0("coding_",assay,"_"))
  meta <- fread(paste0(prefix,"libraries.tsv"),na.strings="NA")
  data <- fread(paste0(prefix,"counts.tsv.gz"),na.strings="NA")
  stopifnot(!anyDuplicated(data,by=c("scope","mode","id")))
  info <- data.table(scope=c(rep("coding",5),"ref_clean","ref_raw","ref_width"),
      mode=c("map30","map30","unique","mono","all",rep("map30",3)),
      scale=c("depth","TMM",rep("depth",6)),design="main")
  if (assay!="normal") info <- rbind(info,data.table(scope="coding",mode="map30",
                                                      scale="depth",design=c("pair","group")))
  if (!assay %in% c("adult","me1")) info <- info[scope=="coding"]
  info[,model:=paste(scope,mode,scale,design,sep="_")]
  print(meta[,.(key,condition,age,sex,collection,map30,unique)])
  fits <- offsets <- list()
  for (i in seq_len(nrow(info))) {
    rule <- info[i]
    x <- data[scope==rule$scope & mode==rule$mode]
    ids <- population[[rule$scope]]
    j <- match(ids,x$id)
    if (anyNA(j)) stop("No count for ",ids[which(is.na(j))[1L]])
    y <- as.matrix(x[j,meta$key,with=FALSE])
    rownames(y) <- ids
    depth <- meta[[rule$mode]]
    if (rule$scale=="TMM") depth <- depth*calcNormFactors(y,lib.size=depth,method="TMM")
    X <- design_for(meta,assay,rule$design)
    if (i==1L) {
      print(X)
      print(head(y,3L))
    }
    fit <- estimate(rule$model,y,depth,X)
    fits[[i]] <- fit
    offsets[[i]] <- cbind(data.table(sample=meta$key,depth=depth),rule[,.(mode,scale,scope,model)])
    cat(assay,rule$model,fit$audit$fitted,"fitted,",fit$audit$gain,"up,",fit$audit$loss,"down\n")
  }
  norm <- rbindlist(offsets)
  setnames(norm,"sample","key")
  write_precise(norm,paste0(prefix,"offsets.tsv"))
  write_precise(rbindlist(lapply(fits,"[[","point")),paste0(prefix,"models.tsv.gz"))
  write_precise(rbindlist(lapply(fits,"[[","audit")),paste0(prefix,"overview.tsv"))
  saveRDS(setNames(lapply(fits,function(x)x[c("design","excluded")]),info$model),paste0(prefix,"designs.rds"))
  cat("Saved fits and inputs for",assay,"in",folder,"\n")
}
print(sessionInfo())
