# 29_me1_design/section_29md10_projection.R
# How much of the PCA agreement survives other fragment definitions and interval selections?
# Unit    one principal component from one autosomal RefSeq panel
# Inputs  29md01 sample order, 29md05 source points, 29md09 numerical scores and 29c12 me1 counts
# Outputs 29_me1_design/tables/ me1_projection_R.tsv and the ordered score matrices
# From research/R in mariner_env run
# Rscript 29_me1_design/section_29md10_projection.R

library(data.table)
setDTthreads(1L)
source("29_me1_design/collection_models.R")
out <- me1_root
panel <- me1_input("ref_raw")
meta <- panel$meta
d <- panel$d
counts <- fread("29_coding/tables/coding_me1_counts.tsv.gz")[scope=="ref_raw"]
points <- fread(file.path(out,"figure_pca_points.tsv"))[archive=="v2"]
archive <- as.matrix(points[c(5:8,1:4),.(x,y)])
prior <- fread(file.path(out,"me1_pca_samples.tsv"),dec=".")
stopifnot(nrow(points)==8L,all(startsWith(points$color[1:4],"rgb(18.")))

# 29md10.1  Test the archived <= 0.05 convention independently ----
# The earlier selection used a strict < 0.05. Retain ties
# here if present and report the exact number affected.
cat("Exactly on the FDR boundary",sum(d$FDR==.05),"\n")
sets <- list(all=rep(TRUE,nrow(d)),significant=d$FDR<=.05,other=d$FDR>.05)
results <- samples <- list()
for (mark in c("map30","unique","all")) {
  selected <- counts[mode==mark][match(d$id,id)]
  y <- as.matrix(selected[,meta$key,with=FALSE])
  stopifnot(nrow(y)==19633L,identical(selected$id,d$id))
  for (set in names(sets)) for (scale in c("none","depth")) {
    use <- sets[[set]]
    subset <- y[use,]
    if (scale=="depth") {
      relative <- meta[[mark]]/exp(mean(log(meta[[mark]])))
      subset <- sweep(subset,2L,relative,"/")
    }
    subset[subset<=1] <- 1
    pca <- prcomp(t(log2(subset)))
    fraction <- pca$sdev^2/sum(pca$sdev^2)

    # 29md10.2  Resolve arbitrary signs before comparing PCA axes ----
    for (j in 1:2) {
      x <- pca$x[,j]
      if (mark=="map30" && scale=="depth" && set!="other") {
        label <- if (set=="all") "all" else "archive"
        earlier <- prior[scope=="ref_raw" & normalization=="depth" & selection==label & transform=="log2"]
        known <- earlier[[paste0("pc",j)]]
        stopifnot(identical(earlier$key,meta$key),max(abs(known-x*sign(cor(known,x))))<1e-7)
      }
      tag <- data.table(mark,normalization=scale,scope=set,n=sum(use),pc=j)
      results[[length(results)+1L]] <- cbind(tag,fraction=fraction[j],genotype_abs=abs(cor(x,meta$group)),
                                     collection_abs=abs(cor(x,meta$date)),archived_abs=abs(cor(x,archive[,j])))
      samples[[length(samples)+1L]] <- cbind(tag,meta[,.(key)],score=x)
    }
  }
}
summary <- rbindlist(results)
print(summary[normalization=="depth" & scope!="other"])
write_precise(summary,file.path(out,"me1_projection_R.tsv"))
write_precise(rbindlist(samples),file.path(out,"projection_scores.tsv"))
cat("Saved",nrow(summary),"principal component checks in",out,"\n")
