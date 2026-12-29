# 65_histones/01_runs/section_65g_pca.R
# Is apparent genotype separation also present before selecting differential regions?
# Unit    One P12 library represented by a normalized-count vector from one mark.
# Inputs  65f2 per-library normalized measurements and 65c headed full reports.
# Outputs 65_histones/01_runs/partitions/{pca_p12_marks,pca_scores,pca_steps}.tsv,
#         pca_population.tsv.gz and transformation-specific inputs.
# From research/R run   Rscript 65_histones/01_runs/section_65g_pca.R

source("shared/precision.R")
folder <- "65_histones/01_runs/partitions"
tables <- "65_histones/01_runs/tables"
matrices <- readRDS(file.path(folder,"normalized.rds"))
reports <- readRDS(file.path(tables,"reports.rds"))
paths <- read.delim(file.path(tables,"run_paths.tsv"))
identity <- read.delim(file.path(folder,"orientation.tsv"))
releases <- c(H2AK119ub="p12_ub_250823",H3K27ac="p12_ac_261031_fullpeak",H3K27me3="p12_me3_261031_fullpeak")
data.table::setDTthreads(1L)

# 1. Preserve the complete measurement matrix before intersecting
# with the report. For H2AK119ub one measured peak has insufficient
# raw counts for the Wald test. It still belongs to the all-site PCA.
ids <- grep("^(ctrl|mut)",names(matrices[[1]]),value=TRUE)
membership <- list()
for (mark in names(releases)) {
  x <- matrices[[mark]]
  d <- reports[[releases[[mark]]]]$data
  j <- match(x$coordinate,d$coordinate)
  membership[[mark]] <- data.frame(mark,coordinate=x$coordinate,
       row=seq_len(nrow(x))-1L,report=d$row[j],FDR=d$FDR[j],
       measured=TRUE,selected=!is.na(j) & d$FDR[j]<.05)
  cat(mark,"measured",length(j),"with a reported q",sum(!is.na(j)),
      "significant",sum(membership[[mark]]$selected),"\n")
}
write_precise(do.call(rbind,membership),file.path(folder,"pca_population.tsv.gz"))

# 2. The audit and independent review add one to every value
# before log2. The installed plotting method instead floors
# values at one. Compare both on the same normalized inputs.
# Center each peak across animals. No unit-variance scaling.
transform_matrix <- function(raw,method) {
  if (method=="audit") return(log2(raw+1))
  log2(pmax(raw,1))
}
separation <- function(x,label) {
  a <- x[label]
  b <- x[!label]
  common <- ((length(a)-1)*var(a)+(length(b)-1)*var(b))/(length(a)+length(b)-2)
  abs(mean(a)-mean(b))/sqrt(common)
}
genotype <- startsWith(ids,"mut")
year <- as.integer(sub("^[a-z]+","",ids))>2L
scores <- comparisons <- series <- list()
for (mark in names(releases)) {
  d <- matrices[[mark]]
  stopifnot(identical(grep("^(ctrl|mut)",names(d),value=TRUE),ids))
  batch <- identity[identity$mark==mark,]
  stopifnot(identical(batch$column,ids),all((substr(batch$date,1L,4L)=="2024")==year))
  M <- as.matrix(d[ids])
  test <- membership[[mark]]
  choices <- list(all=test$measured,called=test$selected)
  for (name in names(choices)) for (method in c("audit","floor_one")) {
    use <- choices[[name]]
    if (method=="floor_one") use <- use & rowSums(M>0)>0
    x <- transform_matrix(M[use,],method)
    fit <- stats::prcomp(t(x),center=TRUE,scale.=FALSE,rank.=2)
    share <- 100*fit$sdev^2/sum(fit$sdev^2)
    key <- paste(mark,name,method)
    scores[[key]] <- data.frame(mark,set=name,method,sample=ids,genotype=ifelse(genotype,"mut","ctrl"),
       collection=ifelse(year,"2024","2023"),PC1=fit$x[,1],PC2=fit$x[,2],
       PC1_pct=share[1],PC2_pct=share[2],regions=nrow(x))
    sep <- function(label) apply(fit$x,2L,separation,label=label)
    g <- sep(genotype)
    b <- sep(year)
    comparisons[[key]] <- data.frame(mark,stage=name,method,n_regions=nrow(x),
       PC=1:2,var_pct=share[1:2],sep_genotype=as.numeric(g),sep_collection=as.numeric(b))
    if (method=="audit") {
      label <- if (name=="all") "all consensus regions" else "FDR<0.05 regions only"
      as_text <- function(v) paste(sprintf("%s:%.1f",ids,v),collapse=";")
      series[[key]] <- data.frame(mark,run=paths$name[match(releases[[mark]],paths$label)],
          sites=label,n_regions=nrow(x),PC1_pct=share[1],PC2_pct=share[2],
          PC1_genotype_sep=g[1],PC1_collection_sep=b[1],
          PC2_genotype_sep=g[2],PC2_collection_sep=b[2],
          PC1_scores=as_text(fit$x[,1]),PC2_scores=as_text(fit$x[,2]))
    }
  }
}
statistics <- do.call(rbind,comparisons)
print(statistics)
write_precise(statistics,file.path(folder,"pca_steps.tsv"))
write_precise(do.call(rbind,series),file.path(folder,"pca_p12_marks.tsv"))
write_precise(do.call(rbind,scores),file.path(folder,"pca_scores.tsv"))
cat("Saved genotype and collection separation for both transformations in",folder,"\n")
