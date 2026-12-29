# 62_mixture_critique/section_62g_individual_nuclei.R
# Does any mature nucleus show a contrast as negative as mutant DNA on its own covered sites?
# Unit    A single nucleus and laboratory measurements at that nucleus's available dyads.
# Inputs  62a windows and lab calls, 62b per-nucleus dyad counts and metadata.
# Outputs 62_mixture_critique/tables/nucleus_* and coverage_groups.rds.
# From research/R in mariner_env run   Rscript 62_mixture_critique/section_62g_individual_nuclei.R

source("62_mixture_critique/dna_inputs.R")
source("62_mixture_critique/chromosome_resampling.R")
windows <- readRDS(file.path(out,"windows.rds"))
libraries <- read.delim(file.path(out,"libraries.tsv"))
dyads <- readRDS(file.path(out,"dyads.rds"))
atlas <- readRDS(file.path(out,"atlas.rds"))
cells <- read.delim(file.path(out,"nuclei.tsv"))
individual <- readRDS(file.path(out,"by_nucleus.rds"))

# 1. Restrict to nominated disjoint arms and the union of normal-gain
# screens. Keep indices linking each cell's CG measurements to the same
# laboratory DNA percentages. The two sexes get equal weight.
eligible <- windows$arm %in% c("A","B") & rowSums(windows[paste0("gain",screens)])>0
q <- windows[eligible,]
take <- which(eligible[dyads$index])
lookup <- integer(length(dyads$index))
lookup[take] <- seq_along(take)
index <- match(dyads$index[take],which(eligible))
values <- measured_percent(dyads$modified[take,],dyads$depth[take,])
lab <- setNames(lapply(screens,function(code) {
  c <- screen_pools(libraries,code,"adult","control")
  m <- screen_pools(libraries,code,"adult","mutant")
  cbind(control=rowMeans(values[,c]),mutant=rowMeans(values[,m]))
}),screens)
cat(nrow(q),"windows with",length(take),"candidate dyads\n")

# 2. Every included nucleus receives its own support. For a given
# comparison both DNA pools are restricted to exactly those observations.
np <- reticulate::import("numpy",convert=FALSE)
nuclear_means <- function(cell,i,modified,depth) {
  labels <- unique(index[i])
  label <- match(index[i],labels)
  n <- tabulate(label)
  rate <- measured_percent(modified,depth)
  rows <- list()
  for (code in screens) {
    means <- rowsum(cbind(ref=rate,lab[[code]][i,]),label,reorder=FALSE)/n
    for (group in c("A","B")) {
      selected <- q$arm[labels]==group & q[[paste0("gain",code)]][labels]
      for (part in c("all","odd","even")) {
        use <- if (part=="all") selected else selected & q$chrom[labels]%%2L==as.integer(part=="odd")
        stopifnot(any(use))
        # Preserve binary64 row order before rounding for the second pass.
        x <- means[use,,drop=FALSE]
        value <- array_from_file(np$mean(np$ascontiguousarray(x),axis=0L))
        stopifnot(max(abs(value-colMeans(x)))<1e-10)
        rows[[length(rows)+1L]] <- data.frame(cell=cell$cell,category=cell$category,screen=code,
           arm=group,half=part,windows=sum(use),dyads=sum(n[use]),t(setNames(value,colnames(x))),row.names=NULL)
      }
    }
  }
  do.call(rbind,rows)
}

# 3. Rebuild the class profiles by source preparation and granule cluster
# so subsequent omissions can change which dyads have valid support.
samples <- sort(unique(cells$sample),method="radix")
cluster <- vapply(strsplit(cells$cluster,"_",fixed=TRUE),"[[","",3L)
granule <- sort(unique(cluster[cells$category=="Granule"]),method="radix")
stopifnot(length(granule)==3L)
blank <- array(0L,c(length(index),length(twelve),2L),dimnames=list(NULL,twelve,c("modified","depth")))
by_sample <- setNames(lapply(samples,function(x) blank),samples)
by_cluster <- array(0L,c(length(index),length(granule),2L),dimnames=list(NULL,granule,c("modified","depth")))
records <- list()
for (k in seq_len(nrow(cells))) {
  cell <- cells[k,]
  counts <- individual[[cell$acc]]
  use <- lookup[counts[,"index"]]>0
  i <- lookup[counts[use,"index"]]
  selected <- counts[use,c("modified","depth")]
  stopifnot(all(diff(i)>0))
  by_sample[[cell$sample]][i,cell$category,] <- by_sample[[cell$sample]][i,cell$category,]+selected
  if (cell$category=="Granule") by_cluster[i,cluster[k],] <- by_cluster[i,cluster[k],]+selected
  records[[cell$acc]] <- nuclear_means(cell,i,selected[,1],selected[,2])
  if (k%%50L==0L) cat(k,"nuclei measured\n")
}
total <- Reduce("+",by_sample)
stopifnot(all(total[,,1]==atlas$modified[take,]),all(total[,,2]==atlas$depth[take,]),
          all(rowSums(by_cluster[,,1])==total[,"Granule",1]),
          all(rowSums(by_cluster[,,2])==total[,"Granule",2]))
saveRDS(list(q=q,index=index,lab=lab,samples=by_sample,clusters=by_cluster),
        file.path(out,"coverage_groups.rds"))
records <- do.call(rbind,records)
write_precise(records,file.path(out,"nucleus_measurements.tsv.gz"))
write_precise(records,file.path(out,"nucleus_measurements_model.tsv.gz"),digits=12L)

# 4. Average repeated assignments within each nucleus before comparing
# its A − B score with control or mutant DNA. Missing genomic positions
# can differ between nuclei, even within the same cell type.
measurements <- model_table("nucleus_measurements_model.tsv.gz")
keys <- c("cell","category","half")
grouped <- aggregate(cbind(ref,control,mutant)~cell+category+half+arm,measurements,mean)
a <- subset(grouped,arm=="A")
b <- subset(grouped,arm=="B")
smallest <- aggregate(cbind(windows,dyads)~cell+category+half,measurements,min)
stopifnot(all(a[keys]==b[keys]),all(a[keys]==smallest[keys]))
scores <- data.frame(a[keys],ref=a$ref-b$ref,control=a$control-b$control,mutant=a$mutant-b$mutant)
scores$relative_ctrl <- scores$ref-scores$control
scores$relative_mut <- scores$ref-scores$mutant
scores$windows_min <- smallest$windows
scores$dyads_min <- smallest$dyads
scores <- scores[do.call(order,c(scores[keys],method="radix")),]
summary <- list()
for (part in c("all","odd","even")) for (name in sort(twelve,method="radix")) {
  d <- scores[scores$half==part & scores$category==name,]
  summary[[length(summary)+1L]] <- data.frame(category=name,half=part,n=nrow(d),
    min_windows=min(d$windows_min),median_windows=median(d$windows_min),mean_ctrl_residual=mean(d$relative_ctrl),
    sd_ctrl_residual=sd(d$relative_ctrl),min_ctrl_residual=min(d$relative_ctrl),max_ctrl_residual=max(d$relative_ctrl),
    mean_mut_residual=mean(d$relative_mut),n_as_negative_as_mutant=sum(d$relative_mut<=0))
}
summary <- do.call(rbind,summary)
print(subset(summary,half=="all",select=c(category,n,min_windows,mean_mut_residual,n_as_negative_as_mutant)))

# 5. If one hidden state explains the spread, ranking nuclei on one
# chromosome half might predict their score on the other half.
cross <- list()
for (train in c("odd","even")) for (name in c("Granule","all")) {
  test <- if (train=="odd") "even" else "odd"
  first <- subset(scores,half==train)
  second <- subset(scores,half==test)
  stopifnot(identical(first$cell,second$cell))
  use <- first$windows_min>=50L & second$windows_min>=50L & (name=="all" | first$category==name)
  d <- data.frame(first[use,c("category","cell")],x=first$relative_ctrl[use],y=second$relative_ctrl[use])
  d <- d[order(d$category,d$cell,method="radix"),]
  d$x <- d$x-ave(d$x,d$category,FUN=mean)
  d$y <- d$y-ave(d$y,d$category,FUN=mean)
  n <- ceiling(nrow(d)/10)
  low <- head(order(d$x,method="radix"),n)
  high <- head(order(-d$x,method="radix"),n)
  cross[[length(cross)+1L]] <- data.frame(category=name,train=train,evaluation=test,n=nrow(d),group_n=n,
    correlation=cor(d$x,d$y),train_low=mean(d$x[low]),train_high=mean(d$x[high]),
    evaluation_low=mean(d$y[low]),evaluation_high=mean(d$y[high]))
}
write_precise(scores,file.path(out,"nucleus_scores.tsv"))
write_precise(summary,file.path(out,"nucleus_summary.tsv"))
write_precise(do.call(rbind,cross),file.path(out,"nucleus_crosscheck.tsv"))
cat("Saved nucleus-specific support and chromosome comparisons to",out,"\n")
