# From research/R in mariner_env   Rscript verification/rna/check_62b.R
source("verification/rna/mixture_tables.R")
old <- read62("atlas_counts.tsv",prior62)
groups <- read62("atlas_classes.tsv",prior62)
cells <- read62("nuclei.tsv")
aggregate <- read62("atlas.rds")
individual <- read62("by_nucleus.rds")
fields <- if (all(endsWith(cells$source,".npz"))) names(old) else setdiff(names(old),c("bytes","sha256"))
ids <- check62("nuclei.tsv",cells[fields],old[fields])
stopifnot(identical(names(individual),cells$acc))
report <- list()
for (category in twelve) {
  total <- matrix(0L,nrow(aggregate$depth),2L)
  for (half in 0:1) {
    group <- groups[groups$category==category & groups$half==half,]
    name <- file.path("atlas",paste(category,half,sep="_"))
    path <- direction_file(name)
    if (endsWith(path,".npz")) stopifnot(sha(path)==group$sha256)
    old <- read_direction(name,"counts")$counts
    both <- old[,1,]+old[,2,]
    selected <- cells[cells$category==category & cells$half==half,]
    stopifnot(nrow(selected)==group$n_cells,sum(selected$pairs)==group$same_nucleus)
    current <- matrix(0L,nrow(both),2L)
    for (key in selected$acc) {
      z <- individual[[key]]
      current[z[,1],] <- current[z[,1],]+z[,2:3]
    }
    report[[name]] <- data.frame(category=category,half=half,n=nrow(current),cells=nrow(selected),
      modified=sum(current[,1]!=both[,1]),depth=sum(current[,2]!=both[,2]))
    total <- total+both
  }
  stopifnot(all(total[,1]==aggregate$modified[,category]),all(total[,2]==aggregate$depth[,category]))
  cat(category,sum(total[,2]),"calls\n")
}
report <- do.call(rbind,report)
write.table(report,"verification/rna/62b_counts.tsv",row.names=FALSE,quote=FALSE,sep="\t")
stopifnot(sum(report$modified+report$depth)==0L)
write_checks(ids,"verification/rna/62b.tsv")
