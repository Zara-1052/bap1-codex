# Rscript verification/rna/check_65_overlap_results.R from research/R.
source("verification/rna/overlap_checks.R")
panels <- c("series","geometry","query","target")
keys <- list(effects=c(panels,"population","direction","response"),
  paired_difference=c(panels,"population","direction"),continuous=c(panels,"direction"),
  direct=c("series","query","target","population","measure","direction"),
  reciprocal=c("query","target","direction","response"),
  context=c(panels,"context","direction"),paired_context=c("target","group","direction"),
  support=c("target","direction"),ATAC_rates=c(panels,"population","measure","direction"))
for (name in names(keys)) {
  file <- paste0(name,".tsv")
  ref <- read_o(file,fixed)
  current <- read_o(file)
  check(current[names(ref)],ref,name,key=keys[[name]],
        signed=c("median","log2OR","difference_pp","matched_difference_pp","estimate","low","high","lo","hi"))
}
d <- read_o("development_pairs.tsv.gz")
check(d,read_o("development_pairs.tsv.gz",fixed),"developmental correspondence",key=c("target","row"))
count <- read_o("context.tsv")
stopifnot(sum(count$status=="counts_only")==4,all(is.na(count$log2OR[count$status=="counts_only"])))
# Verify every original stored partial and all source-captured values
# before each assertion, even if the archive stopped before export.
sparse <- file.path(reference,"sparse")
history <- file.path(dirname(overlap),"history")
for (key in c("first","broad","before")) {
  for (name in c("effects","continuous","paired_difference","context")) {
    path <- paste0(key,"_",name,".tsv.gz")
    if (!file.exists(file.path(sparse,path))) next
    ref <- read_o(path,sparse)
    if (name=="context") {
      d <- read_o(if (key=="first") "first_context.tsv" else "earlier_context.tsv",history)
    } else if (name=="effects" && key=="broad") d <- read_o("broad_effects.tsv",history)
    else d <- read_o(paste0(name,".tsv"))
    check(d[names(ref)],ref,paste(key,name),key=keys[[name]])
  }
}
for (version in c("first_attempt","sparse_test")) {
  root <- file.path(review,version,"comparisons")
  for (name in list.files(root,pattern="[.]tsv$")) {
    y <- read_o(name,root)
    k <- if (name=="labels.tsv") c("series","assay","direction") else keys[[sub("[.]tsv$","",name)]]
    check(read_o(name)[names(y)],y,paste(version,name),key=k)
  }
}
# A second interval engine recomputes all overlapping pairs in all
# 24 membership cases. Match both best directions before classifying.
bedtools <- "/data2/codex/work/environments/mariner_env/bin/bedtools"
links <- readRDS(file.path(overlap,"links.rds"))
for (key in names(links$edges)) {
  x <- links$tables[[key]]
  y <- links$tables[[paste(x$series[1],x$geometry[1],x$target[1],x$query[1],sep="_")]]
  paths <- file.path(tempdir(),paste0(key,c("_x.bed","_y.bed","_hits.tsv")))
  fields <- c("chrom","start","end","row","label")
  data.table::fwrite(x[fields],paths[1],sep="\t",col.names=FALSE)
  data.table::fwrite(y[fields],paths[2],sep="\t",col.names=FALSE)
  ok <- system2(bedtools,c("intersect","-a",paths[1],"-b",paths[2],"-wo"),stdout=paths[3])
  stopifnot(ok==0)
  d <- data.table::fread(paths[3],sep="\t",header=FALSE,data.table=FALSE,
         col.names=c(paste0("x",fields),paste0("y",fields),"bp"))
  left <- order(-d$bp,d$ystart,d$yend,d$yrow)
  right <- order(-d$bp,d$xstart,d$xend,d$xrow)
  q <- left[!duplicated(d$xrow[left])]
  t <- right[!duplicated(d$yrow[right])]
  expected <- data.frame(query_row=d$xrow,target_row=d$yrow,bp=d$bp,
      query_best=seq_len(nrow(d)) %in% q,target_best=seq_len(nrow(d)) %in% t,
      paired=seq_len(nrow(d)) %in% intersect(q,t))
  check(links$edges[[key]][names(expected)],expected,paste(key,"bedtools rows"),key=c("query_row","target_row"))
  stopifnot(nrow(d)==sum(x$up+x$dn+x$other),nrow(d)==sum(y$up+y$dn+y$other))
}
# Original verify.py recount of 216 primary cells, including all
# three denominators and the nonselected reference at each query.
v <- read_o("membership.tsv.gz")
effects <- read_o("effects.tsv")
pick <- with(effects,(series=="adult" & geometry=="cap") | (series=="development" & geometry=="full"))
primary <- effects[pick,]
stopifnot(nrow(primary)==216L,!anyDuplicated(v[c("series","query","target","row")]))
pieces <- split(v,paste(v$series,v$query,v$target))
reconstructed <- lapply(seq_len(nrow(primary)),function(i) {
  r <- primary[i,]
  w <- pieces[[paste(r$series,r$query,r$target)]]
  if (r$population=="target") w <- w[w$measured,]
  if (r$population=="reciprocal") w <- w[w$paired,]
  a <- w$label==r$direction
  b <- if (r$population=="reciprocal") w$partner_label==r$response else w[[r$response]]>0
  h <- sum(a & b)
  k <- sum(a)
  j <- sum(!a & b)
  l <- sum(!a)
  data.frame(hits=h,n=k,ref_hits=j,ref_n=l,log2OR=log2((h+.5)*(l-j+.5)/((k-h+.5)*(j+.5))))
})
recount <- do.call(rbind,reconstructed)
check(primary[names(recount)],recount,"recount from transferred membership")
save_checks("overlap_results")
