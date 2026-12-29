# Rscript verification/chromatin/recount_25.R from research/R
# Independently assign every midpoint to the last nonoverlapping control
# H3K27ac interval starting before it. Earlier 22d counted by searching
# the midpoint list twice per peak. Recompute PC1 and distance using a
# single sequence of alternating interval starts and ends as in the review.
library(data.table)
setDTthreads(1L)
source("shared/formats.R")
source("22_ubiquitin/bin_annotations.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
labels <- "22_ubiquitin/tables/labels"
out <- "verification/chromatin/recomputed"
dir.create(out,showWarnings=FALSE)
peak_path <- "/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi/K27ac_ctrl.bed"
ac <- read_bed(peak_path)
ac[,id:=paste0(chrom,":",start,"-",end)]
ac[,i:=.I]
territories <- fread("25_assays/tables/hox_clusters.tsv")
meta <- fread("25_assays/tables/library_key.tsv",colClasses=list(character="date"))
meta <- meta[mark %in% c("ac","ub","ring1b") | (mark=="me3" & stage=="P12")]
meta[,path:=ifelse(input=="lab_bam",file.path(work,"retained/opus/fragments",paste0(name,".parquet")),
                   file.path(work,"retained/fragments",paste0(srr,".parquet")))]
setorder(meta,name)
stopifnot(nrow(meta)==54L)
select <- Sys.getenv("BAP1_CHROMATIN_SAMPLES")
if (nzchar(select)) meta <- meta[library %in% strsplit(select,",",fixed=TRUE)[[1L]]]
stopifnot(nrow(meta)>0L)

# Reverse edge lookup. Check every label, quintile and distance against
# the first R implementation before using the independently rebuilt cells.
pc <- as.data.table(read_parquet(file.path(work,"retained/contacts/pc1_bins.parquet"),
                                c("chrom","start","end","adult_ctrl")))[chrom %in% mouse_autosomes]
pc[,q:=cut(adult_ctrl,quantile(adult_ctrl,seq(0,1,.2)),include.lowest=TRUE,labels=FALSE)-1L]
maps <- peaks <- list()
for (chr in mouse_autosomes) {
  lab <- readRDS(file.path(labels,paste0(chr,".rds")))$lab
  b <- seq_along(lab)-1L
  p <- pc[chrom==chr][order(start)]
  j <- findInterval(b,p$start%/%50L)
  q <- ifelse(j>0L & b<p$end[pmax(j,1L)]%/%50L,p$q[pmax(j,1L)],5L)
  a <- ac[chrom==chr][order(start)]
  stopifnot(all(head(a$end,-1L)<=tail(a$start,-1L)))
  peaks[[chr]] <- a
  merged <- IRanges::reduce(IRanges::IRanges(a$start+1L,a$end))
  boundary <- as.numeric(rbind(IRanges::start(merged)-1L,IRanges::end(merged)))
  center <- b*50+25
  edge <- findInterval(center,boundary)
  delta <- pmin(center-c(-Inf,boundary)[edge+1L],c(boundary,Inf)[edge+1L]-center)
  delta[edge%%2L==1L] <- 0
  distance <- findInterval(delta,c(1,5000,20000,100000,500000))
  original <- readRDS(file.path(labels,paste0(chr,"_pc.rds")))
  stopifnot(all(distance==original$dist),all(q==ifelse(original$adult<0L,5L,original$adult)))
  maps[[chr]] <- (lab*6L+q)*6L+distance
}
# The absent PC1 category is coded 5 here, unlike -1 in chapter 22.
for (i in seq_len(nrow(meta))) {
  sample <- meta[i]
  d <- as.data.table(read_parquet(sample$path,c("ch","left","span","mapq")))
  d <- d[mapq>=30L,.(ch,left,span)]
  setorder(d,ch,left,span)
  keep <- c(TRUE,diff(d$ch)!=0L | diff(d$left)!=0L | diff(d$span)!=0L)
  midpoint <- d[keep,.(ch,mid=left+span%/%2L)]
  rm(d)
  cells <- integer(8L*6L*6L)
  query <- integer(nrow(ac))
  hox <- 0
  by_chr <- split(midpoint$mid,midpoint$ch)
  for (k in 1:19) {
    chr <- mouse_autosomes[k]
    pos <- by_chr[[as.character(k)]]
    a <- peaks[[chr]]
    j <- findInterval(pos,a$start)
    overlap <- j>0L & pos<a$end[pmax(j,1L)]
    query[a$i] <- tabulate(j[overlap],nrow(a))
    code <- maps[[chr]][pos%/%50L+1L]
    cells <- cells+tabulate(code+1L,length(cells))
    hx <- territories[chrom==chr]
    if(nrow(hx)) hox <- hox+sum(code<252L & pos>=hx$start10 & pos<hx$end10)
  }
  stopifnot(sum(cells)==nrow(midpoint))
  data <- list(name=sample$name,cells=cells,n_hox=hox,counts=setNames(query,ac$id),
               readable=sum(cells[seq_len(252L)]),quiet=sum(cells[seq_len(72L)]))
  saveRDS(data,file.path(out,paste0(sample$library,".rds")))
  cat(format(Sys.time()),sample$library,data$readable,sum(query),"\n")
  rm(midpoint,by_chr)
  gc()
}
