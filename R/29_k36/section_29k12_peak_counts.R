# 29_k36/section_29k12_peak_counts.R
# Can the archived peak-count matrices measure the same H3K36 response as the plotted height?
# Unit    a clean K36 peak midpoint contributing once to each overlapping landmark window or gene body
# Inputs  29k01 score files, 29k04 original peak statistics, 29b1 summit and gene keys and 29c04 masks
# Outputs 29_k36/tables/count_positions.rds including all 36 sample counts, multiplicities and 10 contrast definitions
# From research/R in mariner_env run
# Rscript 29_k36/section_29k12_peak_counts.R

library(data.table)
setDTthreads(1L)
source("29_polycomb/anchor_regions.R")
source("29_polycomb/flank_tiles.R")
source("29_polycomb/landmark_signals.R")
source("shared/decimal_input.R")
out <- "29_k36/tables"
files <- fread(file.path(out,"count_files.tsv"))
paths <- fread(file.path(out,"legacy/old_paths.tsv"))
masks <- readRDS("29_coding/tables/masks.rds")

# 29k12.1  Recover the numerical handoff used for the validation ----
# The H3K36me3 binding matrix passed through a 15-digit R text export.
# The two H3K36me2 count files were already CSVs with one-based starts.
dba <- readRDS(files$path[1L])
binding <- dba$binding
scores <- data.frame(chrom=dba$chrmap[binding[,"CHR"]],start=binding[,"START"]-1L,
       end=binding[,"END"],binding[,4:15],check.names=FALSE)
me3_file <- file.path(out,"k36me3_legacy.tsv.gz")
connection <- gzfile(me3_file,"wt")
write.table(scores,connection,sep="\t",row.names=FALSE,quote=FALSE)
close(connection)
locations <- c(k36me2=files$path[2L],k36me2full=files$path[3L],k36me3=me3_file,object=files$path[1L])
sources <- data.table(tag=names(locations),path=locations,bytes=file.size(locations),sha256=fingerprint(locations))
write_precise(sources,file.path(out,"k36count_inputs.tsv"))
load_dba <- function(mark) {
  if (mark=="k36me3") return(as.data.table(tsv_decimal(me3_file)))
  pandas <- reticulate::import("pandas",convert=FALSE)
  table <- pandas$read_csv(unname(locations[mark]),index_col=0L)
  values <- as.data.table(reticulate::py_to_r(table))
  setnames(values,"seqnames","chrom")
  values[,start:=start-1L]
  stopifnot(all(values$end-values$start==values$width))
  values
}

# 29k12.2  Establish the intended control and mutant pairing ----
# The plotting proxy and the archived peak-count ratios differ. Check
# only the direction in significant peaks before using the counts.
legacy_check <- function(d,mark,labels) {
  name <- if (mark=="k36me2") "me2" else "me3"
  original <- as.data.table(tsv_decimal(paths[key==name,path],c("seqnames","start","end","Fold","FDR")))
  setnames(original,"seqnames","chrom")
  original[,start:=start-1L]
  stopifnot(!anyDuplicated(original,by=coordinates),!anyDuplicated(d,by=coordinates))
  index <- d[original,on=coordinates,which=TRUE]
  keep <- !is.na(index)
  counts <- as.matrix(d[index[keep],labels,with=FALSE])
  log_ratio <- log2((rowMeans(counts[,seq(2,12,2)])+.1)/(rowMeans(counts[,seq(1,11,2)])+.1))
  f <- original$Fold[keep]
  data.table(mark,n=nrow(d),matched=sum(keep),reference=nrow(original),
         rho=cor(log_ratio,f,method="spearman"),sign_errors=sum(original$FDR[keep]<.05 & f*log_ratio<0))
}

# 29k12.3  Count every midpoint within each half-open query ----
# For peaks use 4,001 bp centered windows. For genes use the entire
# span. The same source peak can fall in several query intervals.
make_queries <- function(assay) {
  x <- readRDS(file.path("29_polycomb/tables/landmarks",paste0(assay,"_anchor.rds")))
  if (assay!="genes") x[,c("start","end"):=list(center-2000L,center+2001L)]
  x[,.(landmark,chrom,start,end)]
}
queries <- rbindlist(lapply(c("ub","ac","genes"),make_queries))
stopifnot(!anyDuplicated(queries$landmark))
midpoint_totals <- function(d,labels) {
  eligible <- d[chrom %in% autos]
  eligible <- eligible[overlap_flags(eligible,masks)$clean]
  eligible[,mid:=(start+end-1L)%/%2L]
  sums <- matrix(0,nrow(queries),length(labels),dimnames=list(NULL,labels))
  coverage <- integer(nrow(queries))
  for (chr in autos) {
    i <- which(queries$chrom==chr)
    peaks <- eligible[chrom==chr][order(mid)]
    matrix <- as.matrix(peaks[,labels,with=FALSE])
    prefix <- tile_prefix(matrix)
    index <- site_bounds(peaks$mid,queries$start[i],queries$end[i])
    coverage[i] <- index$n
    sums[i,] <- prefix[index$right+1L,,drop=FALSE]-prefix[index$left+1L,,drop=FALSE]
    j <- i[length(i)%/%2L+1L]
    chosen <- peaks$mid>=queries$start[j] & peaks$mid<queries$end[j]
    direct <- colSums(matrix[chosen,,drop=FALSE])
    stopifnot(sum(chosen)==coverage[j],all(abs(direct-sums[j,])<=1e-5+1e-6*abs(direct)))
  }
  stopifnot(min(sums)> -1e-6)
  list(n=coverage,values=pmax(sums,0))
}

# 29k12.4  A window without a peak has no observed contrast ----
# The first ratio adds 0.5 after averaging sample counts. The second
# adds 1 before taking each individual log2. Compare exclusion of
# the disputed H3K36me2 pair with retaining all six measured pairs.
aggregate_scores <- function(d,mark,labels) {
  counts <- midpoint_totals(d,labels)
  result <- data.table(n=counts$n)
  versions <- list(nos8=c(1,2,3,5,6),six=1:6)
  if (mark=="k36me3") versions <- versions["six"]
  np <- reticulate::import("numpy",convert=FALSE)
  for (method in names(versions)) {
    j <- versions[[method]]
    control <- counts$values[,2L*j-1L]
    mutant <- counts$values[,2L*j]
    ratio <- (ordered_mean(mutant)+.5)/(ordered_mean(control)+.5)
    effect <- array_from_file(np$log2(np$array(ratio)))
    average <- ordered_mean(signal_log(mutant)-signal_log(control))
    result[,(paste0(method,c("_ratio","_log"))):=list(fifelse(n>0,effect,NA_real_),fifelse(n>0,average,NA_real_))]
  }
  x <- cbind(result,as.data.table(counts$values))
  setnames(x,paste0(mark,"_",names(x)))
  x
}
measurements <- list()
checks <- list()
for (tag in c("k36me2","k36me2full","k36me3")) {
  d <- load_dba(tag)
  offset <- if (tag=="k36me3") 13L else 0L
  labels <- paste0("S",offset+1:12,rep(c("ctrl","mut"),6L),rep(1:6,each=2L))
  stopifnot(identical(tail(names(d),12L),labels),all(is.finite(as.matrix(d[,..labels]))),min(d[,..labels])>=0)
  if (tag!="k36me2full") checks[[tag]] <- legacy_check(d,tag,labels)
  measurements[[tag]] <- aggregate_scores(d,tag,labels)
  cat(tag,sum(measurements[[tag]][[1L]]>0),"queries with at least one peak\n")
}
panel <- do.call(cbind,c(list(queries),unname(measurements)))
print(rbindlist(checks))
print(head(panel[,.(landmark,k36me2_n,k36me3_n,k36me2_nos8_ratio,k36me3_six_ratio)]))
saveRDS(panel,file.path(out,"count_positions.rds"))
write_precise(rbindlist(checks),file.path(out,"legacy_count_agreement.tsv"))
cat("Saved",nrow(panel),"count-based assay rows in",out,"\n")
