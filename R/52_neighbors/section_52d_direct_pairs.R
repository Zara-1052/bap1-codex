# 52_neighbors/section_52d_direct_pairs.R
# Do the original tracks and counts give the same eligible neighbors?
# Unit: one sampled summit and adult test batch.
# Inputs: 52b primary results for sampling, original 16 5mCG BigWigs,
# eight Tabix count tables and mm10 FASTA. Outputs: 52_neighbors/direct/
# draws.tsv, sites.tsv.gz, accepted.tsv and neighbors.tsv.
# Working directory: research/R
# Rscript 52_neighbors/section_52d_direct_pairs.R

suppressPackageStartupMessages(library(dplyr))
source("shared/formats.R")
source("shared/precision.R")
root <- "52_neighbors"
out <- file.path(root,"direct")
dir.create(out,showWarnings=FALSE)
repos <- Sys.getenv("BAP1_REPOS","/data2/codex/repos")
reference <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"reference_data/mm10.fa")
meta <- readRDS("01_measurements/tables/library_qc.rds")
adult <- filter(meta,stage=="adult")
np <- reticulate::import("numpy",convert=FALSE)
rng <- np$random$default_rng(410937L)
data.table::setDTthreads(1L)
panels <- readRDS("51_dyads/tables/panels.rds")

# 1. Draw six labeled estimates from each of two panels on every
# autosome. The seed is meaningful only with the original generator
# and eligible row order. Retain the chosen rows and the order.
draws <- list()
for (chr in paste0("chr",1:19)) {
  detail <- readRDS(file.path(root,"pairs",paste0(chr,".rds")))
  for (label in c("atac_loss","frank_Late")) {
    candidates <- filter(detail,panel==label,window=="flank",pair %in% c("batch1","batch2"))
    i <- array_from_file(rng$choice(nrow(candidates),6L,replace=FALSE))+1L
    z <- panels[[label]]
    stopifnot(!anyDuplicated(z$center[z$chrom==chr]),all(candidates$center[i] %in% z$center[z$chrom==chr]))
    draws[[paste(chr,label)]] <- data.frame(candidates[i,],input_rank=i)
  }
}
chosen <- bind_rows(draws) %>% mutate(draw=row_number())
print(head(chosen[c("draw","panel","chrom","center","pair","n_pairs")]))
write_precise(chosen,file.path(out,"draws.tsv"))

# 2. The review used the M track for coverage in each library. Take
# the intersection before reading the newer adult counts. A CpG can
# occur in two sampled windows so the index includes the draw ID.
tracks <- file.path(repos,meta$mc)
original_support <- function(file) {
  reader <- reticulate::import("pyBigWig",convert=FALSE)$open(file)
  on.exit(reader$close())
  ids <- lapply(seq_len(nrow(chosen)),function(i) {
    center <- as.integer(chosen$center[i])
    entries <- reticulate::py_to_r(reader$intervals(chosen$chrom[i],center-2000L,center+2001L))
    pos <- vapply(entries,function(x) x[[1]],0)
    i*2^28+pos[abs(pos-center)>500 & abs(pos-center)<=2000]
  })
  unlist(ids,use.names=FALSE)
}
support <- Reduce(intersect,lapply(tracks,original_support))
stopifnot(length(support)>0,!anyDuplicated(support))
query <- GenomicRanges::GRanges(sub("^chr","",chosen$chrom),
             IRanges::IRanges(chosen$center-2000L,chosen$center+2003L))
read_one <- function(id) {
  file <- file.path(repos,"quant_CG_adult",paste0(id,".genome.modc_quant.tsv.gz"))
  tabix <- Rsamtools::TabixFile(file)
  open(tabix)
  on.exit(close(tabix))
  lines <- Rsamtools::scanTabix(tabix,param=query)
  rows <- data.table::fread(text=paste(unlist(lines,use.names=FALSE),collapse="\n"),sep="\t",
     header=FALSE,col.names=c("chr","base","s","m","h","u","total","strand"),data.table=FALSE)
  row <- rep(seq_along(lines),lengths(lines))
  index <- row*2^28+rows$base-1L
  n <- rows$s+rows$u
  keep <- n>0 & index %in% support
  stopifnot(!anyDuplicated(index[keep]),all(paste0("chr",rows$chr)==chosen$chrom[row]))
  data.frame(index=index[keep],S=100*rows$s[keep]/n[keep],M=100*rows$m[keep]/n[keep],
             H=100*rows$h[keep]/n[keep],n=n[keep])
}
counts <- lapply(adult$sample_id,read_one)
sites <- sort(Reduce(intersect,lapply(counts,"[[","index")))
values <- lapply(counts,function(x) as.matrix(x[match(sites,x$index),c("S","M","H")]))
measured <- data.frame(draw=as.integer(sites%/%2^28),pos=as.integer(sites%%2^28))
stopifnot(all(vapply(values,function(x) all(is.finite(x)),TRUE)))

# 3. Re-read each 102 bp neighborhood. The flanking sequence is
# used only for this completeness check. Directly recompute the
# preselection mask before generating all two-site combinations.
coordinates <- GenomicRanges::GRanges(chosen$chrom[measured$draw],
                    IRanges::IRanges(measured$pos-49L,measured$pos+52L))
context <- as.character(Rsamtools::scanFa(Rsamtools::FaFile(reference),param=coordinates))
stopifnot(all(substr(context,51,52)=="CG"))
measured$usable <- !grepl("[^ACGT]",context)
pool_average <- function(indices) {
  stopifnot(length(indices)==2)
  (values[[indices[1]]]+values[[indices[2]]])/2
}
records <- kept <- supplied <- list()
for (test in 1:2) {
  training <- pool_average(which(adult$batch!=test & adult$condition=="control"))
  control <- pool_average(which(adult$batch==test & adult$condition=="control"))
  mutant <- pool_average(which(adult$batch==test & adult$condition=="mutant"))
  change <- mutant-control
  total <- training[,"S"]
  typed <- training[,"M"]+training[,"H"]
  share <- 100*training[,"H"]/ifelse(typed>0,typed,NA_real_)
  eligible <- measured$usable & total>=10 & total<90 & typed>0
  for (i in which(chosen$pair==paste0("batch",test))) {
    where <- which(measured$draw==i)
    supplied[[i]] <- data.frame(measured[where,],total=total[where],share=share[where],eligible=eligible[where],
                               change[where,,drop=FALSE])
    ids <- where[eligible[where]]
    candidates <- combn(ids,2)
    a <- candidates[1,]
    b <- candidates[2,]
    inside <- abs(measured$pos[a]-measured$pos[b])<=200 &
              abs(total[a]-total[b])<=5.00000001 & abs(share[a]-share[b])>=19.99999999
    first <- a[inside]
    second <- b[inside]
    if (!length(first)) stop("No direct support at draw ",i)
    delta <- sign(share[first]-share[second])*(change[first,,drop=FALSE]-change[second,,drop=FALSE])
    m <- colMeans(delta)
    x <- chosen[i,]
    error <- max(abs(unname(m)-c(x$adult_S,x$adult_M,x$adult_H)))
    stopifnot(nrow(delta)==x$n_pairs,error<1e-8)
    high <- ifelse(share[first]>share[second],first,second)
    low <- ifelse(share[first]>share[second],second,first)
    kept[[i]] <- data.frame(draw=i,high=measured$pos[high],low=measured$pos[low],delta)
    records[[i]] <- data.frame(x[c("panel","chrom","center")],test=x$pair,n_same=nrow(delta),max_error=error,
                       dS=m[1],dM=m[2],dH=m[3],row.names=NULL)
  }
}
checked <- bind_rows(records)
print(checked %>% group_by(panel) %>% summarise(draws=n(),pairs=sum(n_same),max_abs=max(max_error)))
write_precise(bind_rows(supplied),file.path(out,"sites.tsv.gz"))
write_precise(bind_rows(kept),file.path(out,"accepted.tsv"))
write_precise(checked,file.path(out,"neighbors.tsv"),12)
cat("Independent positions and high-minus-low comparisons in",out,"\n")
