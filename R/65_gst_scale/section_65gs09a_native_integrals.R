# 65_gst_scale/section_65gs09a_native_integrals.R
# Do full-resolution BigWig sums agree with equal weighting of every touched bin?
# Unit    An adult GST track on one chromosome, summarized per autosome and gene.
# Inputs  65gs01 track heights, original BigWig intervals, 65gs02 genes.
# Outputs 65_gst_scale/tables/ native/{track}.rds, native_totals.tsv,
#         bigwig_nf.tsv, native_gene_means.rds, unreported_spans.tsv and native_sums_by_chrom.tsv.
# From research/R on EC2 in mariner_env run
# Rscript 65_gst_scale/section_65gs09a_native_integrals.R

suppressPackageStartupMessages({library(GenomicRanges);library(rtracklayer);library(dplyr)})
source("shared/measurements.R")
source("65_gst_scale/signal_grid.R")
lib <- gst_libraries()
adults <- lib[lib$stage=="adult",]
paths <- read_gst("normalization_files.tsv")
info <- paths[startsWith(paths$name,"adult_") | startsWith(paths$name,"pooled_"),]
genes <- read_scale("scale_genes.tsv")
folder <- file.path(scale_tables,"native")
dir.create(folder,showWarnings=FALSE,recursive=TRUE)

# 1. Retrieve original run boundaries. A BigWig exact sum multiplies
# the height and the number of covered bases in single precision.
# Weight each edge only by its overlap with the half-open gene body.
# Adjacent runs with the same height still have separate products.
runs <- function(input,chr) {
  x <- rtracklayer::import.bw(input,which=GRanges(chr,IRanges(1L,unname(bp[chr]))))
  a <- start(x)-1L
  b <- end(x)
  prior <- c(0L,head(b,-1L))
  bad <- which(a<prior | a%%50L!=0 | b<=a)
  if (length(bad)) {print(x[head(bad)]);stop("Unexpected native grid on ",chr)}
  # The pooled files contain unreported spans near 10 Mb block
  # boundaries. They contribute zero to a sum divided by the full
  # gene length. Retain the actual gap coordinates for inspection.
  gaps <- data.frame(a=c(prior,tail(b,1L)),b=c(a,unname(bp[chr])))
  gaps <- gaps[gaps$a<gaps$b,]
  value <- x$score
  if(nrow(gaps)) {
    a <- c(a,gaps$a)
    b <- c(b,gaps$b)
    value <- c(value,numeric(nrow(gaps)))
    order <- order(a,method="radix")
    a <- a[order]
    b <- b[order]
    value <- value[order]
  }
  stopifnot(all(a==c(0L,head(b,-1L))),tail(b,1L)==bp[chr])
  list(a=a,b=b,value=value,gaps=gaps)
}
native_sum <- function(x,a,b) {
  first <- findInterval(a,x$b)+1L
  last <- findInterval(b,x$a,left.open=TRUE)
  stopifnot(all(first<=last),all(first>=1L),all(last<=length(x$b)))
  wi <- pmin(x$b[first],b)-a
  total <- float32(x$value[first]*wi)
  other <- last>first
  cumulative <- c(0,cumsum(float32(x$value*(x$b-x$a))))
  interior <- cumulative[last[other]]-cumulative[first[other]+1L]
  wj <- b[other]-x$a[last[other]]
  total[other] <- total[other]+interior+float32(x$value[last[other]]*wj)
  total
}

# 2. Whole-bin means use an unweighted average of every 50 bp bin
# touching a gene. Preserve the study's chromosome-concatenated
# double summation order, including its cumulative roundoff.
gene_signal <- function(i) {
  name <- info$name[i]
  input <- BigWigFile(info$path[i])
  np <- reticulate::import("numpy",convert=FALSE)
  values <- matrix(NA_real_,nrow(genes),6L,dimnames=list(genes$gene,
     c("bins","bins_restored","native","native_restored","weighted","weighted_restored")))
  totals <- gaps <- list()
  carry <- 0
  sample <- NULL
  for (chr in autosomes) {
    x <- runs(input,chr)
    y <- track_values(name,chr)
    idx <- which(genes$chrom==chr)
    a <- genes$a[idx]
    b <- genes$b[idx]
    restored <- genes$restored_end[idx]
    if(nrow(x$gaps)) gaps[[chr]] <- data.frame(name,chrom=chr,x$gaps)
    totals[[chr]] <- data.frame(name,chrom=chr,n_runs=length(x$b)-nrow(x$gaps),
           raw=sum(x$value*(x$b-x$a)),native=sum(float32(x$value*(x$b-x$a))))
    values[idx,"native"] <- native_sum(x,a,b)/(b-a)
    values[idx,"native_restored"] <- native_sum(x,a,restored)/(restored-a)
    values[idx,"weighted"] <- signal_mean(y,a,b)
    values[idx,"weighted_restored"] <- signal_mean(y,a,restored)
    prefix <- as.numeric(array_from_file(np$cumsum(np$array(c(carry,y),dtype="float64"))))
    carry <- tail(prefix,1L)
    first <- a%/%50L
    touched_mean <- function(end) {
      after <- (end-1L)%/%50L+1L
      (prefix[after+1L]-prefix[first+1L])/(after-first)
    }
    values[idx,"bins"] <- touched_mean(b)
    values[idx,"bins_restored"] <- touched_mean(restored)

    # 3. The independent check used the first 200,000 chromosome-1
    # runs reaching a rescaled height of one. Give each run one vote,
    # unlike the genome-wide per-bin ratio in 65gs05.
    if (chr=="chr1" && endsWith(name,"__rnorm")) {
      track <- sub("__rnorm$","",name)
      j <- head(which(x$value>=1),200000)
      original <- track_values(track,chr,"norm")
      value <- signal_mean(original,x$a[j],x$b[j])
      sample <- data.frame(track,n=length(j),nf_norm_over_rnorm=median(value/x$value[j]))
    }
  }
  stopifnot(!anyNA(values))
  saveRDS(values,file.path(folder,paste0(name,".rds")))
  cat(name,nrow(values),"genes across",length(totals),"autosomes\n")
  list(totals=bind_rows(totals),sample=sample,gaps=bind_rows(gaps))
}
first <- gene_signal(1L)
print(first$sample)
rest <- parallel::mclapply(2:nrow(info),gene_signal,mc.cores=workers,mc.preschedule=FALSE)
all <- c(list(first),rest)
failed <- which(!vapply(all,is.list,TRUE))
if(length(failed)) {print(info[failed,]);print(all[[failed[1]]]);stop("Track query failed")}
details <- bind_rows(lapply(all,"[[","totals"))
totals <- details %>% group_by(name) %>% summarise(whole_total=sum(native),exact_double=sum(raw),.groups="drop") %>%
  mutate(kind=case_when(endsWith(name,"__norm") ~ "norm",endsWith(name,"__rnorm") ~ "rnorm",TRUE ~ "pooled"),
         track=sub("__r?norm$","",name),
         genotype=ifelse(grepl("ctrl|Ctrl",track),"ctrl","mut"))
nf <- bind_rows(lapply(all,"[[","sample"))
nf <- adults %>% dplyr::select(track,batch,genotype) %>% left_join(nf,by="track",relationship="one-to-one")
raw <- totals$whole_total[match(paste0(nf$track,"__norm"),totals$name)]
rescaled <- totals$whole_total[match(paste0(nf$track,"__rnorm"),totals$name)]
nf$total_ratio_norm_over_rnorm <- raw/rescaled
print(nf)
write_precise(details,file.path(scale_tables,"native_sums_by_chrom.tsv"))
write_precise(bind_rows(lapply(all,"[[","gaps")),file.path(scale_tables,"unreported_spans.tsv"))
write_precise(totals,file.path(scale_tables,"native_totals.tsv"))
write_precise(nf,file.path(scale_tables,"bigwig_nf.tsv"))

# 4. Name columns by track and rows by gene, preserving the
# independent BED order. Compare all six definitions downstream.
signal <- lapply(file.path(folder,paste0(info$name,".rds")),readRDS)
names(signal) <- info$name
matrices <- lapply(colnames(signal[[1]]),function(field) do.call(cbind,lapply(signal,function(x) x[,field])))
names(matrices) <- colnames(signal[[1]])
print(matrices$native[1:3,1:3])
saveRDS(matrices,file.path(scale_tables,"native_gene_means.rds"))
cat("Saved full-resolution and grid-based means in",scale_tables,"\n")
