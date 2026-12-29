# 29_trimethyl/section_29tk01_retained_signal.R
# How much H3K36me2, H3K36me3 and H3K27me3 signal falls on the exact retained coding intervals?
# Unit    a retained base, aggregated over coding genes and blocks separately
# Inputs  02b tracks, 29c05 and 29c08 pieces, 29m04 symmetric peaks, 29mp01 whole genes, 29sp05 proxy
# Outputs 29_trimethyl/tables/ tri_positions genes, blocks, chromosome checks and input inventory
# From research/R in mariner_env run
# Rscript 29_trimethyl/section_29tk01_retained_signal.R

library(data.table)
setDTthreads(1L)
source("29_polycomb/anchor_regions.R")
out <- "29_trimethyl/tables"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
bins <- Sys.getenv("BAP1_BINS","02_chromatin_signals/bins")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
files <- c(file.path("29_coding/tables",c("coding_methyl_forms.tsv.gz","coding_segments.tsv.gz",
    "me1_blocks_positions.tsv.gz","me1_blocks_parts.tsv.gz")),"29_k36/tables/k36_metadata.tsv",
    "29_polycomb/tables/support/plot_best.tsv","29_marker/tables/marker_same_threshold.bed.tsv.gz",
    "29_specificity/tables/specificity_empirical.tsv")
genes <- fread(files[1L])
region <- fread(files[2L])[scope=="coding" & id %in% genes$id]
blocks <- fread(files[3L],dec=".")
parts <- fread(files[4L])
k36 <- fread(files[5L])[order(condition,rep)]
k27 <- fread(files[6L])[mark=="me3"][order(condition,sheet_rep)]
peaks <- fread(files[7L])[mark=="adult"]
tracks <- c(k36[mark=="H3K36me2",track],k36[mark=="H3K36me3",track],
       paste0("adult_me3_",rep(c("ctrl","mut"),each=4L),"_all_",1:4))
stopifnot(nrow(genes)==17936L,!anyDuplicated(genes$id),!anyDuplicated(blocks$block),
      identical(k27$plot,tracks[24L+c(2,1,3,4,6,5,7,8)]),uniqueN(tracks)==32L,
      all(touching(region,region)==1L),all(touching(parts,parts)==1L))
print(k27[,.(condition,sheet_rep,plot)])

# 29tk01.1  Integrate all three tracks on the same bases ----
# Measurements are 50 bp bins. Sum the fractional endpoint
# bins and the intervening complete bins. On each chromosome
# check the shortest, longest and 11 spaced pieces directly.
pieces <- rbind(region[,..coordinates],parts[,..coordinates])
measure <- function(chr) {
  i <- which(pieces$chrom==chr)
  p <- pieces[i]
  bp <- p$end-p$start
  stopifnot(all(bp>0))
  check <- unique(c(which.min(bp),which.max(bp),1L+floor(seq(0,length(bp)-1,length.out=11L))))
  result <- data.table(row=i)
  errors <- list()
  for (name in tracks) {
    y <- read_track(chr,name,bins)
    area <- signal_mean(y,p$start,p$end)*bp
    measured <- vapply(check,function(j) {
      index <- seq.int(p$start[j]%/%50,(p$end[j]-1)%/%50)
      bases <- pmin(p$end[j],50*(index+1))-pmax(p$start[j],50*index)
      stopifnot(sum(bases)==bp[j])
      sum(bases*y[index+1L])
    },numeric(1))
    gap <- abs(measured-area[check])
    if (any(gap>1e-5+1e-6*abs(measured))) stop(chr," ",name," row ",i[check[which.max(gap)]])
    errors[[name]] <- data.table(chrom=chr,track=name,n=length(i),checked=length(check),max_difference=max(gap))
    result[,(name):=area]
  }
  cat(chr,nrow(p),"pieces\n")
  list(area=result,checks=rbindlist(errors))
}
measurements <- parallel::mclapply(autos,measure,mc.cores=workers)
stopifnot(!any(vapply(measurements,inherits,TRUE,"try-error")))
areas <- rbindlist(lapply(measurements,"[[","area"))[order(row)]
checks <- rbindlist(lapply(measurements,"[[","checks"))
stopifnot(identical(areas$row,seq_len(nrow(pieces))),nrow(checks)==608L)

# 29tk01.2  Divide by the total retained width after pooling ----
# A peak in a removed segment does not qualify. A retained
# piece with a peak in either genotype flags the whole unit.
integrate <- function(keys,intervals,unit,width,area) {
  i <- match(intervals[[unit]],keys[[unit]])
  stopifnot(!anyNA(i),all(keys$chrom[i]==intervals$chrom),uniqueN(i)==nrow(keys),
        all(rowsum(intervals$end-intervals$start,i)==keys[[width]]))
  signal <- rowsum(as.matrix(area[,..tracks]),i)/keys[[width]]
  stopifnot(all(is.finite(signal)),min(signal)> -1e-8)
  result <- cbind(keys,as.data.table(signal))
  for (label in c("ctrl","mut")) {
    hits <- touching(intervals,peaks[group==label])>0L
    result[,(paste0("ever_",label)):=tabulate(i[hits],nrow(keys))>0]
  }
  result[,ever:=ever_ctrl | ever_mut]
  result
}
g <- integrate(genes[,.(id,chrom,retained_bp)],region,"id","retained_bp",areas[seq_len(nrow(region))])
b <- integrate(blocks[,.(id,chrom,block,bp)],parts,"block","bp",areas[nrow(region)+seq_len(nrow(parts))])
print(g[,.(genes=.N),by=.(ever_ctrl,ever_mut)])
print(b[,.(blocks=.N),by=.(ever_ctrl,ever_mut)])

# 29tk01.3  Check known K36me2 and complete genes ----
# An untrimmed gene covers the same bases as the 03b mean.
# That earlier measurement uses single precision.
prior <- fread("29_me1_prediction/tables/me1_predictor_basis.tsv.gz",dec=".")
tag <- fread("29_coding/tables/within_influence_peaks.tsv.gz")
original <- as.data.table(read_panel("genes","body"))
full <- which(genes$retained_bp==genes$gene_bp)
j <- match(genes$id[full],original$ensembl)
k <- tracks[1:12]
reference <- as.matrix(original[j,..tracks])
error <- abs(as.matrix(g[full,..tracks])-reference)
stopifnot(!anyNA(j),all(error<=5e-7+4e-6*abs(reference)),identical(g$id,prior$id),
      max(abs(as.matrix(g[,..k])-as.matrix(prior[,..k])))<1e-8,
      max(abs(as.matrix(b[,..k])-as.matrix(blocks[,..k])))<1e-8,
      identical(tag$block,b$block),identical(tag$adult_ever,b$ever))
cat(length(full),"complete genes, maximum track difference",max(error),"\n")
inputs <- c(file.path(bins,paste0(tracks,".h5")),files)
record <- data.table(file=basename(inputs),path=c(paste0("BAP1_BINS/",basename(inputs[seq_along(tracks)])),files),
                     bytes=file.size(inputs),sha256=fingerprint(inputs))
write_precise(g,file.path(out,"tri_positions_genes.tsv.gz"))
write_precise(b,file.path(out,"tri_positions_blocks.tsv.gz"))
write_precise(checks,file.path(out,"tri_positions_checks.tsv"))
write_precise(record,file.path(out,"tri_positions_inputs.tsv"))
cat("Saved",sum(checks$checked),"direct segment checks in",out,"\n")
