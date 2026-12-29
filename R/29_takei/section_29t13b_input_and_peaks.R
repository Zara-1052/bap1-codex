# 29_takei/section_29t13b_input_and_peaks.R
# Can the input library or signal concentrated in a few tiles obscure agreement?
# Unit    A fully measured 200 kb region and the individual IP and input tracks.
# Inputs  29t11–12 regional measurements, 29t13a controls and 29f02–i03 reference tiles.
# Outputs 29_takei/tables/transfer/ takei_reference_{input,values,agreement},
#         every regional mean check and the peak-sensitive comparisons.
# From research/R in mariner_env run
# Rscript 29_takei/section_29t13b_input_and_peaks.R

library(data.table)
setDTthreads(1L)
source("29_regions/regional_measurements.R")
source("29_takei/image_regions.R")
out <- transfer
d <- supported_regions("median")[clean_tiles==200L]
external <- fread(file.path(out,"external_acetylation.tsv.gz"))
measured <- readRDS(file.path(out,"laboratory_samples.rds"))
measured <- measured[match(d$bin_id,bin_id)]
stopifnot(identical(measured$bin_id,d$bin_id),identical(d$bin_id,external$bin_id))
center <- reference_vector(d)
np <- reticulate::import("numpy",convert=FALSE)
groups <- unique(public_pairs[,.(mark,stage)])[order(mark,stage)]
lab_id <- c(H3K27ac="ac",H3K27me3="me3",H3K36me2="k36me2",H3K36me3="k36me3")

# 29t13b.1  Keep IP, input and adjusted regional signal separate ----
# The first two me3 IPs share a control. They form a single input
# unit. For every other mark there is one IP per age.
unit_mean <- function(x,mark) {
  if (mark=="H3K27me3") x <- cbind((x[,1L]+x[,2L])/2,x[,-c(1L,2L),drop=FALSE])
  ordered_mean(x)
}
raw <- as.matrix(measured[,..public_signals])
z <- relative_chip(list(value=raw,valid=rep(TRUE,nrow(d))),center)
values <- receipts <- list()
for (i in seq_len(nrow(groups))) {
  tag <- groups$mark[i]
  age <- groups$stage[i]
  pairs_for_mark <- public_pairs[mark==tag & stage==age]
  ip <- z[,pairs_for_mark$ip,drop=FALSE]
  input <- z[,pairs_for_mark$input_gsm,drop=FALSE]
  if (tag=="H3K27me3") stopifnot(pairs_for_mark$input_gsm[1L]==pairs_for_mark$input_gsm[2L])
  versions <- list(IP=ip,input=input,adjusted=ip-input)
  for (name in names(versions)) {
    label <- paste(tag,age,name,sep="_")
    values[[label]] <- unit_mean(versions[[name]],tag)
  }
  earlier <- if (tag=="H3K27me3") age else paste(age,other_marks[[tag]],sep="_")
  stopifnot(max(abs(values[[label]]-d[[earlier]]))<1e-8)
  receipts[[i]] <- pairs_for_mark[,.(mark,stage,ip,control=input_gsm)]
  association <- vapply(seq_len(ncol(ip)),function(j)
    cor(ip[,j],input[,j],method="spearman"),0)
  receipts[[i]][,correlation:=association]
}
print(rbindlist(receipts))
write_precise(rbindlist(receipts),file.path(out,"takei_reference_input.tsv"))

# 29t13b.2  Rebuild all 200 tile observations independently of probes ----
# Verify the whole-region mean again before asking how much the
# strongest 10 kb of IP signal can change the comparison.
tiles <- setNames(lapply(public_signals,function(name) matrix(NA_real_,nrow(d),200L)),public_signals)
for (chr in autos) {
  i <- which(d$chrom==chr)
  positions <- outer(d$start[i]%/%1000L,1:200,"+")
  library_values <- public_values(chr,public_signals)
  for (label in public_signals) tiles[[label]][i,] <- matrix(library_values[positions,label],nrow=length(i))
  cat(chr,length(i),"fully measured regions\n")
}
quality <- rbindlist(lapply(public_signals,function(name) {
  regional <- rowMeans(tiles[[name]])
  errors <- abs(regional-raw[,name])
  stopifnot(max(errors-1e-5*abs(raw[,name]))<1e-8)
  data.table(gsm=name,n=length(regional),largest=max(errors),bin_id=d$bin_id[which.max(errors)])
}))
write_precise(quality,file.path(out,"reassembled_public_means.tsv"))

# 29t13b.3  Compare a regional mean to the strongest ten tiles ----
# Select the strongest ten IP and the strongest ten adjusted values
# separately. At ties take exactly enough copies of the cutoff value
# to reach ten. A mean of adjusted tile logs is a third readout.
strongest_mean <- function(x,n=10L) {
  cutoff <- matrixStats::rowOrderStats(x,which=ncol(x)-n+1L)
  above <- x>cutoff
  selected <- rowSums(above)
  stopifnot(all(selected<n),all(rowSums(x>=cutoff)>=n))
  direct <- (rowSums(x*above)+(n-selected)*cutoff)/n
  # Summation order alone can split tied means of acetylation.
  # Retain the original order of the ten values after partitioning,
  # checking both the cutoff and the independently computed average.
  arranged <- np$partition(np$ascontiguousarray(x),as.integer(ncol(x)-n),axis=1L)
  largest <- array_from_file(arranged)[,ncol(x)-n+seq_len(n),drop=FALSE]
  stopifnot(all(largest>=cutoff),all(rowSums(largest>cutoff)==selected))
  historical <- array_from_file(np$mean(np$ascontiguousarray(largest),axis=1L))
  stopifnot(max(abs(historical-direct))<1e-10)
  historical
}
peak_sets <- groups[mark %in% c("H3K27ac","H3K27me3")]
for (i in seq_len(nrow(peak_sets))) {
  tag <- peak_sets$mark[i]
  age <- peak_sets$stage[i]
  set <- public_pairs[mark==tag & stage==age]
  statistics <- lapply(seq_len(nrow(set)),function(j) {
    a <- tiles[[set$ip[j]]]/center[,set$ip[j]]
    b <- tiles[[set$input_gsm[j]]]/center[,set$input_gsm[j]]
    enrichment <- array_from_file(np$log2((a+.1)/(b+.1)))
    cbind(IP_top=strongest_mean(a),adjusted_top=strongest_mean(enrichment),
          mean_log_adjusted=rowMeans(enrichment))
  })
  for (name in colnames(statistics[[1L]])) {
    x <- vapply(statistics,function(v)v[,name],numeric(nrow(d)))
    values[[paste(tag,age,name,sep="_")]] <- unit_mean(x,tag)
  }
}

# 29t13b.4  Keep each developmental comparison traceable to a column ----
# Use the same region set for both protein measurements, the public
# tracks, sequencing controls and technical correlates.
correlate <- function(signal,panel) vapply(panel,function(y)
  cor(signal,y,method="spearman"),0)
results <- list()
for (field in names(values)) {
  key <- strsplit(field,"_",fixed=TRUE)[[1L]]
  mark <- key[1L]
  age <- key[2L]
  method <- paste(key[-(1:2)],collapse="_")
  panel <- list(Granule_IF=d[[paste0("Granule_",mark)]],Purkinje_IF=d[[paste0("Purkinje_",mark)]],
                GC=d$gc,mask=d$hidden,control_PC=d$pc_c)
  if (mark!="H3K9me3") panel$lab_control <- d[[paste0(lab_id[[mark]],"_c")]]
  if (mark=="H3K27ac") panel <- c(panel,as.list(external[,-1L]))
  rho <- correlate(values[[field]],panel)
  results[[field]] <- data.table(mark=mark,age=age,source=method,comparison=names(rho),n=nrow(d),rho=rho)
}
for (field in names(external)[-1L]) {
  rho <- correlate(external[[field]],list(lab_control=d$ac_c,Granule_IF=d$Granule_H3K27ac,control_RNA=d$rna_c))
  results[[field]] <- data.table(mark="H3K27ac",age=sub("Zhao_","",field),source="Zhao",
                                 comparison=names(rho),n=nrow(d),rho=rho)
}
agreement <- rbindlist(results)
print(agreement[age=="P21" & mark %in% c("H3K27ac","H3K27me3") &
                comparison %in% c("Granule_IF","Zhao_P20")])
write_precise(agreement,file.path(out,"takei_reference_agreement.tsv"))
write_precise(cbind(external,as.data.table(values)),file.path(out,"takei_reference_values.tsv.gz"))
cat("Saved",nrow(agreement),"regional correlations in",out,"\n")
