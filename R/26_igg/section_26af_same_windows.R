# 26_igg/section_26af_same_windows.R
# What limits follow from using exactly the same readable windows for
# antibody and IgG signal? Can a few regions dominate the lower tail?
# Unit: one 1 Mb window under each Cre endpoint and pileup rule.
# Inputs: 26s direct base sums, 22a labels, 26a fragment windows and
# 22d library IDs. Chapter 26d used the same 55% coverage criterion.
# Outputs: tables/matched/ every bound, the lowest 15 windows per
# profile, seven selected diagnostics and endpoint sensitivities.
# Working directory: research/R
# Rscript 26_igg/section_26af_same_windows.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("22_ubiquitin/bin_annotations.R")
root <- "26_igg/tables"
out <- file.path(root,"matched")
dir.create(out,showWarnings=FALSE)
windows <- "26_background/tables/windows"
metadata <- fread("22_ubiquitin/tables/library_key.tsv")[mark=="ub" & input=="public"]
cre <- data.table(chrom=c("chr6","chr8","chr8"),start=c(64725000L,49660000L,30000000L),
                  end=c(64735000L,49835000L,43000000L))
profiles <- c(igg1="IgGnegCtrl1",igg2="IgGnegCtrl2")
examples <- data.table(chrom=paste0("chr",c(14,14,14,7,8,9,17)),mb=c(3L,4L,5L,59L,128L,37L,64L))
coverage_cutoff <- .55
variants <- c("uncapped","cap10kb_999","cap50bp_9999")
genome <- fread(file.path(windows,"territory.tsv"))
genome[,id:=.I]
labels <- signal <- list()
for (chr in mouse_autosomes) {
  labels[[chr]] <- as.raw(readRDS(file.path("22_ubiquitin/tables/labels",paste0(chr,".rds")))$lab)
  signal[[chr]] <- lapply(profiles,function(name)readRDS(file.path(root,"per_base",paste0(name,"_",chr,".rds"))))
}
block_sum <- function(x,size) {
  # Include a final partial block. The historical megabase grid
  # also retains a final empty row after any exact terminal multiple.
  group <- (seq_along(x)-1L)%/%size
  value <- as.numeric(rowsum(as.numeric(x),group,reorder=FALSE))
  if(size==20000L && length(x)%%size==0L) value <- c(value,0)
  value
}
summary <- ranked <- diagnostics <- thresholds <- values <- list()

for (version in c("cre","bed")) {
  # 26af.1  Independently reconstruct the territory mask ----
  # The first exclusion included the 50 bp bin starting at the BED
  # right endpoint. Retain its outcome and quantify the half-open rule.
  valid <- by_chr <- list()
  for (chr in mouse_autosomes) {
    x <- labels[[chr]]
    intervals <- cre[chrom==chr]
    if (version=="cre") intervals[,end:=end+1L]
    ok <- as.integer(x)<7L & !overlap_bins(intervals,length(x))
    valid[[chr]] <- ok
    by_chr[[chr]] <- block_sum(ok,20000L)
  }
  area <- unlist(by_chr,use.names=FALSE)
  field <- paste0(version,"_readable")
  stopifnot(identical(as.numeric(genome[[field]]),area))
  eligible <- genome$bins==20000L & area>=coverage_cutoff*genome$bins
  shape <- genome[,.(chrom,mb,id,bins)]
  shape[,c("territory","eligible","readable_fraction"):=list(area/sum(area),eligible,area/bins)]

  # 26af.2  Cap signal per 50 bp bin or per 10 kb sum ----
  # The coarse rule uses a sum over windows with some eligible bases.
  # Distribute any reduction proportionally among that window's bins.
  # This differs from a cap on 10 kb *density* in 26ae.
  for (g in names(profiles)) {
    active <- lapply(mouse_autosomes,function(chr)signal[[chr]][[g]][valid[[chr]]])
    cap50 <- quantile(unlist(active,use.names=FALSE),.9999,names=FALSE)
    capped <- kb <- list()
    for (chr in mouse_autosomes) {
      x <- as.numeric(signal[[chr]][[g]])
      x[!valid[[chr]]] <- 0
      kb[[chr]] <- data.table(chrom=chr,bin=seq_along(block_sum(x,200L))-1L,
                 value=block_sum(x,200L),readable=block_sum(valid[[chr]],200L))
    }
    reference <- rbindlist(kb)
    cap10 <- reference[readable>0,quantile(value,.999,names=FALSE)]
    thresholds[[paste(version,g)]] <- data.table(rule=version,shape=g,cap50,cap10)
    for (chr in mouse_autosomes) {
      x <- as.numeric(signal[[chr]][[g]])
      x[!valid[[chr]]] <- 0
      scaling <- pmin(1,cap10/pmax(kb[[chr]]$value,1e-12))
      y <- x*scaling[(seq_along(x)-1L)%/%200L+1L]
      capped[[chr]] <- data.table(uncapped=block_sum(x,20000L),
                       cap10kb_999=block_sum(y,20000L),cap50bp_9999=block_sum(pmin(x,cap50),20000L))
    }
    combined <- rbindlist(capped)
    for (variant in variants) {
      amount <- combined[[variant]]
      shape[,(paste0(g,"_",variant)):=(amount/sum(amount))/(territory+1e-300)]
    }
    cat(format(Sys.time()),version,g,"50 bp cap",cap50,"10 kb cap",cap10,"\n")
  }

  # 26af.3  Keep the full readable denominator in all comparisons ----
  # Restrict windows only after each library's normalization. The
  # upper-limit percentiles are descriptive tail measures.
  for (i in seq_len(nrow(metadata))) {
    sample <- metadata[i]
    data <- readRDS(file.path(windows,paste0(sample$srr,".rds")))
    stopifnot(identical(data$chrom,shape$chrom),identical(data$mb,shape$mb))
    raw <- data[[field]]
    enrichment <- (raw/sum(raw))/(shape$territory+1e-300)
    shape[,(sample$library):=enrichment]
    x <- enrichment[eligible]
    q <- quantile(x,c(.01,.05,.005),names=FALSE)
    row <- data.table(rule=version,lib=sample$library,geno=sample$genotype,n=length(x),
                      terr_p1=q[1L],terr_p5=q[2L],terr_p0.5=q[3L])
    for (g in names(profiles)) for (variant in variants) {
      label <- paste0(g,"_",variant)
      ratio <- x/shape[[label]][eligible]
      key <- paste0(label,c("_p1","_p5"))
      row[,(key):=as.list(quantile(ratio,c(.01,.05),names=FALSE))]
    }
    summary[[paste(version,sample$library)]] <- row
  }
  controls <- metadata[genotype=="ctrl",library]
  shape[,control_mean:=rowMeans(.SD),.SDcols=controls]
  for (g in names(profiles)) {
    x <- shape[eligible==TRUE,.(chrom,mb,control_mean,
                 uncapped=get(paste0(g,"_uncapped")),clipped=get(paste0(g,"_cap10kb_999")))]
    x[,ratio:=control_mean/uncapped]
    ranked[[paste(version,g)]] <- cbind(rule=version,track=g,head(x[order(ratio)],15L))
  }
  diagnostics[[version]] <- cbind(rule=version,shape[examples,on=c("chrom","mb")])
  values[[version]] <- cbind(rule=version,shape)
}
bound <- rbindlist(summary)
report <- rbindlist(diagnostics)
affected <- report[rule=="cre" & (chrom=="chr14" | chrom=="chr7")]
print(range(unlist(affected[,..controls])))
print(bound[geno=="ctrl",lapply(.SD,median),by=rule,.SDcols=grep("p1$",names(bound),value=TRUE)])
differences <- melt(bound,id.vars=c("rule","lib","geno","n"),variable.factor=FALSE)
changes <- dcast(differences,lib+geno+variable~rule,value.var="value")
changes[,delta:=bed-cre]
print(changes[,.(estimates=.N,largest=max(abs(delta)))])
write_precise(bound,file.path(out,"mb_bound_verify.tsv"))
write_precise(changes,file.path(out,"endpoint_changes.tsv"))
write_precise(rbindlist(values),file.path(out,"matched_windows.tsv.gz"))
write_precise(rbindlist(ranked),file.path(out,"lowest_15.tsv"))
write_precise(report,file.path(out,"diagnostic_windows.tsv"))
write_precise(rbindlist(thresholds),file.path(out,"caps.tsv"))
cat("Saved both endpoints and all three pileup rules in",out,"\n")
