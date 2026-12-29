# 67_snp_blocks/section_67n_atac_indicators.R
# Does ATACmut1 have the same genetic profile as the other five mutants?
# Unit    A pooled chr8 subinterval, a library or one covered autosomal window.
# Inputs  Retained window depths, 67b–c mapped and unmapped ATAC counts.
# Outputs 67_snp_blocks/tables/{atacmut1_indicators,atac_depth,intermediate_fraction_by_library}.tsv.
# From research/R run   Rscript 67_snp_blocks/section_67n_atac_indicators.R

source("shared/precision.R")
out <- Sys.getenv("SNP_ANALYSIS","67_snp_blocks/tables")
path <- Sys.getenv("SNP_DEPTHS","../reviews/opus_audit/snp_blocks/results/windows.tsv.gz")
fields <- c("lib","chrom","mb","shared_site_reads","shared_site_alt_frac")
data.table::setDTthreads(1L)
data <- data.table::fread(path,select=fields,data.table=FALSE,na.strings=c("","NA"))
cre <- read.delim("67_snp_blocks/tables/flox_cre_atac.tsv")
coverage <- read.delim("67_snp_blocks/tables/atac_coverage.tsv")
sex <- read.delim("67_snp_blocks/tables/sex_idxstats.tsv")
target <- "ATACmut1"
others <- paste0("ATACmut",2:6)
controls <- paste0("ATACctrl",1:6)
dir.create(out,showWarnings=FALSE,recursive=TRUE)

# 1. The estimate pools ALT evidence over all observed positions
# in each subinterval, including windows too sparse for a dosage
# call. Source inputs use four significant digits for the fractions.
w <- subset(data,chrom!="chrX")
w$a <- w$shared_site_reads*w$shared_site_alt_frac
spans <- data.frame(start=c(49,54,58,64),end=c(52,58,62,69))
sites <- subset(w,chrom=="chr8" & lib %in% c(target,others,controls))
rows <- do.call(rbind,lapply(seq_len(nrow(spans)),function(i) {
  lo <- spans$start[i]
  hi <- spans$end[i]
  d <- subset(sites,mb>=lo & mb<hi)
  d$group <- ifelse(d$lib==target,"mut1",ifelse(d$lib %in% others,"other_mutants","controls"))
  pooled <- aggregate(cbind(a,shared_site_reads)~group,d,sum)
  pooled$fraction <- with(pooled,a/shared_site_reads)
  data.frame(start=lo,end=hi,pooled)
}))
print(rows)
write_precise(rows,file.path(out,"atac_linked_sites.tsv"))
m1 <- subset(rows,group=="mut1")
rest <- subset(rows,group=="other_mutants")
stopifnot(identical(m1$start,rest$start))
indicators <- data.frame(indicator=sprintf("chr8:%d-%d haplotype alt frac (mut1 / mut2-6)",m1$start,m1$end),
  mut1=m1$fraction,others=rest$fraction,ratio=m1$fraction/rest$fraction,mut1_reads=m1$shared_site_reads)

# 2. Cre count normalization and the Y/autosome ratio may respond
# to composition or library quality. A large ratio cannot by itself
# identify a biological source. Preserve all four-digit Cre rates
# consumed by the original ATAC comparison beside the direct values.
depth <- merge(cre,coverage,by="lib",all.x=TRUE)
depth <- merge(depth,sex[c("lib","Y_per_auto","X_per_auto")],by="lib",all.x=TRUE)
depth$group <- ifelse(depth$lib==target,"mut1",ifelse(depth$lib %in% others,"other_mutants","controls"))
measure <- c("cre_per_million_autosomal","cre_per_million_unmapped","Y_per_auto","X_per_auto","ratio")
relative <- do.call(rbind,lapply(measure,function(name) {
  x <- depth[[name]]
  v <- if (name %in% measure[1:2]) as.numeric(sprintf("%.4g",x)) else x
  main <- v[depth$lib==target]
  m <- v[depth$lib %in% others]
  c <- v[depth$lib %in% controls]
  data.frame(measure=name,mut1=main,others=median(m),ratio=main/median(m),
    other_low=min(m),other_high=max(m),control_low=min(c),control_high=max(c),
    direct=x[depth$lib==target]/median(x[depth$lib %in% others]))
}))
print(relative)
cre_line <- data.frame(indicator="Cre reads per M autosomal (mut1 / median mut2-6)",
                        relative[1,c("mut1","others","ratio")],mut1_reads=NA_real_)
indicators <- rbind(indicators,cre_line)
write_precise(indicators,file.path(out,"atacmut1_indicators.tsv"))
write_precise(depth,file.path(out,"atac_depth.tsv"))
write_precise(relative,file.path(out,"atac_relative.tsv"))

# 3. Intermediate frequencies are a library-level mixture indicator.
# This test uses ALT fractions in [0.03,0.25) and at least 300
# shared-site observations. The differently normalized ratios in
# 67n5 have different thresholds and a different denominator.
eligible <- subset(w,shared_site_reads>=300L)
full <- subset(eligible,!grepl("^(H3K27|H2AK119ubLate)",lib))
full$intermediate <- with(full,shared_site_alt_frac>=.03 & shared_site_alt_frac<.25)
summary <- aggregate(intermediate~lib,full,sum)
summary$windows <- aggregate(intermediate~lib,full,length)$intermediate
summary$frac <- with(summary,intermediate/windows)
summary <- summary[order(summary$lib,method="radix"),c("lib","windows","intermediate","frac")]
print(head(summary[order(-summary$frac),]))
write_precise(full,file.path(out,"intermediate_windows.tsv.gz"))
write_precise(summary,file.path(out,"intermediate_fraction_by_library.tsv"))
cat("Saved support in",nrow(full),"full-depth library windows to",out,"\n")
