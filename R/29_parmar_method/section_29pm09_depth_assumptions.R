# 29_parmar_method/section_29pm09_depth_assumptions.R
# How far does the percentile scale move the mutant libraries?
# Unit    one adult library and its collection-date contrast on the log2 scale
# Inputs  24f readable totals, 29pm03 per-base integral means, 29pm04 midpoint counts
# Outputs library factors, May 2025 scale changes and offsets against midpoint counts
# From research/R in mariner_env run
# Rscript 29_parmar_method/section_29pm09_depth_assumptions.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_parmar_method/tables"
libraries <- fread(file.path(out,"libraries.tsv"),colClasses=list(character="date"))
totals <- fread(file.path(out,"track_totals.tsv"))
fragments <- fread(file.path(out,"fragment_totals.tsv"))
trace <- fread("24_scale/tables/trace/factors.tsv",colClasses=list(character="date"))
libs <- libraries$lib
plot_rows <- totals[source=="percentile"][match(libs,lib)]
depth <- trace[match(libs,lib)]
stopifnot(identical(plot_rows$lib,libs),identical(depth$lib,libs),identical(fragments$lib,libs),
          identical(depth$date,libraries$date),identical(depth$genotype,libraries$genotype))
mutant <- libraries$genotype=="mut"
log_change <- function(signal,group) mean(log2(signal[group]))-mean(log2(signal[!group]))

# 29pm09.1  Put the plotted signal on an equal-total basis ----
# Each animal gets a single multiplier. The geometric mean retains
# the average log intensity across libraries. Readable totals in 24f
# count 50 bp bins. The independent check uses integrated bases.
normalizers <- libraries[,.(lib,date,genotype,srr)]
normalizers[,c("plotted","fragment_coverage","midpoints"):=
         list(depth$rnorm_total_readable,depth$frag_q30u_cov_readable,fragments$n_unique_q30_chr1_19)]
normalizers[,track_total:=plot_rows$T_readable]
normalizers[,all_autosomal:=plot_rows$T_all]
stopifnot(max(abs(normalizers$track_total/50-normalizers$plotted))<1e-5)
normalizers[,depth_factor:=exp(mean(log(plotted)))/plotted]
normalizers[,coverage_factor:=exp(mean(log(fragment_coverage)))/fragment_coverage]
normalizers[,midpoint_factor:=1e6/midpoints]
normalizers[,log2_depth_factor:=log2(depth_factor)]
print(normalizers[,.(lib,date,genotype,plotted,depth_factor,log2_depth_factor)])
write_precise(normalizers,file.path(out,"normalizers.tsv"))
per_date <- normalizers[,.(offset=log_change(plotted,genotype=="mut")),by=date]
print(per_date)
cat("Equal weight per date",mean(per_date$offset),
    "equal weight per library",log_change(normalizers$plotted,mutant),"\n")

# 29pm09.2  Compare signal per million observed midpoint fragments ----
# Use exactly the same BED records for the two numerators. Overlapping
# or repeated transcript records enter both totals with the same weight.
# Sum the integrals to count every covered base in each row.
denominators <- copy(normalizers)
for (panel in c("me3late","pcgenes")) {
  f <- fread(file.path(out,paste0(panel,"_fragment_counts.tsv.gz")))
  m <- fread(file.path(out,paste0(panel,"_region_means.tsv.gz")))[chrom %in% paste0("chr",1:19)]
  stopifnot(all(vapply(c("chrom","start","end"),function(k) identical(m[[k]],f[[k]]),TRUE)))
  integral <- as.matrix(m[,..libs])*(m$end-m$start)
  cpm <- sweep(as.matrix(f[,..libs]),2L,normalizers$midpoints/1e6,"/")
  stopifnot(!anyNA(integral))
  denominators[,(paste0(panel,"_integral")):=colSums(integral)]
  denominators[,(paste0(panel,"_cpm")):=colSums(cpm)]
  denominators[,(paste0(panel,"_per_cpm")):=colSums(integral)/colSums(cpm)]
}
fields <- c("plotted","track_total","all_autosomal","midpoints","me3late_per_cpm","pcgenes_per_cpm")
offsets <- rbindlist(lapply(fields,function(k) {
  x <- denominators[[k]]
  by_date <- denominators[,.(offset=log_change(get(k),genotype=="mut")),by=date]
  rbind(by_date,data.table(date=c("mean_by_date","pooled"),
        offset=c(mean(by_date$offset),log_change(x,mutant))))[,basis:=k]
}))
print(dcast(offsets,date~basis,value.var="offset"))
write_precise(denominators,file.path(out,"paired_depth.tsv"))
write_precise(offsets,file.path(out,"offsets.tsv"))

# 29pm09.3  Was the offset already present before the final scaling? ----
# Only the May 2025 samples entered the final percentile run as
# direct RPKM tracks. Compare both definitions of autosomal depth.
observed <- merge(totals,libraries[,.(lib,genotype,date)],by="lib")[date=="2025-05-14"]
may <- observed[,.(all_log2=log_change(T_all,genotype=="mut"),
       readable_log2=log_change(T_readable,genotype=="mut")),by=source]
print(may)
before_after <- dcast(observed,lib+genotype~source,value.var="T_readable")
before_after[,factor:=percentile/rpkm_input]
relative <- log_change(before_after$factor,before_after$genotype=="mut")
print(before_after)
cat("Change introduced in May 2025",relative,"log2, relative factor",2^relative,"\n")
write_precise(may,file.path(out,"may_2025_shift.tsv"))
write_precise(before_after,file.path(out,"may_2025_factors.tsv"))
cat("Saved contributing totals and contrasts in",out,"\n")
