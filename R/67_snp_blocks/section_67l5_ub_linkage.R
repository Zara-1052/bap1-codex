# 67_snp_blocks/section_67l5_ub_linkage.R
# Does mutant-control imbalance in non-B6 dosage follow the quiet-region H2AK119ub map?
# Unit    One 1 Mb bin with a measured mutant and control H2AK119ub library.
# Inputs  67h calls and 67r4 quiet-region map, at published and full precision.
# Outputs 67_snp_blocks/tables/{ub_map_vs_dosage,ub_map_members,ub_map_precision}.tsv.
# From research/R run   Rscript 67_snp_blocks/section_67l5_ub_linkage.R

source("shared/precision.R")
out <- Sys.getenv("SNP_ANALYSIS","67_snp_blocks/tables")
libraries <- read.delim("67_snp_blocks/tables/libraries.tsv")
dosage <- readRDS(file.path(out,"library_windows.rds"))
directory <- "67_snp_blocks/redteam"
released <- read.delim(file.path(directory,"claim3_mb_table.tsv.gz"))
unrounded <- read.delim(file.path(directory,"other_maps.tsv.gz"))
data.table::setDTthreads(1L)

# 1. Restrict the dose comparison to the same mark as the response.
# Calculate each library mean over available calls. The same library
# need not be measured in all windows.
ub <- subset(libraries,assay=="H2AK119ub")
M <- dosage$dose[,ub$lib[ub$genotype=="mut"],drop=FALSE]
C <- dosage$dose[,ub$lib[ub$genotype=="ctrl"],drop=FALSE]
difference <- data.frame(dosage$keys,mutants=rowSums(!is.na(M)),controls=rowSums(!is.na(C)),
  dose_mut_minus_ctrl=rowMeans(M,na.rm=TRUE)-rowMeans(C,na.rm=TRUE))
key <- c("chrom","mb")
stopifnot(!anyDuplicated(released[key]),identical(released[key],unrounded[key]),!anyDuplicated(difference[key]))
maps <- released[c(key,"ub")]
maps$unrounded <- unrounded$ub
joint <- merge(maps,difference,by=key,all.x=TRUE)
joint$both <- with(joint,is.finite(ub) & is.finite(dose_mut_minus_ctrl))
joint$large <- with(joint,both & abs(dose_mut_minus_ctrl)>=.5)
print(with(joint,table(both,large)))
write_precise(joint,file.path(out,"ub_map_members.tsv"))

# 2. Rank ties use average ranks. The original Spearman test used
# a two-sided Student approximation for the correlation coefficient.
# Compare the map means at large dosage differences in either direction.
compare_map <- function(signal,delta) {
  rho <- stats::cor(signal,delta,method="spearman")
  df <- length(signal)-2L
  p <- 2*stats::pt(-abs(rho)*sqrt(df/((1+rho)*(1-rho))),df)
  large <- abs(delta)>=.5
  data.frame(n_mb=length(delta),spearman_rho=rho,p,n_mb_absdiff_ge_half=sum(large),
    mean_map_where_mut_more=mean(signal[large & delta>0]),
    mean_map_where_ctrl_more=mean(signal[large & delta<0]),sd_map_all=sd(signal))
}
measured <- subset(joint,both)
published <- compare_map(measured$ub,measured$dose_mut_minus_ctrl)
full <- compare_map(measured$unrounded,measured$dose_mut_minus_ctrl)
changes <- data.frame(precision=c("four significant digits","unrounded"),rbind(published,full))
print(changes)
write_precise(published,file.path(out,"ub_map_vs_dosage.tsv"))
write_precise(changes,file.path(out,"ub_map_precision.tsv"))
cat("Saved the contributing bins and map summaries to",out,"\n")
