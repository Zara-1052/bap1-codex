# 67_snp_blocks/section_67r3_haplotype_runs.R
# Did clusters of read mismatches suggest inherited segments before the explicit SNP analysis?
# Unit    One 1 Mb bin of one subsampled alignment or pooled genotype.
# Inputs  67r2 base-quality-filtered read-level mismatch counts.
# Outputs 67_snp_blocks/redteam/{haplotype_*,claim3_mismatch_by_mb.tsv.gz,mismatch_*}.
# From research/R run   Rscript 67_snp_blocks/section_67r3_haplotype_runs.R

source("shared/precision.R")
out <- "67_snp_blocks/redteam"
folder <- file.path(out,"mism")
totals <- read.delim(file.path(folder,"read_totals.tsv"))
ids <- sort(totals$lib,method="radix")
counts <- lapply(ids,function(lib) read.delim(file.path(folder,paste0(lib,".tsv"))))
data.table::setDTthreads(1L)
key <- counts[[1]][c("chrom","mb")]
stopifnot(all(vapply(counts,function(x) identical(x[c("chrom","mb")],key),TRUE)))
bases <- do.call(cbind,lapply(counts,"[[","bases"))
mismatch <- do.call(cbind,lapply(counts,"[[","mism"))
colnames(bases) <- colnames(mismatch) <- ids

# 1. Normalize for the different overall mismatch rates of these
# libraries. Estimate rates on autosomes and apply them to all windows.
autosome <- key$chrom!="chrX"
rate <- colSums(mismatch[autosome,])/colSums(bases[autosome,])
expectation <- sweep(bases,2,rate,"*")
ratio <- (mismatch+.5)/(expectation+.5)
ratio[bases<20000L] <- NA_real_
keep <- autosome & rowSums(!is.na(ratio))>0
regions <- which(keep)
regions <- regions[order(key$chrom[regions],key$mb[regions],method="radix")]
# The original pivot retained the global order of represented Mb levels.
level <- match(key$mb[regions],unique(key$mb[regions]))
regions <- regions[order(key$chrom[regions],level,method="radix")]
profile <- data.frame(key[regions,],ratio[regions,],check.names=FALSE)
write_precise(data.frame(lib=ids,rate=rate),file.path(out,"mismatch_rates.tsv"))
saveRDS(profile,file.path(out,"mismatch_ratios.rds"))
# Historical follow-ups read the two-decimal table.
published <- profile
published[ids] <- lapply(profile[ids],function(x) round(x*100)/100)
write_precise(published,file.path(out,"haplotype_oe_by_library.tsv.gz"))
print(head(profile[c("chrom","mb",ids[1:2])]))

# 2. Call runs with observed/expected ≥3 in at least two adjacent
# represented bins. Keep missing windows out of the median. Compare
# with a rule that also requires physical adjacency of the Mb positions.
run_table <- function(physical=FALSE) {
  blocks <- list()
  for (id in ids) for (chr in unique(profile$chrom)) {
    d <- profile[profile$chrom==chr,c("mb",id)]
    if (physical) d <- d[order(d$mb),]
    high <- !is.na(d[[id]]) & d[[id]]>=3
    start <- c(TRUE,diff(as.integer(high))!=0L | (physical & diff(d$mb)!=1L))
    for (index in split(which(high),cumsum(start)[high])) {
      if (length(index)<2L) next
      blocks[[length(blocks)+1L]] <- data.frame(lib=id,chrom=chr,start_mb=d$mb[index[1]],
        end_mb=tail(d$mb[index],1)+1L,n_mb=length(index),median_oe=median(d[[id]][index]))
    }
  }
  do.call(rbind,blocks)
}
runs <- run_table()
physical <- run_table(TRUE)
write_precise(runs,file.path(out,"haplotype_blocks_by_library.tsv"))
write_precise(physical,file.path(out,"haplotype_consecutive.tsv"))
cat(nrow(runs),"historical vs",nrow(physical),"physically consecutive runs\n")
summary <- do.call(rbind,lapply(split(runs,runs$chrom),function(r)
  data.frame(chrom=r$chrom[1],libs=length(unique(r$lib)),min_start=min(r$start_mb),
    max_end=max(r$end_mb),total_mb_max=max(tapply(r$n_mb,r$lib,sum)))))
print(summary)
write_precise(summary,file.path(out,"mismatch_chromosomes.tsv"))

# 3. Compare pooled genotypes. This uses +1 and a 50,000-base floor
# per arm. chrX is present in this comparison, unlike the per-library
# scan. Pool expected counts after using each library's own rate.
mut <- grepl("Mut",ids)
pair <- function(x) cbind(ctrl=rowSums(x[,!mut,drop=FALSE]),mut=rowSums(x[,mut,drop=FALSE]))
opportunities <- pair(bases)
substitutions <- pair(mismatch)
expected <- pair(expectation)
enough <- opportunities[,1]>50000 & opportunities[,2]>50000
oe <- (substitutions+1)/(expected+1)
excess <- (substitutions-expected)/opportunities*1000
both <- data.frame(key,mism_ctrl=substitutions[,1],mism_mut=substitutions[,2],
   exp_ctrl=expected[,1],exp_mut=expected[,2],bases_ctrl=opportunities[,1],bases_mut=opportunities[,2],
   log2_oe_mut_vs_ctrl=log2(oe[,2]/oe[,1]),excess_mut_per_kb=excess[,2],excess_ctrl_per_kb=excess[,1],
   diff_excess_per_kb=excess[,2]-excess[,1])
both <- both[enough,]
both <- both[order(both$chrom,both$mb,method="radix"),]
write_precise(both,file.path(out,"claim3_mismatch_by_mb.tsv.gz"))
auto <- subset(both,chrom!="chrX")
auto <- auto[order(auto$diff_excess_per_kb),]
write_precise(rbind(head(auto,10),tail(auto,15)),file.path(out,"mismatch_extremes.tsv"))
cat("SD of mismatch difference per kb",sd(auto$diff_excess_per_kb),"\n")

# 4. Inspect the original intervals. The group summary includes both
# endpoint megabases. The first region therefore stops just before 43 Mb.
targets <- data.frame(chrom=paste0("chr",c(8,8,8,8,14,7,2,4)),first=c(30,43,50,20,26,0,85,59),
                      last=c(42,49,60,29,36,30,92,62))
regional <- do.call(rbind,lapply(seq_len(nrow(targets)),function(i) {
  s <- targets[i,]
  d <- subset(both,chrom==s$chrom & mb>=s$first & mb<=s$last)
  data.frame(s,n=nrow(d),difference=mean(d$diff_excess_per_kb),mut=mean(d$excess_mut_per_kb),
             ctrl=mean(d$excess_ctrl_per_kb),log2_ratio=mean(d$log2_oe_mut_vs_ctrl))
}))
print(regional)
write_precise(regional,file.path(out,"mismatch_regions.tsv"))
target <- key$chrom=="chr8" & key$mb>=30 & key$mb<43
pooled <- colSums(mismatch[target,])/colSums(expectation[target,])
library_summary <- data.frame(lib=ids,pooled_chr8_30_43=pooled)
for (interval in list(c(8,30,43),c(8,64,72),c(14,85,100))) {
  i <- key$chrom==paste0("chr",interval[1]) & key$mb>=interval[2] & key$mb<interval[3]
  library_summary[[paste0("median_chr",paste(interval,collapse="_"))]] <- apply(ratio[i,],2,median,na.rm=TRUE)
}
write_precise(library_summary,file.path(out,"mismatch_bands.tsv"))
cat("Saved mismatch runs and genomic contrasts to",out,"\n")
