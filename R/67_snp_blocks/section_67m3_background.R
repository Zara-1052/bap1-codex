# 67_snp_blocks/section_67m3_background.R
# Is B6N ancestry specific to the Bap1 neighborhood, and does it vary by genotype?
# Unit    A library for rank tests or a pooled set of reads for chromosome-level summaries.
# Inputs  Released B6N sites by 10 Mb and library or full 67m outputs, 67b sample metadata.
# Outputs 67_snp_blocks/tables/b6n_{from_bins,group_means,rank_test,chromosomes,chr8}.tsv.
# From research/R run   Rscript 67_snp_blocks/section_67m3_background.R

source("shared/precision.R")
root <- Sys.getenv("SNP_SUBSTRAIN","../reviews/opus_audit/snp_blocks/results")
out <- Sys.getenv("SNP_ANALYSIS","67_snp_blocks/tables")
libraries <- read.delim("67_snp_blocks/tables/libraries.tsv")
bins <- read.delim(file.path(root,"b6n_private_sites_by_10mb.tsv.gz"))
profiles <- read.delim(file.path(root,"b6n_private_sites_by_library.tsv"))
data.table::setDTthreads(1L)
stopifnot(!anyDuplicated(bins[c("lib","chrom","bin")]),identical(profiles$lib,libraries$lib),
          identical(profiles$genotype,libraries$genotype),all(bins$lib %in% libraries$lib))
bins$genotype <- libraries$genotype[match(bins$lib,libraries$lib)]

# 1. Pool *capped* ALT and total counts across autosomes. Rounding
# each 10 Mb sum before division can slightly alter the proportion.
# Bound that effect by half the last displayed digit of each count.
# With fewer than ten observations, there was no down-weighting
# and the numerator must already be an integer.
auto <- subset(bins,chrom!="chrX")
stopifnot(all(auto$n==round(auto$n)),all(auto$n<10000L))
auto$max_error <- ifelse(auto$n<10 | auto$a==0,0,.5*10^(floor(log10(pmax(auto$a,1e-12)))-3))
pooled <- aggregate(cbind(a,n,max_error)~lib,auto,sum)
pooled$alt_frac <- pooled$a/pooled$n
pooled$low <- pmax(0,(pooled$a-pooled$max_error)/pooled$n)
pooled$high <- pmin(1,(pooled$a+pooled$max_error)/pooled$n)
pooled$genotype <- libraries$genotype[match(pooled$lib,libraries$lib)]
print(head(pooled))
write_precise(pooled,file.path(out,"b6n_from_bins.tsv"))

# 2. Each library contributes one fraction to the historical
# Mann–Whitney test. Several libraries can come from one animal.
# Comparison of profiles reconstructed from bins is a precision check.
fractions <- list(released_library=profiles,rounded_bins=pooled)
means <- tests <- list()
for (label in names(fractions)) {
  sample <- fractions[[label]]
  means[[label]] <- do.call(rbind,lapply(split(sample,sample$genotype),function(x) {
    data.frame(version=label,genotype=x$genotype[1],libraries=nrow(x),
      mean=mean(x$alt_frac),minimum=min(x$alt_frac),maximum=max(x$alt_frac))
  }))
  mutant <- sample$alt_frac[sample$genotype=="mut"]
  control <- sample$alt_frac[sample$genotype=="ctrl"]
  fit <- stats::wilcox.test(mutant,control,alternative="two.sided",exact=FALSE,correct=TRUE)
  tests[[label]] <- data.frame(version=label,n_mut=length(mutant),n_ctrl=length(control),
    statistic=unname(fit$statistic),p=fit$p.value)
}
print(do.call(rbind,means))
print(do.call(rbind,tests))
write_precise(do.call(rbind,means),file.path(out,"b6n_group_means.tsv"))
write_precise(do.call(rbind,tests),file.path(out,"b6n_rank_test.tsv"))

# 3. The reported chromosome range can be reconstructed by pooling
# capped observations separately in mutant and control libraries.
# Keep the developmental libraries, chrX and combined colony visible.
chromosomes <- aggregate(cbind(a,n)~chrom+genotype,bins,sum)
colony <- subset(bins,genotype %in% c("ctrl","mut"))
both <- aggregate(cbind(a,n)~chrom,colony,sum)
both$genotype <- "both"
chromosomes <- rbind(chromosomes,both)
chromosomes$fraction <- with(chromosomes,a/n)
x <- subset(chromosomes,chrom!="chrX" & genotype %in% c("ctrl","mut"))
print(x[c(which.min(x$fraction),which.max(x$fraction)),])
chr8 <- subset(bins,chrom=="chr8" & bin>=4 & bin<7)
linked <- aggregate(cbind(a,n)~genotype,chr8,sum)
linked$fraction <- with(linked,a/n)
print(linked)
write_precise(chromosomes,file.path(out,"b6n_chromosomes.tsv"))
write_precise(linked,file.path(out,"b6n_chr8.tsv"))
cat("Saved pooled and library-level B6N comparisons to",out,"\n")
