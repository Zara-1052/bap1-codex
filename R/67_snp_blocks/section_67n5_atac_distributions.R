# 67_snp_blocks/section_67n5_atac_distributions.R
# Are intermediate allele fractions unusually common in ATACmut1 by a second counting method?
# Unit    An autosomal Mb with at least 200 capped observations from the independent pileup.
# Inputs  67q independent genome-wide k6 sums from the retained or regenerated site-level branch.
# Outputs 67_snp_blocks/tables/{atac_mixture_windows.tsv.gz,atac_mixture_summary.tsv,atac_histogram.tsv}.
# From research/R run   Rscript 67_snp_blocks/section_67n5_atac_distributions.R

source("shared/precision.R")
out <- Sys.getenv("SNP_ANALYSIS","67_snp_blocks/tables")
path <- Sys.getenv("SNP_GENOME_SUMS","67_snp_blocks/genome/sums.tsv.gz")
fields <- c("lib","chrom","mb","a","nn","nq")
data.table::setDTthreads(1L)
genome <- data.table::fread(path,select=fields,data.table=FALSE)
ids <- c(paste0("ATACctrl",1:6),paste0("ATACmut",1:6))
edges <- c(0,.1,.2,.3,.4,.5,.6,.7,.8,.9,1,1.2,1.5,1.8,2.5)

# 1. Each site enters with at most 20 observations. The expected
# ALT fraction in a heterozygote is half of k/11 for k classical
# strains carrying the ALT. nq is the sum of depth times k/11.
d <- subset(genome,lib %in% ids & chrom!="chrX")
d <- d[order(match(d$lib,ids),d$chrom,d$mb,method="radix"),]
stopifnot(!anyDuplicated(d[c("lib","chrom","mb")]),all(d$nq>0))
d$r <- with(d,(a/nn)/(.5*nq/nn))
d$measured <- d$nn>=200
d$category <- cut(d$r,c(0,.1,.7,1.4,Inf),right=FALSE,
                  labels=c("b6","intermediate","het","hom"))
# The historical histogram put every value over its last boundary
# at 2.49. Leave the continuous ratios intact for inspection.
d$bin <- findInterval(pmin(d$r,2.49),edges)
selected <- subset(d,measured)
print(with(selected,table(lib,category)))
write_precise(d,file.path(out,"atac_mixture_windows.tsv.gz"))

# 2. Intermediate as a proportion of measured windows is different
# from intermediate among non-B6 windows. Preserve both denominators.
by_library <- lapply(ids,function(id) {
  x <- selected[selected$lib==id,]
  histogram <- tabulate(x$bin,nbins=length(edges)-1L)
  names(histogram) <- sprintf("r_%.1f",head(edges,-1L))
  data.frame(lib=id,windows=nrow(x),b6=sum(x$r<.1),intermediate_0p1_0p7=sum(x$r>=.1 & x$r<.7),
    het_0p7_1p4=sum(x$r>=.7 & x$r<1.4),hom_ge1p4=sum(x$r>=1.4),as.list(histogram),
    intermediate_share_of_nonB6=sum(x$r>=.1 & x$r<.7)/sum(x$r>=.1),check.names=FALSE)
})
summary <- do.call(rbind,by_library)
summary$intermediate_all <- with(summary,intermediate_0p1_0p7/windows)
print(summary[c("lib","windows","intermediate_all","intermediate_share_of_nonB6")])
write_precise(summary,file.path(out,"atac_mixture_summary.tsv"))
bins <- do.call(rbind,lapply(ids,function(id) data.frame(lib=id,left=head(edges,-1L),
  right=tail(edges,-1L),n=tabulate(selected$bin[selected$lib==id],nbins=length(edges)-1L))))
write_precise(bins,file.path(out,"atac_histogram.tsv"))
cat("ATACmut1 non-B6 ratios in",out,"\n")
print(round(sort(subset(selected,lib=="ATACmut1" & r>=.1)$r),2))
