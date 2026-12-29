# 67_snp_blocks/section_67s_background_sites.R
# Which alleles in B6-like sequence distinguish H3K27me1 from other assays?
# Unit    A subsampled library and autosomal SNP, first within a 2 Mb region and then within a k6 Mb.
# Inputs  Full strain-specific 67o2 pileups, 67q independent k6 calls, 67b library labels.
# Outputs 67_snp_blocks/strain_from_sites/{me1_background,me1_strain}.tsv and background_bins.tsv.gz.
# From research/R run   Rscript 67_snp_blocks/section_67s_background_sites.R

source("shared/precision.R")
source("67_snp_blocks/pileup_sites.R")
base <- "67_snp_blocks"
input <- file.path(base,"pileup/full/counts")
genome <- Sys.getenv("SNP_SCAN_OUTPUT","67_snp_blocks/genome")
out <- file.path(base,"strain_from_sites")
bits <- review_order(read.delim(file.path(base,"mgp_files.tsv")))[1:11]
libraries <- subset(read.delim(file.path(base,"tables/libraries.tsv")),depth=="subsampled")
calls <- read.delim(file.path(genome,"historical/genome_window_calls.tsv.gz"))
if (!file.exists(file.path(input,"alignment_counts.tsv")))
  stop("Missing complete MGP positions. Use the surviving measurement totals in 67s2 and 67s3.")
data.table::setDTthreads(1L)
dir.create(out,showWarnings=FALSE)

# 1. All 11 classical strains must carry ALT. Keep the sites of
# a 2 Mb region with at least 15 observations and below 15% ALT.
# There is no per-site depth cap in this calculation.
shared_background <- function(d,id,genotype) {
  d$w <- (d$pos1-1L)%/%2000000L
  g <- aggregate(cbind(nalt,n)~chrom+w,d,sum)
  g <- subset(g,n>=15L)
  g$f <- g$nalt/g$n
  g$b6 <- g$f<.15
  selected <- subset(g,b6)
  k <- function(x) paste(x$chrom,x$w,sep=":")
  observed <- d[k(d) %in% k(selected),]
  contributing <- sort(observed$nalt[observed$nalt>0L],decreasing=TRUE)
  portion <- max(1L,ceiling(.01*length(contributing)))
  top_share <- sum(head(contributing,portion))/max(1,sum(contributing))
  details <- data.frame(lib=id,genotype,reads=sum(d$n),alt_frac_all=sum(d$nalt)/sum(d$n),
    windows=nrow(g),b6_windows=nrow(selected),b6win_reads=sum(observed$n),b6win_alt=sum(observed$nalt),
    b6win_alt_frac=sum(observed$nalt)/sum(observed$n),median_window_alt=median(g$f),
    distinct_alt_sites_b6win=length(contributing),max_alt_at_one_site=max(observed$nalt),
    top1pct_site_share_of_alt=top_share,other_base_rate=sum(d$noth)/sum(d$n+d$noth))
  list(summary=details,bins=data.frame(lib=id,g))
}

# 2. The strain-source comparison takes a different B6 mask from
# 67q at 1 Mb. Use all observations in that mask, including low
# individual site depths. Count each private-strain set separately.
background <- bins <- strain <- list()
for (i in seq_len(nrow(libraries))) {
  id <- libraries$lib[i]
  path <- paste0(id,".rds")
  shared <- readRDS(file.path(input,"shared11",path))
  shared <- subset(shared,chrom!="chrX" & n_classical==11 & !labN & !b6sub_alt)
  spectrum <- shared_background(shared,id,libraries$genotype[i])
  background[[id]] <- spectrum$summary
  bins[[id]] <- spectrum$bins
  print(spectrum$summary)

  candidate <- subset(calls,lib==id & call=="B6")
  eligible <- function(x) {
    rows <- paste(x$chrom,(x$pos1-1L)%/%1000000L)
    x[rows %in% paste(candidate$chrom,candidate$mb),]
  }
  individual <- readRDS(file.path(input,"private1",path))
  private <- eligible(subset(individual,chrom!="chrX" & n_classical==1 & !labN & !b6sub_alt))
  all_strains <- eligible(shared)
  rows <- lapply(names(bits),function(name) {
    d <- private[private$mask==bits[[name]],]
    data.frame(lib=id,sites=name,alt=sum(d$nalt),reads=sum(d$n))
  })
  rows[[12]] <- data.frame(lib=id,sites="shared11",alt=sum(all_strains$nalt),reads=sum(all_strains$n))
  strain[[id]] <- do.call(rbind,rows)
}
fractions <- do.call(rbind,strain)
fractions$alt_frac <- fractions$alt/fractions$reads
write_precise(do.call(rbind,background),file.path(out,"me1_background.tsv"))
write_precise(do.call(rbind,bins),file.path(out,"background_bins.tsv.gz"))
write_precise(fractions,file.path(out,"me1_strain.tsv"))
cat("Set SNP_STRAIN_COUNTS to",out,"in 67s2 and 67s3\n")
