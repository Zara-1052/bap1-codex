# 29_reference/reference_alignment.R
# Map each developmental assignment back to its immutable assay row.
source("29_reference/chip_sources.R")
source("29_polycomb/active_loci.R")
source("shared/decimal_input.R")
book_root <- "11_workbooks/tables"
te_file <- "10_rna/tables/adult_te_age_sex_adjusted_genes.tsv"
read_genes <- function(path) as.data.table(tsv_decimal(path))
unique_symbols <- function(genes) genes[!duplicated(gene_symbol) & !duplicated(gene_symbol,fromLast=TRUE)]
te_by_id <- function() {
  genes <- read_genes(te_file)[biotype=="protein_coding" & chrom %in% autos]
  genes[!duplicated(gene_id_unversioned) & !duplicated(gene_id_unversioned,fromLast=TRUE)]
}
add_public_me3 <- function(sites,external) {
  i <- match(sites$landmark,external$landmark)
  if (anyNA(i)) stop("Missing public-site record at ",sites$landmark[which(is.na(i))[1L]])
  stopifnot(!anyDuplicated(external$landmark),all(sites$chrom==external$chrom[i]),
            all(sites$center==external$center[i]))
  fields <- grep("^P|^clean(5|F)$",names(external),value=TRUE)
  stopifnot(!length(intersect(names(sites),fields)))
  d <- cbind(sites,external[i,..fields])
  for (ages in list(c("P7","P21"),c("P12","P21"),c("P7","P12"))) {
    for (name in c("IP","L","range","range_pair","IP_range","flank")) {
      change <- d[[paste(ages[2],name,sep="_")]]-d[[paste(ages[1],name,sep="_")]]
      d[,(paste0(ages[2],"m",ages[1],"_",name)):=change]
    }
  }
  d
}

# Re-rank the remaining observations at every chromosome omission.
# On the Fisher z scale, jackknife variance is (k-1) times the mean
# squared deviation over k deletions. A sparse or perfect association
# has no interval. The caller decides which pairs share a finite value.
rank_interval <- function(x,y,chrom,jackknife=TRUE) {
  chromosomes <- sort(unique(chrom),method="radix")
  k <- length(chromosomes)
  result <- data.table(n=length(x),rho=NA_real_,low=NA_real_,high=NA_real_,nchrom=k)
  if (length(x)<3L || anyNA(x) || anyNA(y) || sd(x)==0 || sd(y)==0) return(result)
  rho <- cor(x,y,method="spearman")
  result$rho <- rho
  if (!jackknife || k<=3L || abs(rho)>=1-1e-7) return(result)
  leave <- vapply(chromosomes,function(chr) {
    take <- chrom!=chr
    suppressWarnings(cor(x[take],y[take],method="spearman"))
  },0)
  if (all(is.finite(leave)) && all(abs(leave)<1)) {
    z <- atanh(leave)
    se <- sqrt((k-1)*mean((z-mean(z))^2))
    limits <- tanh(atanh(rho)+c(-1,1)*se*qt(.975,k-1L))
    result$low <- limits[1L]
    result$high <- limits[2L]
  }
  result
}
