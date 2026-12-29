# 85_region_review/proportional_response.R
# A single response with constant loadings predicts a proportional
# relationship between the two columns of a cross-correlation matrix.
source("85_region_review/regional_measurements.R")
check_pairs <- data.frame(
  first=c("emseq_CAC","emseq_CAC","emseq_CAC","adult_ub_raw","adult_ub_raw","wgbs_CAC",
          "wgbs_CAC_without3139","emseq_CAC_without3139","emseq_CC"),
  second=c("P13_change","adult_change","cov_change","P13_change","cov_change",
           "P13_change","P13_change","P13_change","P13_change"))
input_pairs <- unique(c(t(check_pairs)))
# The numerical sensitivity changes only the established ties from
# 85r07. The two genotype PC1 difference columns stay unaltered.
remove_artificial_signs <- function(x) {
  ties <- read_review("ties")
  key <- function(d) sprintf("%s:%d-%d",d$chrom,d$start,d$end)
  j <- match(key(x),key(ties))
  stopifnot(!anyNA(j))
  for (k in c("cov_change","adult_meanpc","P13_meanpc")) x[[k]] <- ties[[k]][j]
  x$cov_act <- x$cov_mean*x$cov_change
  x
}
baseline_band <- function(x,who) {
  total <- x[[paste0(who,"_T_ctrl")]]
  share <- x[[paste0(who,"_share_ctrl")]]
  total>=80 & total<=90 & share>=5 & share<=15
}
# From a cross-product with a leading column of ones, recover the
# centered sums and then the scale-free correlations.
correlation_matrix <- function(gram) {
  centered <- gram[-1L,-1L]-tcrossprod(gram[-1L,1])/gram[1,1]
  scale <- sqrt(diag(centered))
  stopifnot(all(scale>0))
  centered/tcrossprod(scale)
}
cross_terms <- function(r,i,j) {
  m <- r[i,j]
  c(r1_total=m[1,1],r1_second=m[1,2],r2_total=m[2,1],r2_second=m[2,2],
    det=m[1,1]*m[2,2]-m[1,2]*m[2,1])
}
# Estimate each 2-by-2 contrast for the pooled data, each individual
# chromosome and the remainder after removing it.
check_proportions <- function(data,label,sex) {
  cols <- c(input_pairs,paste0(sex,"_",c("T","share","H","M")))
  x <- as.matrix(data[cols])
  stopifnot(all(is.finite(x)))
  m <- cbind(one=1,x)
  blocks <- lapply(autosomes,function(chr) crossprod(m[data$chrom==chr,,drop=FALSE]))
  total <- Reduce("+",blocks)
  r <- correlation_matrix(total)
  stopifnot(max(abs(r-cor(x)))<1e-10)
  omitted <- lapply(blocks,function(a) correlation_matrix(total-a))
  separate <- lapply(blocks,correlation_matrix)
  sizes <- vapply(blocks,function(a) a[1,1],0)
  main <- details <- list()
  for (k in seq_len(nrow(check_pairs))) for (second in c("share","H","M")) {
    i <- unname(unlist(check_pairs[k, ]))
    j <- paste0(sex,"_",c("T",second))
    point <- cross_terms(r,i,j)
    jack <- vapply(omitted,function(q) cross_terms(q,i,j)[["det"]],0)
    local <- vapply(separate,function(q) cross_terms(q,i,j)[["det"]],0)
    half <- qt(.975,18)*sqrt(18*mean((jack-mean(jack))^2))
    id <- data.frame(population=label,female_CG=sex,predictor1=i[1],predictor2=i[2],
                     second_outcome=second,bins=nrow(data))
    key <- paste(k,second)
    main[[key]] <- data.frame(id,as.list(point),genome_lo=point[["det"]]-half,
                              genome_hi=point[["det"]]+half,positive_chrom=sum(local>0),
                              min_chrom=min(local),max_chrom=max(local))
    details[[key]] <- data.frame(id,chrom=autosomes,n_chrom=sizes,other_chrom_det=jack,this_chrom_det=local)
  }
  list(estimates=dplyr::bind_rows(main),detail=dplyr::bind_rows(details))
}
