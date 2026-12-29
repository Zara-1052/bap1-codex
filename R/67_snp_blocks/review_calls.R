# 67_snp_blocks/review_calls.R
# Read the site-level columns used after the reference/alternate join.
# Supply a folder containing one 67o2 result per library. The selected
# columns describe the same set of allele observations across analyses.
review_sites <- function(folder,ids) {
  fields <- c("lib","chrom","pos1","mask","n_classical","b6sub_alt","labN","nref","nalt","noth","n")
  blocks <- lapply(ids,function(id) {
    x <- readRDS(file.path(folder,paste0(id,".rds")))
    stopifnot(all(x$lib==id),!anyDuplicated(x[c("chrom","pos1")]))
    x[fields]
  })
  as.data.frame(data.table::rbindlist(blocks))
}

# Cap the number of REF+ALT observations per library and site.
# The heterozygous expectation weights k/11 by *capped* depth.
capped_sites <- function(sites,cap=20) {
  scale <- pmin(1,cap/pmax(1,sites$n))
  sites$a <- sites$nalt*scale
  sites$nn <- sites$n*scale
  sites$nq <- sites$nn*sites$n_classical/11
  sites$mb <- (sites$pos1-1L)%/%1000000L
  sites
}

# Use a 1-based position for the original SNP. Exclude B6 substrain
# ALT calls, choose k and preserve uncapped totals alongside the
# normalized depths. A window with no REF+ALT support has no row.
review_sums <- function(sites,k) {
  keep <- with(sites,n_classical>=k & !b6sub_alt & !labN & n>0L)
  d <- data.table::as.data.table(capped_sites(sites[keep,]))
  x <- d[,.(a=sum(a),nn=sum(nn),nq=sum(nq),nalt=sum(nalt),n=sum(n)),by=.(lib,chrom,mb)]
  data.table::setorder(x,lib,chrom,mb)
  as.data.frame(x)
}

# Turn 67h's putative animals into a lookup with exactly one row per
# library. Linked samples share the animal label but keep their own
# measurement and assay identity until the depth comparison.
animal_labels <- function(libraries,animals) {
  entries <- strsplit(animals$libraries,",",fixed=TRUE)
  lib <- unlist(entries)
  index <- rep(seq_len(nrow(animals)),lengths(entries))
  j <- match(libraries$lib,lib)
  stopifnot(!anyNA(j),!anyDuplicated(lib),setequal(libraries$lib,lib),
            all(libraries$genotype==animals$genotype[index[j]]))
  data.frame(lib=libraries$lib,genotype=libraries$genotype,animal=animals$animal[index[j]])
}

# The k6 classifier compares observed and expected fractions. The s11
# classifier uses the raw ALT fraction. The shared site depth criterion
# is identical. In both rules a value on the upper cutoff is a carrier.
review_dosage <- function(x,definition="k6") {
  x$alt_frac <- x$a/x$nn
  x$het_expect <- .5*x$nq/x$nn
  x$r <- x$alt_frac/x$het_expect
  if (definition=="k6") {
    call <- ifelse(x$r>=.4,"carrier",ifelse(x$r<.15,"B6","ambiguous"))
  } else {
    call <- ifelse(x$alt_frac>=.15,"carrier",ifelse(x$alt_frac<.05,"B6","ambiguous"))
  }
  x$call <- ifelse(x$nn<20,"unmeasured",call)
  x
}

# Pandas sorts decreasing numeric values by reversing the original
# sequence, applying the NumPy quicksort and reversing the indices.
# Use its permutation for tied depths. Eligibility and all assignment
# decisions remain explicit in R. The order can matter for related
# libraries at exactly the same depth.
decreasing_depth <- function(depth) {
  stopifnot(all(is.finite(depth)))
  if (length(depth)<2L) return(seq_along(depth))
  np <- reticulate::import("numpy",convert=FALSE)
  index <- reticulate::py_to_r(np$argsort(rev(as.numeric(depth)),kind="quicksort"))
  length(depth)-rev(as.integer(index))
}
# Return the measured library rows, annotating the first deepest
# representative of each animal. The group is one specified segment.
choose_library <- function(x,depth="nn") {
  use <- x$genotype %in% c("mut","ctrl") & x$call!="unmeasured"
  d <- x[use,,drop=FALSE]
  d <- d[decreasing_depth(d[[depth]]),,drop=FALSE]
  d$chosen <- !duplicated(d$animal)
  d$tied <- duplicated(d[c("animal",depth)]) | duplicated(d[c("animal",depth)],fromLast=TRUE)
  d
}

# Return both conventions for ambiguous animals. These are two-sided
# Fisher tests with genotype as the row and carrier status as the column.
test_library_choice <- function(d) {
  m <- subset(d,chosen & genotype=="mut")
  c <- subset(d,chosen & genotype=="ctrl")
  counts <- function(z) c(sum(z$call=="carrier"),sum(z$call=="B6"),sum(z$call=="ambiguous"))
  a <- counts(m)
  b <- counts(c)
  fisher <- function(ambiguous) {
    t <- rbind(c(a[1],a[2]+ambiguous*a[3]),c(b[1],b[2]+ambiguous*b[3]))
    if (any(rowSums(t)==0)) return(NA_real_)
    fisher.test(t,alternative="two.sided")$p.value
  }
  labels <- function(x) paste(x,collapse=",")
  data.frame(mut_carrier=a[1],mut_B6=a[2],mut_ambig=a[3],
    mut_ambig_libs=labels(m$lib[m$call=="ambiguous"]),ctrl_carrier=b[1],ctrl_B6=b[2],ctrl_ambig=b[3],
    ctrl_ambig_libs=labels(c$lib[c$call=="ambiguous"]),mut_B6_libs=labels(m$lib[m$call=="B6"]),
    ctrl_carrier_libs=labels(c$lib[c$call=="carrier"]),fisher_p_ambig_as_noncarrier=fisher(TRUE),
    fisher_p_ambig_dropped=fisher(FALSE))
}
