# 74_tet_reads/matched_strata.R
# Align the observations from all channels on chromosome and P7
# stratum. Keep six separate columns when applying coverage weights.
source("74_tet_reads/paired_contrasts.R")

# Rows run from the lowest density and P7 stratum on chromosome 1
# to the highest stratum on chromosome 19. Empty cells are explicitly
# zero counts, without assigning any estimated level to an empty cell.
stratum_channels <- function(x) {
  row <- 64L*(match(x$chrom,chromosomes)-1L)+x$stratum+1L
  stopifnot(!anyNA(row),!anyDuplicated(row),all(x$stratum %in% 0:63))
  extract <- function(field) {
    result <- matrix(0,19L*64L,6L,dimnames=list(NULL,pc_channels))
    result[row, ] <- as.matrix(x[paste0(pc_channels,"_",field)])
    result
  }
  list(n=extract("n"),C=extract("c"),expected=extract("p"))
}

# Aggregate over the same nested bins for C, coverage and the
# expected P7 signal. Each chromosome retains its own denominator.
match_strata <- function(data,matching) {
  bands <- switch(matching,none=1L,density=4L,p7=64L)
  chr <- rep(1:19,each=bands)
  bin <- rep(seq_len(bands),19L)
  merge <- function(x) {
    if (bands==64L) return(x)
    rowsum(x,rep(seq_len(19L*bands),each=64L/bands),reorder=FALSE)
  }
  coverage <- merge(data$n)
  totals <- rowsum(coverage,bin,reorder=FALSE)
  common <- rowSums(totals>0)==6L
  if (!any(common)) return(NULL)

  # Normalize inverse counts across the six assays within a stratum.
  # This gives all assays the same mass. The factor of six in a
  # harmonic mean would cancel in both weighted estimates and n.
  inv <- matrix(0,nrow(totals),6L,dimnames=dimnames(totals))
  inv[common, ] <- 1/totals[common, ,drop=FALSE]
  scale <- Reduce(`+`,lapply(1:6,function(j) inv[,j]))
  w <- inv
  w[common, ] <- inv[common, ,drop=FALSE]/scale[common]
  mass <- colSums(totals*w)
  stopifnot(all(abs(mass/mass[1]-1)<1e-12))
  effective <- mass^2/colSums(totals*w^2)
  actual <- colSums(totals[common, ,drop=FALSE])

  # For a single shared stratum, each assay has one constant
  # weight. Its effective count is exactly the original number of
  # events. Use this identity before dropping fractional observations.
  raw_min <- min(effective)
  effective_min <- if (sum(common)==1L) min(actual) else raw_min
  weight <- w[bin, ,drop=FALSE]
  by_chromosome <- function(x) rowsum(x*weight,chr,reorder=FALSE)
  den <- by_chromosome(coverage)
  meta <- c(as.list(actual),list(n=as.integer(effective_min),blocks=sum(rowSums(den>0)==6L),
                                  retained_bins=sum(common)))
  list(total=den,unadjusted=by_chromosome(merge(data$C)),
       adjusted=by_chromosome(merge(data$C-data$expected)),meta=meta,
       raw_min=raw_min,effective_min=effective_min,effective=effective,
       bins=data.frame(bin=seq_len(bands)-1L,common,totals,
                   setNames(as.data.frame(w),paste0(pc_channels,"_weight"))))
}

# Apply fixed weights to resampled chromosomes. Missing measurements
# can make a single-chromosome example empty on some draws.
stratum_effect <- function(compared,draws,subtract_p7=FALSE) {
  num <- if (subtract_p7) compared$adjusted else compared$unadjusted
  denominator <- draws %*% compared$total
  denominator[denominator==0] <- NA_real_
  rates <- (draws %*% num)/denominator
  list(values=chemical_differences(rates),meta=compared$meta)
}

# One read policy, one definition of matching. Fit each group and
# window before contrasting them. The historical calculation differs
# only at integer conversion of the effective count.
matched_profiles <- function(panels,method,draws,comparisons,historical=FALSE) {
  direct <- residual <- list()
  support <- weights <- list()
  for (x in panels) {
    group <- x$group[1]
    window <- x$window[1]
    key <- paste(group,window)
    matching <- match_strata(stratum_channels(x),method)
    if (is.null(matching)) next
    if (historical) matching$meta$n <- as.integer(matching$raw_min)
    support[[key]] <- data.frame(group,window,match=method,matching$meta,
               computed=matching$raw_min,effective=matching$effective_min)
    weights[[key]] <- data.frame(group,window,match=method,matching$bins)
    direct[[group]][[window]] <- stratum_effect(matching,draws)
    residual[[group]][[window]] <- stratum_effect(matching,draws,TRUE)
  }
  signals <- dplyr::bind_rows(
     data.frame(support=paste0(method,"_none"),compare_panels(direct,comparisons)),
     data.frame(support=paste0(method,"_p7"),compare_panels(residual,comparisons)))
  list(effects=signals,support=dplyr::bind_rows(support),weights=dplyr::bind_rows(weights))
}
