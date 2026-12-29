# 29_raw/summit_fragments.R
# Fixed windows share the same library roster and midpoint counts.
# Each denominator is the autosomal fragment total for the same
# library and filtering rule, including fragments outside peaks.
source("29_joint/relative_acquisition.R")
source("29_coding/fragment_counts.R")
source("29_coding/block_measurements.R")
source("29_polycomb/event_rates.R")
raw_root <- "29_raw/tables"
annotation_path <- Sys.getenv("BAP1_EVENT_ANNOTATIONS","29_contacts/tables/events_all_annotations.tsv.gz")
ring_simple <- c("Fold","ub_c","ac_c","ac_d","lnref","lntss","e_me3_c","atac_c")
ring_context <- c(ring_simple,"pc_c","k36me2_c","k27me1_c","z_c","ub_d","gc")
normalise_weights <- function(v) {
  stopifnot(all(is.finite(v)),min(v)>=0,sum(v)>0)
  as.numeric(v)/sum(v)
}
# A paired test needs both genotypes at the same assigned numbers.
# 29c09 identifies seven usable H3K4me3 libraries. That panel can
# provide counts but cannot be fed to the historical paired model.
fragment_panel <- function(mark,d,paired=TRUE) {
  key <- fread(file.path(study_tables,"libraries.tsv"),na.strings="NA")[assay==mark][order(condition,rep)]
  depth_table <- if (mark=="ub") file.path(study_tables,"extension") else study_tables
  depth <- fread(file.path(depth_table,paste0("fragment_depth_",mark,".tsv")),na.strings="NA")
  stopifnot(identical(key$key,depth$key),!anyDuplicated(key$key))
  if (paired && !identical(key[condition=="ctrl",rep],key[condition=="mut",rep])) {
    print(key[,.(key,condition,rep)])
    stop("Incomplete pair roster for ",mark)
  }
  queries <- fread(file.path(study_tables,"count_sites.tsv.gz"))
  rows <- match(d$landmark,queries$landmark)
  if (anyNA(rows)) stop("Missing raw count at ",d$landmark[which(is.na(rows))[1L]])
  stopifnot(!anyDuplicated(queries$landmark),all(queries$center[rows]==d$center),
            all(queries$chrom[rows]==d$chrom))
  values <- lapply(key$key,function(k) {
    a <- readRDS(file.path(study_tables,"counts",paste0(k,".rds")))
    stopifnot(identical(a$sample$key,k),identical(a$sample$sha256,key$sha256[match(k,key$key)]),
              all(a$depths==as.numeric(depth[match(k,key),..modes])))
    a$values$sites[rows,,drop=FALSE]
  })
  counts <- lapply(colnames(values[[1L]]),function(field) {
    x <- do.call(cbind,lapply(values,function(y)y[,field]))
    dimnames(x) <- list(d$landmark,key$key)
    x
  })
  names(counts) <- colnames(values[[1L]])
  list(key=key,depth=depth,counts=counts,wide_clean=queries$wide_clean[rows])
}
# Raw material in the 20,001 bp window includes the central 4,001
# bases. Remove the latter before applying the site-level clean mask.
window_counts <- function(panel,mode,region) {
  if (region=="flank") {
    stopifnot(mode!="overlap")
    raw <- panel$counts[[paste0(mode,"_wide")]]-panel$counts[[paste0(mode,"_local")]]
  } else raw <- panel$counts[[paste0(mode,"_",region)]]
  depth <- panel$depth[[mode]]
  stopifnot(!is.null(raw),all(raw>=0),all(depth>0))
  list(raw=raw,cpm=sweep(raw,2L,depth,"/")*1e6)
}
# Compare mutant minus control. A one-pair legacy batch has a
# difference but cannot contribute an estimated variance.
paired_or_welch <- function(v,paired=TRUE) {
  n <- length(v)%/%2L
  stopifnot(2L*n==length(v),n>=1L)
  c0 <- v[seq_len(n)]
  m <- v[seq_len(n)+n]
  if (n==1L) return(data.table(estimate=as.numeric(m-c0),low=NA_real_,high=NA_real_))
  if (paired) {
    estimate <- mean(m-c0)
    se <- sd(m-c0)/sqrt(n)
    df <- n-1L
  } else {
    estimate <- mean(m)-mean(c0)
    a <- var(m)/n
    b <- var(c0)/n
    se <- sqrt(a+b)
    df <- (a+b)^2/((a^2+b^2)/(n-1L))
  }
  radius <- se*qt(.975,df)
  data.table(estimate=estimate,low=estimate-radius,high=estimate+radius)
}
