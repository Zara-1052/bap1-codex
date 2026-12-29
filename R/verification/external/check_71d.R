# Rscript verification/external/check_71d.R
# Read stored, independently prepared NPZ arrays. Recreate every
# support flag and the original int8 draws in their original order.
# The split parquet comparison in check_71e.R is the check against
# the *stored effects* of those choices. No original fold file survived.
source("verification/core/compare.R")
source("shared/precision.R")
source("71_purkinje_sites/region_means.R")
data.table::setDTthreads(1L)
work <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained")
samples <- read_tsv("../manifests/evoc_samples.tsv")
key <- pc_libraries()
stopifnot(identical(key$sample_id,samples$sample_id))
check_chr <- function(number) {
  chr <- paste0("chr",number)
  np <- reticulate::import("numpy",convert=FALSE)
  z <- pc_support(chr)
  x <- read_npz(file.path(work,"tet_reference",paste0(chr,".npz")))
  lab <- read_npz(file.path(work,"cg",paste0(chr,".npz")),c("pos","sample_id","rates"))
  stopifnot(identical(as.character(lab$sample_id),key$sample_id),all(x$p==lab$pos))
  any_lab <- rowSums(lab$rates[,,1L]>=0L)==16
  raw <- x$raw
  full <- matrix(rowSums(matrix(is.finite(raw[,,,1]),2*nrow(z)))==4L,ncol=2L)
  later <- matrix(rowSums(matrix(is.finite(raw[,,2:4,1]),2*nrow(z)))==3L,ncol=2L)
  common <- rowSums(full)>0 & any_lab
  strict <- rowSums(full)==2L & any_lab
  ref <- data.frame(pos=x$p,plus=full[,1],minus=full[,2],lab=any_lab,later_plus=later[,1],
              later_minus=later[,2],common,strict,pc_only=rowSums(later)>0)
  rng <- np$random$default_rng(7100L+number)
  ref$fold <- NA_integer_
  ref$fold[common] <- array_from_file(rng$integers(0L,2L,as.integer(sum(common)),dtype="i1"))
  cat(chr,sum(common),"common positions checked\n")
  compare_tables(z,ref,chr)
}
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
parts <- parallel::mclapply(1:19,check_chr,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(parts,is.data.frame,TRUE))
if (length(bad)) stop(bad[1]," ",parts[[bad[1]]])
save_comparison(do.call(rbind,parts),"verification/external/71d.tsv")
