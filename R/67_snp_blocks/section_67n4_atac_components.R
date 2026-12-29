# 67_snp_blocks/section_67n4_atac_components.R
# Can a nonnegative mixture of other genetic profiles identify contributors to ATACmut1?
# Unit    One measured autosomal Mb across all full-depth DNA libraries.
# Inputs  67b labels and the four-significant-digit shared-site fractions from the original window table.
# Outputs 67_snp_blocks/tables/{atac_mixture_nnls,atac_weights,atac_window_eligibility}.tsv
#         and atac_design.rds with the full matrix and fitted values.
# From research/R in mariner_env run   Rscript 67_snp_blocks/section_67n4_atac_components.R

source("shared/precision.R")
out <- Sys.getenv("SNP_ANALYSIS","67_snp_blocks/tables")
path <- Sys.getenv("SNP_DEPTHS","../reviews/opus_audit/snp_blocks/results/windows.tsv.gz")
fields <- c("lib","chrom","mb","shared_site_reads","shared_site_alt_frac")
data.table::setDTthreads(1L)
x <- data.table::fread(path,select=fields,data.table=FALSE,na.strings=c("","NA"))
libraries <- read.delim("67_snp_blocks/tables/libraries.tsv")
dna <- subset(libraries,depth=="full" & assay!="RNA")$lib
windows <- subset(x,chrom!="chrX" & lib %in% dna)
stopifnot(identical(dna,unique(windows$lib)),!anyDuplicated(windows[c("chrom","mb","lib")]))

# 1. All targets share one eligibility set. Discard an Mb if even one
# candidate fails the 100-read floor. Explicit NA positions keep
# absent Mb separate from a measured ALT fraction of zero.
coordinates <- unique(windows[c("chrom","mb")])
coordinates <- coordinates[order(coordinates$chrom,coordinates$mb,method="radix"),]
key <- function(x) paste(x$chrom,x$mb,sep=":")
i <- match(key(windows),key(coordinates))
j <- match(windows$lib,dna)
matrix_for <- function(z) {
  m <- matrix(NA_real_,nrow(coordinates),length(dna),dimnames=list(key(coordinates),dna))
  m[cbind(i,j)] <- z
  m
}
reads <- matrix_for(windows$shared_site_reads)
fractions <- matrix_for(windows$shared_site_alt_frac)
eligible <- rowSums(!is.na(reads) & reads>=100L)==length(dna)
A <- fractions[eligible,,drop=FALSE]
stopifnot(all(is.finite(A)))
print(table(eligible))
write_precise(data.frame(coordinates,eligible,reads),file.path(out,"atac_window_eligibility.tsv"))

# 2. The objective is ||y - Xw||² with nonnegative coefficients.
# Leave out the target column, fit no intercept and impose no sum
# constraint. A relative's genotype can resemble several candidates.
fit_dna <- function(target) {
  candidates <- setdiff(dna,target)
  y <- A[,target]
  X <- A[,candidates,drop=FALSE]
  if (qr(X)$rank!=ncol(X)) stop("Dependent candidate profiles for ",target)
  fit <- quadprog::solve.QP(crossprod(X),as.numeric(crossprod(X,y)),
                             diag(ncol(X)),rep(0,ncol(X)))
  w <- pmax(0,fit$solution)
  estimate <- as.numeric(X %*% w)
  residual <- y-estimate
  gradient <- as.numeric(crossprod(X,-residual))
  if (any(gradient< -1e-9) || max(abs(gradient*w))>1e-9) stop("Invalid nonnegative optimum for ",target)
  score <- 1-sum(residual^2)/sum((y-mean(y))^2)
  top <- head(order(-w),4L)
  leaders <- paste(sprintf("%s:%.2f",candidates[top],w[top]),collapse=";")
  weights <- data.frame(target,candidate=candidates,weight=w,gradient)
  summary <- data.frame(target,windows=nrow(X),r2=score,sum_weights=sum(w),
                         top_weights=leaders,n_weights_ge_0p1=sum(w>=.1))
  list(weights=weights,summary=summary,predicted=estimate)
}
example <- fit_dna("ATACmut1")
print(subset(example$weights,weight>.05))
print(example$summary)

# 3. Ask how unusual that decomposition is by placing every ATAC
# library in turn. A high fit alone cannot identify an animal.
targets <- dna[startsWith(dna,"ATAC")]
fits <- setNames(lapply(targets,fit_dna),targets)
summary <- do.call(rbind,lapply(fits,"[[","summary"))
weights <- do.call(rbind,lapply(fits,"[[","weights"))
predicted <- do.call(cbind,lapply(fits,"[[","predicted"))
print(summary)
write_precise(summary,file.path(out,"atac_mixture_nnls.tsv"))
write_precise(weights,file.path(out,"atac_weights.tsv"))
saveRDS(list(dose=A,predicted=predicted),file.path(out,"atac_design.rds"))
cat("The fitted sums are unconstrained. Saved design, weights and predictions to",out,"\n")
