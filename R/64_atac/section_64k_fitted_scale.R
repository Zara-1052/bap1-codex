# 64_atac/section_64k_fitted_scale.R
# Which effective library scale best reconstructs group concentrations in the ATAC report?
# Unit    One full-width tested region with positive counts in all 12 libraries.
# Inputs  64a index denominators, 64b report, 64g BAM counts and library sizes.
# Outputs 64_atac/tables/{v7_fitted_sizefactors,scale_precision,scale_diagnostics,scale_offsets}.tsv
#         and residual_{reads,frags}.tsv.gz with eligible rows.
# From research/R in mariner_env run   Rscript 64_atac/section_64k_fitted_scale.R

source("shared/precision.R")
source("shared/formats.R")
out <- "64_atac/tables"
samples <- read.delim(file.path(out,"libraries.tsv"))
counts <- readRDS(file.path(out,"alignment_matrices.rds"))
run <- subset(read.delim(file.path(out,"runs.tsv")),run=="full")
idx <- read.delim(file.path(out,"idxstats_mapped.tsv"))
sizes <- read.delim(file.path(out,"libsizes.tsv"))
data.table::setDTthreads(1L)
np <- reticulate::import("numpy",convert=FALSE)
solver <- reticulate::import("scipy.optimize",convert=FALSE)
reader <- reticulate::import("pandas",convert=FALSE)
# Preserve the original decimal parser before the numerical Jacobian
# is formed. R supplies the support, objective and synthesis.
lab <- reticulate::py_to_r(reader$read_table(run$source,usecols=as.list(c("Conc_ctrl","Conc_mut"))))
stopifnot(identical(samples$library,idx$library),identical(idx$library,sizes$library),
          identical(colnames(counts$reads),samples$library),nrow(lab)==nrow(counts$reads))

# 1. The regression predicts two log2 concentrations per peak. Use
# the original order of the six double-precision additions within
# each group. A common scaling constant is estimable here, since
# the target is an absolute concentration, not a difference.
mean_six <- function(x) (x[,1]+x[,2]+x[,3]+x[,4]+x[,5]+x[,6])/6
fit_scale <- function(M) {
  ok <- with(lab,Conc_ctrl>4 & Conc_mut>4) & rowSums(M>0)==ncol(M)
  x <- M[ok,,drop=FALSE]
  target <- c(lab$Conc_ctrl[ok],lab$Conc_mut[ok])
  residuals <- function(logs) {
    size <- as.numeric(reticulate::py_to_r(np$exp(logs)))
    normalized <- sweep(x,2L,size,"/")
    means <- c(mean_six(normalized[,1:6]),mean_six(normalized[,7:12]))
    as.numeric(reticulate::py_to_r(np$log2(means)))-target
  }
  # Original Levenberg–Marquardt numerical solver, initialized with
  # log size = 0 for each library. Both residual groups carry equal weight.
  fit <- solver$least_squares(residuals,np$zeros(12L),method="lm")
  if (!reticulate::py_to_r(fit$success)) stop(reticulate::py_to_r(fit$message))
  s <- as.numeric(reticulate::py_to_r(np$exp(fit$x)))
  r <- residuals(fit$x)
  list(size=s,errors=data.frame(rid=which(ok)-1L,ctrl=head(r,nrow(x)),mut=tail(r,nrow(x))),
       diagnostics=data.frame(peaks=sum(ok),rms=sqrt(mean(r^2)),median_abs=median(abs(r)),
                              mean_factor=mean(s)))
}
fits <- list(reads=fit_scale(counts$reads),frags=fit_scale(counts$frags))
diagnostics <- do.call(rbind,lapply(fits,"[[","diagnostics"))
print(diagnostics)
for (mode in names(fits))
   write_precise(fits[[mode]]$errors,file.path(out,paste0("residual_",mode,".tsv.gz")))
write_precise(data.frame(mode=rownames(diagnostics),diagnostics),file.path(out,"scale_diagnostics.tsv"))

# 2. The original analysis considered a mixed definition by date.
# It is a hypothesis about missing BAMs, given the previous sample
# sheet. All direct measurements below use the 251126 realignments.
guess <- ifelse(samples$date==250310,sizes$reads_q15_all,sizes$reads_q15_proper_all)
relative <- function(x) x/mean(x)
estimate <- data.frame(library=samples$library,s_fit_reads=fits$reads$size,s_fit_frags=fits$frags$size,
    rel_idxstats_mapped=relative(idx$mapped),rel_q15_all=relative(sizes$reads_q15_all),
    rel_q15_proper=relative(sizes$reads_q15_proper_all),rel_as_run_guess=relative(guess))
differences <- as.data.frame(lapply(estimate[4:7],function(x) log2(relative(estimate$s_fit_reads)/x)))
differences$read_over_frag <- log2(estimate$s_fit_reads/estimate$s_fit_frags)
print(apply(abs(differences),2,max))
print(mean(differences$read_over_frag))
write_precise(data.frame(library=estimate$library,differences),file.path(out,"scale_offsets.tsv"))
write_precise(estimate,file.path(out,"scale_precision.tsv"))

# 3. The following source fit read five decimal places. Keep that
# boundary explicit beside the full-precision values.
published <- estimate
published[-1] <- lapply(estimate[-1],function(x) as.numeric(sprintf("%.5f",x)))
write_precise(published,file.path(out,"v7_fitted_sizefactors.tsv"))
cat("Saved fitted and candidate scales in",out,"\n")
