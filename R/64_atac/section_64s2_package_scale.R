# 64_atac/section_64s2_package_scale.R
# Which normalization and shrinkage settings can be recovered from installed DiffBind?
# Unit    A package default or one measured ATAC library.
# Inputs  Installed DiffBind namespace, a package configuration and 64g full BAM totals.
# Outputs 64_atac/tables/{diffbind_evidence,diffbind_effective_sizes}.tsv,
#         package_defaults.rds and the source locations printed to the console.
# From research/R in R_env run   Rscript 64_atac/section_64s2_package_scale.R

suppressPackageStartupMessages(library(DiffBind))
source("shared/precision.R")
out <- "64_atac/tables"
depth <- read.delim(file.path(out,"libsizes.tsv"))
data.table::setDTthreads(1L)
ns <- asNamespace("DiffBind")
version <- packageVersion("DiffBind")
cat("Examining installed DiffBind",as.character(version),"\n")

# 1. Trace which code paths mention controls, size denominators,
# the dispersion trend and fold-change shrinkage. Retain their
# locations so we can see the actual defaults on rerun.
pattern <- "lfcShrink|fitType|bSubControl|DBA_LIBSIZE|libsize.*PV_READS"
evidence <- list()
for (name in ls(ns,all.names=TRUE)) {
  fun <- get(name,envir=ns)
  if (!is.function(fun)) next
  lines <- deparse(fun)
  matches <- head(grep(pattern,lines),6)
  if (!length(matches)) next
  cat("==",name,"\n")
  cat(lines[matches],sep="\n")
  evidence[[name]] <- data.frame(name,line=matches,content=lines[matches])
}
write_precise(do.call(rbind,evidence),file.path(out,"diffbind_evidence.tsv"))
for (name in c("pv.DESeq2","pv.DESeq2ContrastResults","pv.normfacsLIB")) print(get(name,envir=ns))
cat("DiffBind version:",as.character(version),"\n")

# 2. The installed implementation estimates local dispersions and
# reports the Wald test before optional apeglm or ashr shrinkage.
# These defaults cannot establish the exact older software version
# or the settings of the missing run.
settings <- lapply(ls(ns,all.names=TRUE),function(name) {
  fun <- get(name,envir=ns)
  if (!is.function(fun)) return(NULL)
  code <- grep("mapQCth",deparse(fun),value=TRUE)
  if (length(code)) data.frame(name,code)
})
mapping <- do.call(rbind,settings)
print(mapping)
write_precise(mapping,file.path(out,"mapping_default.tsv"))
defaults <- list(DiffBind=as.character(version),DESeq2=as.character(packageVersion("DESeq2")),
    count=formals(dba.count),normalize=formals(dba.normalize),
    contrast=formals(get("pv.DESeq2ContrastResults",envir=ns)),mapq=mapping$code[grepl("15",mapping$code,fixed=TRUE)])
print(defaults[c("DiffBind","DESeq2","mapq")])
print(defaults$normalize$libFun)
saveRDS(defaults,file.path(out,"package_defaults.rds"))

# 3. Verify the effective divisor using the ATAC depth vector.
# Use the raw full-library totals, not a composition adjustment.
size <- depth$reads_q15_all/2
lib_fun <- eval(defaults$normalize$libFun,ns)
implemented <- get("pv.normfacsLIB",envir=ns)(pv=list(),norm=list(lib.sizes=size),
                         method=DBA_DESEQ2,libFun=lib_fun,background=FALSE,spikes=NULL)
scale <- data.frame(library=depth$library,depth=size,installed=implemented$norm.facs,
                    arithmetic=size/mean(size),geometric=size/exp(mean(log(size))))
print(scale)
write_precise(scale,file.path(out,"diffbind_effective_sizes.tsv"))
cat("Saved settings, normalization and shrinkage evidence in",out,"\n")
