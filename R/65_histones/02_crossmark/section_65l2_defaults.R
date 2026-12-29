# 65_histones/02_crossmark/section_65l2_defaults.R
# Which features enter the plotted PCA and which settings could
# explain the group concentrations and reported Fold?
# Unit    One installed function or visible label on a cross-mark panel.
# Inputs  DiffBind and DESeq2 in R_env, 65g2 laboratory call sites,
#         65i report paths, original 4C and 4H supplement PNGs.
# Outputs 65_histones/02_crossmark/tables/{package_source.rds,
#         results_calls.tsv,fit_steps.tsv,lab_pca_labels.tsv}.
# From research/R in R_env run
# Rscript 65_histones/02_crossmark/section_65l2_defaults.R

suppressPackageStartupMessages(library(DiffBind))
source("shared/precision.R")
out <- "65_histones/02_crossmark/tables"
panels <- read.delim(file.path(out,"panels.tsv"))
scripts <- read.delim("65_histones/01_runs/tables/script_calls.tsv")
all_pca <- read.delim("65_histones/01_runs/tables/lab_pca_files.tsv")
data.table::setDTthreads(1L)

# 1. In this installed version, dispersion fitting and contrast
# shrinkage are different operations. Inspect the actual alternatives
# for named and unnamed contrasts. We do not know the historical branch.
namespace <- asNamespace("DiffBind")
functions <- c("pv.DESeq2design","pv.DESeq2ContrastResults","pv.allDESeq2","pv.DEinitDESeq2",
  "dba","dba.load","pv.check","pv.readParams","dba.count","dba.normalize","dba.analyze",
  "dba.plotPCA","pv.plotPCA","pv.getPlotData","pv.pcmask")
definitions <- setNames(lapply(functions,function(name) deparse(get(name,namespace))),functions)
version <- vapply(c("DiffBind","DESeq2","edgeR"),function(p) as.character(packageVersion(p)),"")
print(version)
saveRDS(list(version=version,definitions=definitions),file.path(out,"package_source.rds"))
extract <- function(name,pattern) {
  f <- get(name,namespace)
  if (!is.function(f)) return(NULL)
  d <- deparse(f)
  hits <- grep(pattern,d)
  if (!length(hits)) return(NULL)
  data.frame(name,line=hits,code=d[hits])
}
terms <- "fitType|fittype|nbinomWaldTest|lfcShrink|ashr|apeglm|independentFiltering|results[(]|sizeFactors|mapQCth|minQCth|Blacklist|LIBSIZE|NORM_|prcomp|bLog|bPCA|contrast|th =|score ="
steps <- do.call(rbind,lapply(functions,extract,pattern=terms))
print(subset(steps,name=="pv.DESeq2design"))
print(subset(steps,name=="pv.DESeq2ContrastResults"))
write_precise(steps,file.path(out,"fit_steps.tsv"))

# 2. Search the whole namespace for results calls. Omitting the
# argument leaves DESeq2's default independent filtering in effect.
calls <- do.call(rbind,lapply(ls(namespace),extract,
                            pattern="independentFiltering|DESeq2::results|results[(]"))
print(calls)
print(formals(DESeq2::results)$independentFiltering)
write_precise(calls,file.path(out,"results_calls.tsv"))

# 3. With contrast 1, the installed plotting path requests the
# significant set. The laboratory scripts have an all-sites exception
# that writes a different file name. No such PDF appears in these folders.
print(subset(scripts,grepl("plotPCA",call)))
print(subset(steps,name %in% c("pv.getPlotData","pv.pcmask")))
pca <- panels[1:2,]
paths <- sub("_diffbind_results.txt","_PCA_plot.png",pca$file,fixed=TRUE)
alternate <- file.path(dirname(paths),"DiffBind_PCA.pdf")
stopifnot(all(file.exists(paths)),!any(alternate %in% all_pca$path),!any(file.exists(alternate)))
# Manual transcription of the visible lab PNG axes and legend.
labels <- data.frame(analysis=pca$analysis,plot=paths,title="PCA: ID",
    pc1_percent=c(81L,73L),pc2_percent=c(5L,9L),mutant_points=c(4L,5L),control_points=c(4L,5L),
    mutant_left=TRUE,lab_all_site_pdf=file.exists(alternate),
    sha256=vapply(paths,digest::digest,character(1),file=TRUE,algo="sha256"))
print(labels[c("analysis","title","pc1_percent","pc2_percent")])
write_precise(labels,file.path(out,"lab_pca_labels.tsv"))
cat("Saved version, function and figure evidence in",out,"\n")
