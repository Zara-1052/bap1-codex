# 65_histones/01_runs/section_65g2_package_defaults.R
# Which settings did the installed software and surviving scripts actually name?
# Unit    One function or call site that controls tested populations and plotted points.
# Inputs  Installed DiffBind, candidate laboratory DPA scripts and 65c report paths.
# Outputs 65_histones/01_runs/tables/{installed_defaults.rds,plot_source.tsv,
#         script_calls.tsv,lab_pca_files.tsv,version_times.tsv,group_differences.tsv}.
# From research/R in diffbind run   Rscript 65_histones/01_runs/section_65g2_package_defaults.R

suppressPackageStartupMessages(library(DiffBind))
source("shared/precision.R")
out <- "65_histones/01_runs/tables"
runs <- read.delim(file.path(out,"run_paths.tsv"))
reports <- readRDS(file.path(out,"reports.rds"))
dpa <- file.path(Sys.getenv("LAB_2","/data2/rs_256"),"workdir/DPA")
files <- list.files(dpa,pattern="^(ap_ml_)?diffbind.*[.]R$",full.names=TRUE)
data.table::setDTthreads(1L)

# 1. Inspect the installed release itself, not the Methods label.
# In this version the number 200 specifies the summit radius.
# TRUE computes summit information but retains the full widths.
defaults <- list(version=as.character(packageVersion("DiffBind")),count=formals(dba.count),
    plot=formals(dba.plotPCA),normalization=formals(dba.normalize),analysis=formals(dba.analyze))
print(defaults)
saveRDS(defaults,file.path(out,"installed_defaults.rds"))
body <- list(plot=deparse(base::body(dba.plotPCA)),data=deparse(DiffBind:::pv.getPlotData),
             axes=deparse(DiffBind:::pv.pcmask))
match <- lapply(names(body),function(key) {
  lines <- body[[key]]
  i <- grep("contrast|threshold|th\\b|bLog|mask|report|[.]values|prcomp",lines)
  data.frame(key,line=i,code=lines[i])
})
write_precise(do.call(rbind,match),file.path(out,"plot_source.tsv"))
cat(body$plot[grep("contrast|getPlotData|th|bUsePval",body$plot)],sep="\n")
cat(head(body$data[grep("contrast|th\\b|thresh|DB|bDB|sites",body$data)],60L),sep="\n")

# 2. A named contrast often requests only the differential rows.
# Include the all-site exception, both summit calls in a two-step
# script and the timestamp comparison for the October release.
extract_call <- function(path) {
  code <- readLines(path,warn=FALSE)
  i <- grep("dba[.](plotPCA|count|analyze|contrast)",code)
  i <- i[!startsWith(trimws(code[i]),"#")]
  lines <- vapply(i,function(start) {
    end <- which(seq_along(code)>=start & grepl("[)]",code))[1L]
    paste(trimws(code[start:end]),collapse=" ")
  },"")
  data.frame(file=path,line=i,call=lines)
}
evidence <- do.call(rbind,lapply(files,extract_call))
print(subset(evidence,grepl("plotPCA",call)))
write_precise(evidence,file.path(out,"script_calls.tsv"))
figures <- file.path(Sys.getenv("LAB_2","/data2/rs_256"),"hic/cool/mariner_hi-c/peaks")
outputs <- list.files(c(dpa,figures),pattern="^DiffBind_PCA[.]pdf$",recursive=TRUE,full.names=TRUE)
write_precise(data.frame(path=outputs),file.path(out,"lab_pca_files.tsv"))
paths <- c(file.path(dpa,"diffbind.R"),runs$path[runs$label=="p12_ub_261008_originaldb"])
dates <- data.frame(path=paths,modified=format(file.mtime(paths),tz="UTC",format="%Y-%m-%d %H:%M:%S"))
print(dates)
write_precise(dates,file.path(out,"version_times.tsv"))

# 3. The reviewer's first assumption that Fold equals A minus B
# failed. That equality is not guaranteed for shrunken effects.
# Keep the disagreement on all reported rows and among calls.
comparison <- lapply(names(reports),function(label) {
  d <- reports[[label]]$data
  delta <- d$A-d$B
  changed <- sign(delta)!=sign(d$Fold)
  data.frame(label,rows=nrow(d),maximum=max(abs(d$Fold-delta)),sign_different=sum(changed),
       significant_different=sum(changed & d$significant),first_different=d$row[which(changed)[1L]])
})
write_precise(do.call(rbind,comparison),file.path(out,"group_differences.tsv"))
cat("Saved the local software and report diagnostics in",out,"\n")
