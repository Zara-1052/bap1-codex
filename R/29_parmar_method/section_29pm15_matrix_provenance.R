# 29_parmar_method/section_29pm15_matrix_provenance.R
# Which laboratory matrices actually used scaled region bodies?
# Unit    one retained deepTools header or laboratory program version
# Inputs  original plotted matrices, genotype and development scripts and manual masks
# Outputs mode, flags, number of regions, sample order and source identities
# From research/R in mariner_env run
# Rscript 29_parmar_method/section_29pm15_matrix_provenance.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_parmar_method/tables"
plots <- "/data/rs_256/genomewide_plots"
plots2 <- "/data2/rs_256/genomewide_plots"
repo <- file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),"mariner_hi-c/lab")
lab <- "/data2/rs_256/hic/cool/mariner_hi-c/lab"
dest <- file.path(out,"workbook")
dir.create(dest,recursive=TRUE,showWarnings=FALSE)
patterns <- c(file.path(plots,"*h2ak119ub*/matrix_*.gz"),
              file.path(plots,"heatmap_outputs/matrix_*h2ak119ub*.gz"),
              file.path(plots2,"matrix_addison_bap1_h2*.gz"),
              file.path(plots2,"260417_ap_h2az_genotype_quant_upreg/matrix_*.gz"))

# 29pm15.1  Read the actual mode and animal order from each header ----
# A matrix centered on a reference point cannot directly supply
# region-body sums. Check sample labels as well as directory names.
paths <- unlist(lapply(patterns,function(x) sort(Sys.glob(x))),use.names=FALSE)
read_header <- function(path) {
  stream <- gzfile(path,"rt")
  on.exit(close(stream))
  line <- readLines(stream,n=1L)
  stopifnot(startsWith(line,"@"))
  header <- jsonlite::fromJSON(substring(line,2L))
  mode <- if (header$body[1L]>0) "scale-regions" else
    paste0("reference-point(",header[["ref point"]][1],")")
  data.table(path=path,mode=mode,body=header$body[1L],up=header$upstream[1L],
             down=header$downstream[1L],bin=header[["bin size"]][1L],
             mdz=header[["missing data as zero"]],skipz=header[["skip zeros"]],
             n_regions=tail(header$group_boundaries,1),
             samples=paste(header$sample_labels,collapse=","))
}
headers <- rbindlist(lapply(paths,read_header))
headers[,ubiquitin:=grepl("H2AK119ub",samples,fixed=TRUE)]
print(headers[,.(matrices=.N),by=.(mode,body,mdz,skipz,ubiquitin)])
print(headers[,.(file=basename(path),mode,n_regions)])
write_precise(headers,file.path(dest,"matrix_headers.tsv"))

# 29pm15.2  Verify which scripts could have written the matrices ----
# The older shell line ends before the two missing-value flags.
# The newer shell file appends them and alternates control and mutant.
# The tally scripts can be compared by sample and output logic even
# though both copies contain errors in the later worksheet assembly.
files <- c("cut-run-repo/scripts/count_features_ctrlmut.py",
           "cut-run-repo/scripts/count_features_earlylate.py",
           "pipeline-scripts/media_ap_tests/tally_signal_ctrlmut.py",
           "cut-run-repo/scripts/bigwig_normalization.r",
           "pipeline-scripts/media_normalization/backup_backupnormalization.r")
lab_files <- c(file.path(lab,files),file.path(repo,files),
     file.path(plots2,c("apQuant.sh","apQuantGenotype.sh")),
     "/media/rs_256/normalization/master_files/manual.mask.ultimate.bed",
     file.path(repo,"pipeline-scripts/media_normalization/manual.mask.ultimate.bed"))
versions <- data.table(path=lab_files,bytes=file.size(lab_files),md5=unname(tools::md5sum(lab_files)))
print(versions)
write_precise(versions,file.path(dest,"script_versions.tsv"))
lines <- rbindlist(lapply(lab_files[seq_len(length(lab_files)-2L)],function(path) {
  x <- readLines(path,warn=FALSE)
  data.table(file=basename(path),path=path,line=seq_along(x),code=x)
}))
active <- lines[!grepl("^\\s*#",code)]
steps <- active[grepl("quantile\\(|z/z|score / nf|start_idx|end_idx|controls|mutants|missingDataAsZero|outFile|regionBodyLength",code)]
print(steps[grepl("sorted[(]controls|missingDataAsZero|quantile[(]",code),.(file,line,code)])
write_precise(steps,file.path(dest,"lab_steps.tsv"))
cat("Saved matrix and program provenance in",dest,"\n")
