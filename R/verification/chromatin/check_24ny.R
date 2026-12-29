# The initial attempt did not export fitted values. Two recorded adult
# filter counts survive. Check every completed family against its own
# recorded inputs, BH decision and method. Compare the 66 reported rows
# with the historical release as an independent reference.
library(data.table)
source("24_normalization/bin_matrices.R")
source("verification/chromatin/compare_tables.R")
source("shared/decimal_input.R")
root <- "24_normalization/tables"
base <- "../reviews/opus_audit/norm_compare"
ref <- file.path(base,"results")
audit <- file.path(base,"verify/results")
read_section <- function(path,chars=character()) {
  d <- fread(path,integer64="double",na.strings=c("NA",""),colClasses=if (length(chars)) list(character=chars) else NULL)
  for (key in names(d)[vapply(d,is.character,TRUE)])
    set(d,i=which(d[[key]]==""),j=key,value=NA_character_)
  d
}

source("24_normalization/peak_models.R")
out <- file.path(root,"extension")
scales <- read_section(file.path(root,"library_scales.tsv"))
earlier <- readLines(file.path(base,"logs/r_calls_attempt1_stopped.log"))
stopifnot(any(grepl("exit 143",earlier)))
summary <- list()
groups <- unique(scales[,.(system,mark)])
for (i in seq_len(nrow(groups))) {
  kind <- groups$system[i]
  assay <- groups$mark[i]
  tag <- paste0(kind,"_",assay)
  data <- read_section(file.path(out,paste0(tag,".tsv")))
  cohort <- readRDS(file.path(out,tag,"population.rds"))
  if (kind=="adult" && assay!="H3K27me3") {
    line <- paste(paste0(kind,"|",assay),": peaks tested",sum(cohort$kept),"of",length(cohort$kept))
    stopifnot(any(startsWith(earlier,line)))
  }
  if (kind=="adult") compare_tables(paste0("24ny_",assay),
     data[in_reported_comparison==TRUE,!"in_reported_comparison"],
     read_section(file.path(ref,paste0("peak_calls_",assay,".tsv"))),c("mark","method","design"),
     "median_logFC",atol=1e-6)
  eligible <- data[in_reported_comparison==FALSE]
  for (j in seq_len(nrow(eligible))) {
    x <- eligible[j]
    fit <- readRDS(file.path(out,tag,paste0(x$method,"__",x$design,".rds")))
    credits <- summarize_calls(fit$tested)
    stopifnot(all(fit$scale==cohort$units[[x$method]]),all(fit$design==cohort[[x$design]]),
              nrow(fit$tested)==sum(cohort$kept),
              all(abs(fit$tested$FDR-p.adjust(fit$tested$PValue,"BH"))<1e-12),
              credits$up==x$up,credits$down==x$down,abs(credits$median_logFC-x$median_logFC)<1e-12)
  }
  summary[[tag]] <- data[,.(n=.N,tested=unique(n_tested),min_up=min(up),max_up=max(up),
        min_down=min(down),max_down=max(down)),by=.(system,mark,design,in_reported_comparison)]
}
checked <- rbindlist(summary)
print(checked)
fwrite(checked,"verification/chromatin/24ny_summary.tsv",sep="\t")
cat("Reported families",sum(checked[in_reported_comparison==TRUE,n]),"extra",
    sum(checked[in_reported_comparison==FALSE,n]),"without an earlier final table\n")

