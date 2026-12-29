source("verification/chromatin/compare_printed.R")
source("shared/precision.R")
study <- "../reviews/strand_biology"
tables <- "54_biochemical_review/tables"
checks <- "verification/chromatin/fields"
read_tsv <- function(path, name, classes=NA) {
  f <- file.path(path,name)
  as.data.table(read.delim(f,check.names=FALSE,na.strings=c("NA",""),colClasses=classes))
}
prior <- function(name,...) read_tsv(study,name,...)
fresh <- function(name,...) read_tsv(tables,name,...)

reference <- file.path("verification/chromatin/54b_reference",Sys.getenv("BAP1_BIOCHECK","second"))
replayed <- function(name,...) read_tsv(reference,name,...)
historical_log <- function(name) readLines(file.path(study,name))

log <- historical_log("maintenance.log")
fields <- strsplit(grep("^HM/",log,value=TRUE)," ")
old <- rbindlist(lapply(fields,function(z) {
    data.table(denominator=sub("HM/","",z[1]),n=256,
      mean=as.numeric(z[3]),min_word=z[5],minimum=as.numeric(z[6]),
      max_word=z[8],maximum=as.numeric(z[9]))
}))
compare_tables("54b09c_ratios",fresh("dnmt1_ratios.tsv"),old,"denominator",
               c("mean","minimum","maximum"),1e-13)
ranks <- fresh("dnmt1_labels.tsv")
stopifnot(all(ranks$identifies_partner), all(ranks$label_HM==ranks$printed_HM),
          all(ranks$label_OH==ranks$printed_OH), all(ranks$label_UM==ranks$printed_UM))
both <- rbind(ranks[,.(hexamer=displayed,HM=label_HM,OH=label_OH,UM=label_UM)],
              ranks[,.(hexamer=target,HM=target_HM,OH=target_OH,UM=target_UM)])
manual <- read.table(text=grep("^[ACGT]{6} +",log,value=TRUE),col.names=names(both))
compare_tables("54b09c_labels",both,manual,"hexamer")
# Numeric correlation matrices in the source log were printed
# at six or four decimals. Require the same displayed values.
for (which in c("rates","differences")) {
  matrix <- read_tsv("54_enzyme_controls/tables",paste0("maintenance_",which,".tsv"))
  idx <- grep(if (which=="rates") "^ +HM +OH +UM +plus_D1" else "^ +d_log_z_HM",log)
  rows <- log[idx+seq_len(nrow(matrix))]
  expected <- as.data.table(read.table(text=rows,col.names=names(matrix)))
  compare_printed(paste0("54b09c_",which),matrix,expected,"score",
                  if (which=="rates") "%.6f" else "%.4f")
}
profiles <- fresh("dnmt1_orientation.tsv")
original <- prior("hairpin/DNMT1.tsv")
compare_tables("54b09c_ordinal",profiles[1:4,.(readout,r_target,r_partner)],
    original[,.(readout=paste("right half",matched,case),r_target=r_log_target,r_partner=r_log_opposite)],
    "readout",c("r_target","r_partner"),1e-11)
print(ranks)
print(profiles)
cat("Figure S8 ranks identify modified partner sequences. HM target ranks are 1 and 254.\n")
