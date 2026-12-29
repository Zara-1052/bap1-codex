# 65_histones/01_runs/section_65e4_missing_exports.R
# Which significant autosomal calls failed to enter a matching BED export?
# Unit    A reported differential interval in an exact or subset-matching BED population.
# Inputs  65e unmatched rows, 65c reports and the fixed laboratory Cre blacklist.
# Outputs 65_histones/01_runs/tables/{export_gaps,export_gap_summary}.tsv.
# From research/R run   Rscript 65_histones/01_runs/section_65e4_missing_exports.R

source("shared/precision.R")
folder <- "65_histones/01_runs/tables"
registry <- read.delim(file.path(folder,"export_matches.tsv"))
raw <- read.delim(file.path(folder,"export_omissions.tsv.gz"))
reports <- readRDS(file.path(folder,"reports.rds"))
path <- file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),"mariner_hi-c/tads/cre_artifact_blacklist.bed")
mask <- read.delim(path,header=FALSE,col.names=c("chr","left","right","name"))
data.table::setDTthreads(1L)

# 1. Restrict to files whose every exported key recurs in the
# named report. Differentiate missing rows from an export with
# its own unobserved source table.
keep <- subset(registry,exact==distinct)
lost <- merge(raw,keep[c("file","report","direction")],by.x=c("file","run","direction"),
              by.y=c("file","report","direction"),sort=FALSE)
stopifnot(sum(keep$calls-keep$distinct)==nrow(lost))
lost$no_summit <- FALSE
for (run in unique(lost$run)) {
  rows <- which(lost$run==run)
  data <- reports[[run]]
  if (data$appended) lost$no_summit[rows] <- is.na(data$data$summit_start[lost$row[rows]+1L])
}

# 2. The artifact blacklist contains two intervals on chromosome 8
# and one on chromosome 6. Count overlap as written and after
# converting the one-based summit starts to BED.
overlap <- function(shift) {
  left <- lost$start-as.integer(shift & grepl("default_summits",lost$file))
  covered <- rep(FALSE,nrow(lost))
  for (i in seq_len(nrow(mask))) covered <- covered | (lost$chr==mask$chr[i] &
                              left<mask$right[i] & lost$end>mask$left[i])
  covered
}
lost$cre <- overlap(FALSE)
lost$cre_closed <- overlap(TRUE)
lost$unexplained <- lost$auto & !lost$cre_closed & !lost$no_summit
summary <- aggregate(data.frame(total=rep(1L,nrow(lost)),lost[c("auto","no_summit","cre","cre_closed","unexplained")]),
                     lost[c("run","direction")],sum)
print(summary)
print(head(subset(lost,unexplained)))
write_precise(lost,file.path(folder,"export_gaps.tsv"))
write_precise(summary,file.path(folder,"export_gap_summary.tsv"))
cat("Saved all missing calls from the matched file comparisons in",folder,"\n")
