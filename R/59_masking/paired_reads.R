# 59_masking/paired_reads.R
# The public assay numbers below are the last two digits of the
# run accession. They are not the lab replicate numbers.
source("shared/measurements.R")
source("shared/geo_records.R")
mask_root <- "59_masking"
mask_tables <- file.path(mask_root,"tables")
work_root <- Sys.getenv("BAP1_WORK","/data2/codex/work")
lab_records <- "../investigations/fragments/results"
second_records <- "../investigations/masking/results/full"
normal_records <- "../investigations/acquisition/results/normal"
pairs_by_study <- list(ac_2=c(56L,62L,55L,61L),ub_3=c(68L,75L,67L,74L,63L,69L),
       ub_6=c(68L,75L,67L,74L,66L,73L,65L,72L,64L,70L,63L,69L),normal=90:87)
# The original count pass started with a subset of available
# libraries. The last jobs completed the relevant paired groups.
first_inputs <- list(lab=c(56,62,55,61,68,67,74,63,69,73,65,72,64,70,90,89,88,87),
                     full=c(56,62,55,61,68,74,90,89,88))
mask_assays <- c("proper","q30","unique","short","nucleosomal","long")
mask_rules <- c("unique","q30","short","nucleosomal","long")
mask_bands <- c("central","near","flank")
paired_tag <- function(number,index) paste(number,index,sep="_")
assay_file <- function(number,index) file.path(mask_root,"counts",paste0(paired_tag(number,index),".rds"))
pair_roster <- function() readRDS(file.path(mask_tables,"library_inputs.rds"))
selected_pairs <- function(study,index,roster=pair_roster()) {
  numbers <- if (study=="start") first_inputs[[index]] else pairs_by_study[[study]]
  if (study=="ub_6" && index=="full") stop("Only three pairs were remapped on the full reference")
  i <- match(paired_tag(numbers,index),paired_tag(roster$number,roster$index))
  if (anyNA(i)) stop("Missing ",index," mapping for accession suffix ",numbers[which(is.na(i))[1]])
  sample <- roster[i, ]
  if (study!="start") {
    sample <- sample[order(sample$condition,sample$run,method="radix"), ]
    order <- if (study=="normal") c("P12","P94") else c("control","mutant")
    stopifnot(identical(sample$condition,rep(order,each=length(numbers)/2L)))
  }
  sample
}
paired_indices <- function(study) if (study=="ub_6") "lab" else c("lab","full")
