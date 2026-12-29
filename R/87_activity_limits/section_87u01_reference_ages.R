# 87_activity_limits/section_87u01_reference_ages.R
# How do sorted-cell days in the normal reference map to postnatal ages?
# Unit: a GEO sample, including the assays excluded by title.
# Inputs: local GSE339012 family metadata and 87t01–06 sample and weight keys.
# Outputs: tables/zhao_reference.tsv, titles.tsv, reference_input.tsv and control_arms.tsv.
# Working directory: research/R
# Rscript 87_activity_limits/section_87u01_reference_ages.R

suppressPackageStartupMessages(library(dplyr))
source("87_activity_limits/profile_data.R")
dir.create(limit_tables,showWarnings=FALSE,recursive=TRUE)
metadata <- file.path(history_work,"downloads/nuclear/GSE339012_family.soft.gz")
all_lines <- readLines(metadata,warn=FALSE)
start <- grep("^\\^SAMPLE =",all_lines)
end <- c(start[-1]-1L,length(all_lines))

# 1. Keep controls from the sorted H3K27ac series. Inspect the
# excluded titles before deciding which ages to compare.
samples <- bind_rows(lapply(seq_along(start),function(i) {
  lines <- all_lines[start[i]:end[i]]
  fetch <- function(tag) {
    found <- lines[startsWith(lines,tag)]
    if (length(found)!=1L) stop("Expected one ",tag," in sample ",i)
    substring(found,nchar(tag)+1L)
  }
  title <- fetch("!Sample_title = ")
  criteria <- c("P6 mouse pups","mCherry+/NeuN+","control sequences","ctrl sgRNAs in dCas9-KRAB")
  verified <- all(vapply(criteria,function(s) any(grepl(s,lines,fixed=TRUE)),TRUE))
  data.frame(sample=fetch("!Sample_geo_accession = "),title,verified,
    included=startsWith(title,"H3K27ac ChIP-seq GN, ctrl, FANS, IVE+day"))
}))
print(filter(samples,!included))
eligible <- filter(samples,included)
stopifnot(all(eligible$verified),!anyDuplicated(eligible$sample))

# 2. The days are elapsed time after P6. One combined track per
# age enters the rank contrast, regardless of the replicate count.
reference_ages <- eligible %>% transmute(sample,replicate=as.integer(sub(".*rep([0-9]+).*","\\1",title)),
  days_since_P6=as.integer(sub(".*IVE[+]day([0-9]+).*","\\1",title)),
  nominal_postnatal_day=days_since_P6+6L)
print(reference_ages)
identity <- data.frame(input=basename(metadata),sha256=digest::digest(file=metadata,algo="sha256",serialize=FALSE))
write_precise(samples,file.path(limit_tables,"titles.tsv"))
write_precise(reference_ages,file.path(limit_tables,"zhao_reference.tsv"))
write_precise(identity,file.path(limit_tables,"reference_input.tsv"))

# 3. These are separate Bap1 libraries. A weight using laboratory
# control arm c is evaluated in the opposite arm, 1 − c.
lab <- read.delim(file.path(history_tables,"libraries.tsv"))
arms <- lab %>% transmute(sample,age,mark,date,genotype,arm=control_arm(lab))
print(count(arms,age,mark,arm,genotype))
write_precise(arms,file.path(limit_tables,"control_arms.tsv"))
cat("Saved",nrow(reference_ages),"reference samples and",nrow(arms),"lab libraries in",limit_tables,"\n")
