# 23_peak_coordinates/section_23co13b_conditional_draws.R
# Can an unchanged peak receive different simulated counts after another peak changes?
# Unit    one peak, replicate draw and date in the H2AK119ub binomial control
# Inputs  28d binomial draws under both coordinate versions
# Outputs counts by release, reference and date, with a specific unchanged-input example
# From research/R in mariner_env run
# Rscript 23_peak_coordinates/section_23co13b_conditional_draws.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "23_peak_coordinates/tables"
summary_dir <- file.path(out,"differences")
dir.create(summary_dir,showWarnings=FALSE,recursive=TRUE)
source("23_peak_coordinates/paired_measurements.R")
study <- "28_specificity"
original <- file.path(study,"tables")
revised <- file.path(out,study)
releases <- c("float32","width_only","global","local","fixed","corrected")

# 23co13b.1  Hold the simulated experiment fixed by peak ID and draw ----
# Sampling is conditional on the observed total at that peak and date.
# The mutant probability depends on the library sizes and reference
# offset. A shared seed cannot keep all later draws aligned if those
# inputs change earlier in the sequence.
make_key <- function(x,n) {
  id <- n*x$draw+x$peak
  stopifnot(!anyDuplicated(id),min(x$peak)>=0L,max(x$peak)<n)
  id
}
dates <- c("2023-09-27","2024-01-03","2024-07-25","2025-05-14")
changes <- examples <- list()
for (release in releases) {
  folder <- file.path(release,"null")
  n <- nrow(readRDS(file.path(original,folder,"ub_peaks.rds")))
  files <- list.files(file.path(original,folder),pattern="^ub_.*_binomial[.]rds$")
  for (file in files) {
    reference <- sub("_binomial[.]rds$","",sub("^ub_","",file))
    left <- readRDS(file.path(original,folder,file))
    right <- readRDS(file.path(revised,folder,file))
    index <- match(make_key(left,n),make_key(right,n))
    after_only <- nrow(right)-sum(!is.na(index))
    before_only <- sum(is.na(index))
    b <- right[index[!is.na(index)]]
    a <- left[!is.na(index)]
    stopifnot(all(a$chrom==b$chrom & a$start-1L==b$start & a$end==b$end))
    for (date in dates) {
      mutant <- paste0("m_",date)
      control <- paste0("c_",date)
      offset <- paste0("off_",reference,"_",date)
      n_a <- a[[mutant]]+a[[control]]
      n_b <- b[[mutant]]+b[[control]]
      same_input <- n_a==n_b & a[[offset]]==b[[offset]]
      changed <- a[[mutant]]!=b[[mutant]]
      id <- paste(release,reference,date)
      changes[[id]] <- data.table(release,reference,date,before_only,after_only,
          shared=nrow(a),changed_total=sum(n_a!=n_b),changed_offset=sum(a[[offset]]!=b[[offset]]),
          same_input=sum(same_input),mutant_changed=sum(changed),
          mutant_changed_same_input=sum(changed & same_input))
      example <- which(same_input & changed)[1L]
      if (!is.na(example)) examples[[id]] <- data.table(release,reference,date,peak=a$peak[example],
          draw=a$draw[example],chrom=a$chrom[example],bed_start=b$start[example],end=a$end[example],
          total=n_a[example],log2_offset=a[[offset]][example],
          mutant_before=a[[mutant]][example],mutant_after=b[[mutant]][example])
    }
  }
  cat(release,"binomial peak draws compared on their physical test identities.\n")
}
d <- rbindlist(changes)
illustrations <- rbindlist(examples)
print(d[release=="corrected" & reference=="q01"])
print(head(illustrations))
write_precise(d,file.path(summary_dir,"specificity_simulated_counts.tsv"))
write_precise(illustrations,file.path(summary_dir,"specificity_draw_examples.tsv"))
cat("Saved the conditional-draw comparisons in",summary_dir,"\n")
