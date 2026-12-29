# From research/R in mariner_env run   Rscript verification/rna/check_65n8_adult.R
# Count incomplete coordinate labels directly in the 30 submitted files.
# Compare with printed manuscript-verification counts, corrected Q30
# memberships, and the independently regenerated public maxima.
suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
out <- "65_histones/03_adult/tables"
audit <- "../reviews/opus_audit/seacr_adult/verify"
destination <- "verification/rna"
sheets <- fread(file.path(out,"sheets.tsv"))
open <- fread(file.path(out,"open_labels.tsv"))
files <- fread(file.path(out,"open_region_counts.tsv"))
sensitivity <- fread(file.path(out,"open_region_quality.tsv"))
log <- readLines(file.path(audit,"logs/pileup_verify.log"))
reported <- fread(file.path(audit,"results/mapq_autosomes.tsv"))
boundaries <- fread(file.path(out,"boundary_effects.tsv"))[scope == "all" & percent == 20]
# Exact field identity is tested in 65p/q. Locate omitted primaries by
# combining the two chemical quantities with the exact original label.
available <- c("/data/rs_256/workdir","/data2/rs_256/workdir")
rows <- lapply(seq_len(nrow(sheets)),function(k) {
  item <- sheets[k]
  file <- item$path
  peak <- fread(file,header = FALSE,col.names = c("chrom","start","end","area","height","label"))
  peak[, line := seq_len(.N)-1L]
  autosomes <- paste0("chr",1:19)
  keep <- peak[chrom %in% autosomes]
  use <- unique(keep,by = c("chrom","area","height","label"))
  selected <- use[grepl("[-]$",label)]
  condition <- files[mark == item$mark & sid == item$sid]
  those <- open[mark == item$mark & sid == item$sid]
  counts <- sensitivity[mark == item$mark & sid == item$sid]
  original <- reported[mark == item$mark & sid == item$sid]
  strict <- boundaries[mark == item$mark & sid == item$sid]
  setorder(those,line)
  stopifnot(nrow(condition) == 1L,nrow(original) == 1L,nrow(strict) == 1L,
            condition$source_rows == nrow(peak),condition$autosomal_first == nrow(use),
            condition$open_rows == sum(endsWith(peak$label,"-")),condition$open_first == nrow(selected),
            identical(those$line,selected$line),identical(those$maxreg,selected$label),
            all(those$c5 == selected$height),all(those$re == those$rs+1))
  entry <- grep(paste0("] ",item$mark," ",item$sid,": "),log,value = TRUE,fixed = TRUE)
  stopifnot(length(entry) == 1L,endsWith(entry,paste0(nrow(selected)," open-ended")))
  initial <- counts[rule == "first base"]
  complete <- counts[rule == "complete labels"]
  stopifnot(initial$retained == original$n_peaks,initial$exact_all == original$exact_all,
            initial$exact_filtered == original$exact_q30,initial$eligible == strict$corrected_n,
            initial$closer_all == strict$corrected_closer_all,initial$closer_filtered == strict$corrected_closer_cut,
            initial$equal == strict$corrected_tied)
  # A 20% loss from the all-pair maximum is q30 / all <= 4 / 5.
  subset <- those[all > 0 & 5*q30 <= 4*all]
  full_distance <- abs(subset$all-subset$c5)
  reduced_distance <- abs(subset$q30-subset$c5)
  stopifnot(nrow(selected) == initial$retained-complete$retained,
            nrow(subset) == initial$eligible-complete$eligible,
            sum(full_distance < reduced_distance) == initial$closer_all-complete$closer_all,
            sum(full_distance > reduced_distance) == initial$closer_filtered-complete$closer_filtered,
            sum(full_distance == reduced_distance) == initial$equal-complete$equal,
            sum(those$all == those$c5) == initial$exact_all-complete$exact_all,
            sum(those$q30 == those$c5) == initial$exact_filtered-complete$exact_filtered)
  prefix <- sub("[.]stringent.*$","",basename(file))
  sources <- file.path(available,"seacr.aug12.all.frag",paste0(prefix,"_integer.bdg"))
  data.frame(mark = item$mark,sid = item$sid,library = item$lab_library,
             available_bedgraphs = sum(file.exists(sources)),all_peaks = nrow(peak),
             tested = nrow(use),open = nrow(selected),open_in_stratum = nrow(subset))
})
result <- rbindlist(rows)
fwrite(result,file.path(destination,"65n8.tsv"),sep = "\t")
print(result[,lapply(.SD,sum),by = mark,.SDcols = 4:8])
stopifnot(nrow(result) == 30L)

# The historical line reference conflated two commands. Check the SAM
# intermediate and distinguish MACS2 q from a read mapping-quality flag.
inputs <- read.delim(file.path(out,"script_evidence.tsv"),quote = "\"",comment.char = "")
script <- "/data2/rs_256/workdir/integrated.sh"
aligner <- readLines(script,warn = FALSE)
observed <- inputs[inputs$path == script,]
stopifnot(identical(observed$line,62:63),identical(aligner[62:63],observed$code),
          grepl("aligned_reads.sam",aligner[62],fixed = TRUE),
          grepl("samtools view -bS",aligner[63],fixed = TRUE),!grepl(" -q",aligner[63],fixed = TRUE))
step2 <- readLines("/data2/rs_256/workdir/aligned.aug10/integrated.step2.sh",warn = FALSE)
stopifnot(all(grepl("0.01 non stringent",step2[c(129,130,200,201)],fixed = TRUE)),
          all(grepl("--keep-dup all",step2[c(125,196)],fixed = TRUE)),
          !any(grepl("--SPMR",step2[c(125,126,196,197)],fixed = TRUE)))
cat("Thirty file memberships, heights and first-base calls agree. Alignment and call settings checked.\n")
