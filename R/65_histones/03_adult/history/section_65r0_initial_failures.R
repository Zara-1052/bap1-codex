# 65_histones/03_adult/history/section_65r0_initial_failures.R
# Historical reproduction only. Which assumptions stopped the early checks?
# Unit    One malformed peak, score row, alternative sheet or antibody library.
# Inputs  P12 ctrl1 peak BED, 65n sheets, candidate mappings and 65p scores.
# Outputs 65_histones/03_adult/history/{malformed,initial_sheets,
#         initial_assignment,failed_comparisons}.tsv.
# From research/R in mariner_env run
# Rscript 65_histones/03_adult/history/section_65r0_initial_failures.R

source("shared/precision.R")
folder <- "65_histones/03_adult/tables"
out <- "65_histones/03_adult/history"
p12 <- read.delim("65_histones/01_runs/early_ub/samples.tsv")
scores <- read.delim(file.path(folder,"identity.tsv"))
other <- read.delim(file.path(folder,"alternative_sheets.tsv"))
all_dates <- read.delim(file.path(folder,"readcount_all_genotypes.tsv"))
second <- read.delim(file.path(folder,"readcount_map.tsv"))
data.table::setDTthreads(1L)

# 1. The first adult run stopped during the ctrl1 calibration because
# the parser required both coordinates. Preserve the first offending row.
bed <- p12$Peaks[p12$SampleID=="ctrl1"]
d <- data.table::fread(bed,header=FALSE,sep="\t",data.table=FALSE)
d$line <- seq_len(nrow(d))-1L
malformed <- d[!grepl("^chr[^:]+:[0-9]+-[0-9]+$",d$V6),]
print(head(malformed,1L))
write_precise(malformed,file.path(out,"malformed.tsv"))

# 2. The first completed measurement compared the pandas method
# DataFrame.where to the string "reg". A method is never that string.
# This makes the entire mask FALSE regardless of any pileup value.
lookup <- function(data) data$where
four <- scores$variant %in% c("all_dup","all_dedup","lt120_dup","lt120_dedup")
missing <- identical(lookup,"reg") & four
usable <- scores[["where"]]=="reg" & four
print(table(missing,usable))

# 3. Without genotype restriction some same-date runs have equally
# admissible spot counts. Separately, the first sheet survey treated
# missing peak columns as a directory of untested empty paths.
stopifnot(identical(all_dates$lab_library,second$lab_library))
cases <- data.frame(all_dates[c("lab_library","n_candidates_in_range","count_assigned")],
                    revised=second$count_assigned)
write_precise(cases,file.path(out,"initial_assignment.tsv"))
sheet <- other[c("sheet","sid","has_peak_column","path","initial_match","matched")]
sheet$initial_path <- ifelse(sheet$has_peak_column,sheet$path,"")
sheet$false_untested <- !sheet$has_peak_column & !sheet$initial_match
write_precise(sheet,file.path(out,"initial_sheets.tsv"))
summary <- data.frame(check=c("P12 ctrl1 unparsed","candidate score rows",
    "files with unique spot assignment","untested peak paths"),
    original=c(nrow(malformed),sum(missing),sum(!is.na(cases$count_assigned)),sum(!sheet$initial_match)),
    revised=c(sum(!grepl("^chr[^:]+:[0-9]+-[0-9]*$",malformed$V6)),sum(usable),
              sum(!is.na(cases$revised)),sum(!sheet$matched,na.rm=TRUE)))
print(summary)
write_precise(summary,file.path(out,"failed_comparisons.tsv"))
cat("Saved historical diagnostics in",out,"\n")
