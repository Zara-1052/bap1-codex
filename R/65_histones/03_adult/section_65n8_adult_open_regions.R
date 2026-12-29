# 65_histones/03_adult/section_65n8_adult_open_regions.R
# Does testing only the first base of incomplete maxima affect the adult fragment comparison?
# Unit    An autosomal peak in one of the 30 adult H2AK119ub, H3K27ac or H3K27me3 reports
# Inputs  65n2 six-column labels, 65q heights with all fragments and both mates at MAPQ 30
# Outputs 65_histones/03_adult/tables/{open_labels,open_region_counts,open_region_quality}.tsv
# After 65q, from research/R in mariner_env run
# Rscript 65_histones/03_adult/section_65n8_adult_open_regions.R

suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
out <- "65_histones/03_adult/tables"
columns <- fread(file.path(out,"all_rows.tsv.gz"))
heights <- fread(file.path(out,"autosome_peaks.tsv.gz"))
minimum_drop <- 20L

# 1. Preserve the actual field, including the trailing dash. The table
# can contain multiple copies of a peak after blacklist subtraction.
# Keep each signal record once, including its original, zero-based line.
columns[, missing_end := endsWith(maxreg,"-")]
stopifnot(all(columns$missing_end == columns$open_end))
files <- columns[,.(source_rows = .N,open_rows = sum(missing_end),
    autosomal_first = sum(autosomal & first),
    open_first = sum(autosomal & first & missing_end)),by = .(mark,sid)]
eligible <- columns[autosomal & first,.(mark,sid,line,chrom,start,end,rs,re,maxsig,maxreg,missing_end)]
key <- c("mark","sid","chrom","line","rs","re")
stopifnot(!anyDuplicated(eligible[,..key]),!anyDuplicated(heights[,..key]))
paired <- merge(eligible,heights,by = key,sort = FALSE)
stopifnot(nrow(paired) == nrow(eligible),nrow(paired) == nrow(heights),
          all(paired$c5 == paired$maxsig),all(paired[missing_end == TRUE,re == rs+1L]))
open <- paired[missing_end == TRUE]
print(head(open[,.(mark,sid,chrom,start,end,maxreg,rs,re,c5,all,q30)]))
fwrite(open,file.path(out,"open_labels.tsv"),sep = "\t")
fwrite(files,file.path(out,"open_region_counts.tsv"),sep = "\t")

# 2. These adult files retain the original single-base fallback. Their
# own integer inputs are absent. The developmental right coordinates
# from 65n6 cannot be assigned here. Drop the malformed records as a
# sensitivity analysis while holding the other genomic tests constant.
# Compare the two peak heights with the recorded height over all sites
# and after an exact drop of at least 20 percent as in 65q2.
paired[, affected := all > 0 & 100*(all-q30) >= minimum_drop*all]
paired[, difference := abs(c5-all)-abs(c5-q30)]
score <- function(x,label) {
  y <- x[,.(retained = .N,exact_all = sum(c5 == all),exact_filtered = sum(c5 == q30),
     eligible = sum(affected),closer_all = sum(affected & difference < 0),
     closer_filtered = sum(affected & difference > 0),equal = sum(affected & difference == 0)),
     by = .(mark,sid,run)]
  y[, rule := label]
  y
}
quality <- rbind(score(paired,"first base"),score(paired[missing_end == FALSE],"complete labels"),
                 score(paired[missing_end == TRUE],"open labels only"))
print(quality[,lapply(.SD,sum),by = rule,.SDcols = c("retained","eligible","closer_all","closer_filtered","equal")])
fwrite(quality,file.path(out,"open_region_quality.tsv"),sep = "\t")
cat(sum(files$open_rows),"open labels,",nrow(open),"on distinct autosomal peaks. Saved in",out,"\n")
