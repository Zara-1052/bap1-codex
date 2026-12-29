# 24_scale/section_24c2_depth.R
# Is coverage per fragment different between genotypes?
# Unit: a retained fragment, then a library within a collection.
# Inputs: adult public H2AK119ub fragments, 22a labels, 22d midpoint files
# and both sets of 24c coverage vectors.
# Outputs: tables/trace/library_stats.tsv, depth_bias.tsv and
# chromosome-level reconciliations, including the unfiltered coverage.
# Working directory: research/R
# Rscript 24_scale/section_24c2_depth.R

library(data.table)
setDTthreads(1L)
source("shared/formats.R")
source("shared/precision.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
out <- "24_scale/tables/trace"
coverage <- Sys.getenv("BAP1_SCALE_BINS",file.path(out,"coverage"))
labels <- "22_ubiquitin/tables/labels"
midpoints <- "22_ubiquitin/tables/midpoints"
public <- fread("20_fragments/tables/public_metadata.tsv",colClasses=list(character="collection_date"))
libraries <- public[startsWith(public_name,"H2AK119ubLate"),
                    .(srr=run_accession,public_name,collection_date)]
libraries[,lib:=sub("H2AK119ubLate","",public_name)]
stopifnot(nrow(libraries)==12L,!anyDuplicated(libraries$lib))

# 24c2.1  Count readable bins directly inside the two ends of a fragment ----
# As a separate measurement, count the right central midpoint exactly
# once. This catches a shift of half a bin or a wrong denominator.
readable <- lapply(1:19,function(j) {
  readRDS(file.path(labels,paste0("chr",j,".rds")))$lab!=7L
})
by_chromosome <- list()
for (i in seq_len(nrow(libraries))) {
  sample <- libraries[i]
  path <- file.path(work,"retained/fragments",paste0(sample$srr,".parquet"))
  records <- as.data.table(read_parquet(path,c("ch","left","span","mapq")))
  rows <- split(seq_len(nrow(records)),records$ch)
  results <- list()
  for (j in 1:19) {
    chr <- paste0("chr",j)
    d <- records[rows[[as.character(j)]]]
    keep <- d$mapq>=30L
    keep[keep] <- !duplicated(d[keep,.(left,span)])
    usable <- readable[[j]]
    ranges <- c(0L,cumsum(usable))
    first <- d$left%/%50L
    after <- (d$left+d$span-1L)%/%50L+1L
    inside <- ranges[after+1L]-ranges[first+1L]
    center <- (d$left[keep]+d$span[keep]%/%2L)%/%50L+1L
    profile <- tabulate(center,nbins=length(usable))
    earlier <- readRDS(file.path(midpoints,paste0(sample$srr,"_",chr,".rds")))
    touched <- readRDS(file.path(coverage,paste0(sample$lib,"_",chr,".rds")))
    stopifnot(identical(profile,earlier),sum(touched$frag_all[usable])==sum(inside),
              sum(touched$frag_q30u[usable])==sum(inside[keep]),
              sum(touched$frag_q30u)==sum((after-first)[keep]))
    results[[chr]] <- data.table(srr=sample$srr,chrom=chr,n_all=nrow(d),n_unique=sum(keep),
       n_bins=length(usable),n_readable_mid=sum(profile[usable]),cov_all=sum((after-first)[keep]),
       cov_readable_total=sum(inside[keep]),unfiltered_coverage=sum(inside),span=sum(as.double(d$span[keep])))
  }
  by_chromosome[[i]] <- rbindlist(results)
  cat(format(Sys.time()),sample$lib,"checked every midpoint bin and both coverage totals\n")
  rm(records,rows)
  gc()
}
chromosomes <- rbindlist(by_chromosome)
write_precise(chromosomes,file.path(out,"depth_reconciliation.tsv"))

# 24c2.2  Estimate the size of the length term in mutant minus control ----
# The signed difference of mean log2 bins per fragment is exactly the
# bias introduced by replacing the coverage denominator with the number
# of fragments when calculating the date effect on the log scale.
library_depth <- chromosomes[,.(n_all=sum(n_all),n_unique=sum(n_unique),
       n_readable_mid=sum(n_readable_mid),cov_all_per_frag=sum(cov_all)/sum(n_unique),
       cov_readable_per_frag=sum(cov_readable_total)/sum(n_unique),
       cov_readable_total=sum(cov_readable_total),mean_span=sum(span)/sum(n_unique)),by=srr]
stats <- merge(library_depth,libraries[,!c("lib")],by="srr")
print(stats)
write_precise(stats,file.path(out,"library_stats.tsv"))
fields <- c("cov_readable_per_frag","cov_all_per_frag","mean_span")
stats[,mutant:=grepl("Mut",public_name)]
bias <- stats[,lapply(.SD,function(x)mean(log2(x[mutant]))-mean(log2(x[!mutant]))),
              by=.(date=collection_date),.SDcols=fields][order(date)]
bias <- rbind(bias,bias[,c(list(date="mean"),lapply(.SD,mean)),.SDcols=fields])
print(bias)
write_precise(bias,file.path(out,"depth_bias.tsv"))
cat("Saved depth and length differences in",out,"\n")
