# 26_background/section_26d_bounds.R
# Which megabases set a low upper limit on uniformly distributed background?
# Unit: a full 1 Mb window in an adult H2AK119ub preparation.
# Inputs: 26a territory and MAPQ 30 unique midpoint profiles.
# Outputs: tables/bounds/ per-window enrichment, quantiles by library and
# the sensitivity to exclusion endpoints and the readability cutoff.
# Working directory: research/R
# Rscript 26_background/section_26d_bounds.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
folder <- "26_background/tables/windows"
out <- "26_background/tables/bounds"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
windows <- fread(file.path(folder,"territory.tsv"))
libraries <- fread("22_ubiquitin/tables/library_key.tsv")[input=="public" & mark=="ub"]
thresholds <- c(.45,.55,.65)
mb_bins <- 20000L

# 26d.1  Compare one control's read share with each window's area ----
# If background fraction b were uniform and biological signal were
# nonnegative, expected enrichment could never be below b. Individual
# observed minima remain noisy. Show the lower quantiles as diagnostics.
example <- libraries[library=="H2AK119ubLateCtrl1"]
first <- readRDS(file.path(folder,paste0(example$srr,".rds")))
stopifnot(identical(first$chrom,windows$chrom),identical(first$mb,windows$mb))
first[,share:=cre_readable/sum(cre_readable)]
first[,area:=windows$cre_readable/sum(windows$cre_readable)]
print(head(first[area>0,.(chrom,mb,share,area,enrichment=share/area)]))

# 26d.2  Normalize over all readable windows before filtering ----
# A partial chromosome-end window still contributes to the two totals.
# Keep the original inclusive Cre exclusion and the BED convention separate.
bounds <- profiles <- list()
for (rule in c("cre","bed")) {
  field <- paste0(rule,"_readable")
  area <- windows[[field]]/sum(windows[[field]])
  for (i in seq_len(nrow(libraries))) {
    record <- libraries[i]
    counts <- readRDS(file.path(folder,paste0(record$srr,".rds")))
    stopifnot(identical(counts$chrom,windows$chrom),identical(counts$mb,windows$mb))
    share <- counts[[field]]/sum(counts[[field]])
    for (minimum in thresholds) {
      keep <- windows$bins==mb_bins & windows[[field]]>=minimum*windows$bins
      observed <- share[keep]/area[keep]
      id <- paste(rule,record$name,minimum)
      quantiles <- quantile(observed,c(0,.005,.01,.05,.5),names=FALSE)
      bounds[[id]] <- data.table(rule,thresh=minimum,name=record$name,genotype=record$genotype,
             n_windows=sum(keep),min=quantiles[1],p0.5=quantiles[2],p1=quantiles[3],
             p5=quantiles[4],median=quantiles[5])
      profiles[[id]] <- data.table(rule,thresh=minimum,name=record$name,chrom=windows$chrom[keep],
                         mb=windows$mb[keep],share=share[keep],territory=area[keep],enrichment=observed)
    }
  }
}
summary <- rbindlist(bounds)
data <- rbindlist(profiles)
print(summary[thresh==.55,.(n=unique(n_windows),lower=mean(min),one_percent=mean(p1),
                            five_percent=mean(p5)),by=.(rule,genotype)])
compare <- dcast(summary,thresh+name+genotype~rule,value.var=c("n_windows","min","p1","p5"))
compare[,change:=p1_bed-p1_cre]
write_precise(summary,file.path(out,"library_quantiles.tsv"))
write_precise(data,file.path(out,"window_enrichment.tsv.gz"))
write_precise(compare,file.path(out,"endpoint_sensitivity.tsv"))
cat("Saved each candidate bound and window in",out,"\n")
