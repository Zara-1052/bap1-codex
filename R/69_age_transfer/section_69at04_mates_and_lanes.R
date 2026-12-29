# 69_age_transfer/section_69at04_mates_and_lanes.R
# Which CpGs remain on identical support across mates or across lanes?
# Unit    One target from 56a, both sides in each of four Laas libraries.
# Inputs  69gd05 all-event panels, corresponding totals and laboratory target list.
# Outputs 69_age_transfer/tables/{laas_channels.rds,laas_link.tsv.gz,laas_support.tsv}.
# From research/R in mariner_env run   Rscript 69_age_transfer/section_69at04_mates_and_lanes.R

source("shared/precision.R")
panels <- Sys.getenv("BAP1_GRANULE_PANELS","69_granule_dna/panels")
tables <- Sys.getenv("BAP1_GRANULE_REPORTS","69_granule_dna/tables")
out <- "69_age_transfer/tables"
panel <- readRDS("56_direction/tables/em_panel.rds")
summary <- read.delim(file.path(tables,"support_all.tsv"))
manifest <- read.delim(file.path(tables,"counts_all.tsv"))
rules <- c("main","r1","r2","lane1","lane2")
chemistry <- c("P7_BS","P7_OxBS","P21_BS","P21_OxBS")
screens <- c("11","12","21","22")

# 1. Match forward C coordinates separately in each chromosome. Leave
# background-only targets without a Laas row at zero coverage. Failing
# a common depth criterion is different from observing no retained C.
shape <- c(nrow(panel),4L,2L,2L)
channels <- setNames(lapply(rules,function(rule)
  array(0L,shape,dimnames=list(NULL,chemistry,c("plus","minus"),c("T","C")))),rules)
link <- rep(NA_integer_,nrow(panel))
checks <- list()
for (chr in unique(panel$chrom)) {
  targets <- readRDS(file.path(panels,"targets",paste0(chr,".rds")))
  path <- file.path(panels,"all",paste0(chr,".rds"))
  stopifnot(digest::digest(file=path,algo="sha256")==manifest$sha256[manifest$chrom==chr])
  counts <- readRDS(path)
  stopifnot(identical(dimnames(counts)[[3]],chemistry),!anyDuplicated(targets$pos),
            length(targets$pos)==manifest$sites[manifest$chrom==chr])
  rows <- which(panel$chrom==chr)
  j <- match(panel$pos0[rows],targets$pos)
  link[rows] <- j
  use <- which(!is.na(j))
  for (rule in rules) {
    measured <- counts[rule,,,,]
    for (k in seq_along(chemistry)) {
      test <- measured[,k,,]
      row <- summary[summary$chrom==chr & summary$rule==rule &
                      paste(summary$stage,summary$chem,sep="_")==chemistry[k],]
      stopifnot(nrow(row)==1L,sum(test)==row$unique_calls,sum(test[,,"C"])==row$retained,
                sum(test[,"plus",])==row$plus,sum(test[,"minus",])==row$minus)
      checks[[length(checks)+1L]] <- data.frame(chrom=chr,rule,library=chemistry[k],
           sites=length(j),matched=length(use),calls=sum(test),target_calls=sum(test[j[use],,]))
    }
    channels[[rule]][rows[use],,,] <- measured[j[use],,,]
  }
}
tail_fields <- c(paste0("gain",screens),paste0("loss",screens))
stopifnot(all(!is.na(link)==(rowSums(panel[tail_fields])>0L)))
print(head(panel[is.na(link),1:7]))
print(head(panel[!is.na(link),1:7]))

# 2. Keep the raw four channels separate. Calculate plus minus reverse
# in each assay before forming the signed difference between treatments.
raw_gaps <- function(a) {
  n <- a[,,,"C"]+a[,,,"T"]
  y <- 100*a[,,,"C"]/n
  y[n==0L] <- NA_real_
  side <- pmin(n[,,"plus"],n[,,"minus"])
  minimum <- pmin(side[,1],side[,2],side[,3],side[,4])
  list(gap=y[,,"plus"]-y[,,"minus"],depth=minimum)
}
external <- lapply(channels,raw_gaps)
depths <- vapply(external,"[[",integer(nrow(panel)),"depth")
link_table <- data.frame(panel[c("chrom","pos0")],external_chr_row=link,depths)
stopifnot(all(depths[is.na(link),]==0L))
print(colSums(depths>=1L))
print(table(both_mates=pmin(depths[,"r1"],depths[,"r2"])>=1L,
            both_lanes=pmin(depths[,"lane1"],depths[,"lane2"])>=1L))
write_precise(link_table,file.path(out,"laas_link.tsv.gz"))
write_precise(do.call(rbind,checks),file.path(out,"laas_support.tsv"))
saveRDS(external,file.path(out,"laas_channels.rds"))
cat("Saved primary, two mate and two lane measurements in",out,"\n")
