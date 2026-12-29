# 52_neighbors/section_52e_exact_products.R
# Is opposition at individual CpGs explained by shared read counts?
# Unit: a site in a supported body or one of two paired peak windows.
# Inputs: 01b common grid, 01c counts, 51a fixed region sets.
# Outputs: 52_neighbors/exact/chr*.{tsv,rds}, tables/site_inputs.tsv,
# site_by_chr.tsv.gz and site_support.tsv. Working directory: research/R
# Rscript 52_neighbors/section_52e_exact_products.R

suppressPackageStartupMessages(library(dplyr))
source("51_dyads/positions.R")
source("52_neighbors/exact_products.R")
source("shared/precision.R")
source("shared/decimal_input.R")
tables <- "52_neighbors/tables"
folder <- "52_neighbors/exact"
dir.create(folder,showWarnings=FALSE)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
selected <- c("genes","grid","P20_Q1","P20_Q5","atac_gain","atac_loss","atac_other","ub_gain",
              "ub_other","ub_loss","ac_loss","ring_gain","ring_loss","frank_Early","frank_Late")
panels <- readRDS("51_dyads/tables/panels.rds")
panels <- panels[intersect(names(panels),selected)]
stopifnot(length(panels)==length(selected))
support <- read.delim("01_measurements/tables/aligned.tsv")
data.table::setDTthreads(1L)
sha <- function(file) digest::digest(file=file,algo="sha256")
program <- sha("52_neighbors/section_52e_exact_products.R")

# 1. Hold all eight samples fixed. In addition to keeping the old
# 16-sample intersection, let a new observation in every adult
# library suffice, or demand more coverage and balance.
site_sets <- function(depth,previous) {
  lower <- do.call(pmin,as.data.frame(depth))
  upper <- do.call(pmax,as.data.frame(depth))
  all <- lower>0
  list(intersection=all & previous,adult=all,mean10=all & rowMeans(depth)>=10,
       min2=lower>=2,min5=lower>=5,min10=lower>=10,
       balanced=lower>=5 & upper<=60 & upper<=3*lower)
}

# 2. Compare an unweighted mean of sites to the proportion after
# pooling reads. Genes or windows are still weighted equally. Suppress
# the legacy or corrected terms when a mask cannot support them.
summarize_regions <- function(values,positions,support) {
  observed <- values[,!startsWith(colnames(values),"count_"),drop=FALSE]
  # These two diagnostic columns are sums of within-locus fractions,
  # even though the individual indicators are zero or one. Accumulate
  # rows sequentially in doubles so the 15-digit exchange is exact.
  sequential_total <- function(x) drop(rowsum(x,rep.int(1L,nrow(x)),reorder=FALSE))
  sums <- sequential_total(observed/positions)
  if (support %in% c("min2","min5","min10","balanced")) {
    stopifnot(sums["any_low"]==0)
  } else sums[c("counterterm","corrected")] <- NA_real_
  if (support=="intersection") {
    stopifnot(sums["any_old_missing"]==0)
  } else sums[c("old_shared","old_cross","old_M","old_H")] <- NA_real_
  depth <- values[,paste0("N",0:7),drop=FALSE]
  stopifnot(all(depth>=positions))
  for (key in c("M","H","S")) {
    count <- values[,paste0("count_",key,0:7),drop=FALSE]
    pct <- 100*count/depth
    stopifnot(min(pct)>=0,max(pct)<=100)
    sums[paste0("read_",key,0:7)] <- sequential_total(pct)
  }
  data.frame(n=length(positions),sites=sum(positions),as.list(sums))
}

# 3. Retain the masks and all interval limits for checking exclusions.
# Use fresh counts on each autosome. The .tsv files preserve the
# historical 15-digit handoff to the genome-wide estimates.
measure_exact <- function(chr) {
  np <- reticulate::import("numpy",convert=FALSE)
  old <- read_sites(chr)
  raw <- read_counts("adult",chr)
  stopifnot(identical(dimnames(raw)[[2]],pools$sample_id[9:16]),
      identical(dimnames(raw)[[3]],c("num_mC","num_hmC","num_modC","num_C","num_total")))
  depth <- raw[,,3]+raw[,,4]
  masks <- site_sets(depth,old$common)
  check <- support[support$chrom==chr,]
  stopifnot(sum(masks$adult)==check$adult_new,sum(masks$intersection)==check$both)
  use <- masks$adult
  terms <- at_dyad(raw[use,,1:3],depth[use,],old$milli[use,9:16,])
  rows <- regions <- sizes <- list()
  groups <- lapply(panels,function(x) x[x$chrom==chr,])
  for (method in names(masks)) {
    ok <- masks[[method]]
    stopifnot(all(!ok | use))
    pos <- old$pos[ok]
    bounds <- list()
    for (panel in names(groups)) {
      regions_at_sites <- panel_bounds(pos,groups[[panel]])
      for (window in names(regions_at_sites))
        bounds[[paste(panel,window)]] <- data.frame(panel,window,regions_at_sites[[window]])
    }
    index <- bind_rows(bounds)
    regions[[method]] <- index
    observed <- index[index$keep,]
    sizes[[method]] <- data.frame(chrom=chr,support=method,eligible=sum(ok),windows=nrow(index),
                                   retained=nrow(observed))
    sums <- window_totals(terms,ok[use],observed,np)
    for (label in names(bounds)) {
      key <- bounds[[label]][1,c("panel","window")]
      i <- which(observed$panel==key$panel & observed$window==key$window)
      if (!length(i)) next
      estimate <- summarize_regions(sums[i,,drop=FALSE],observed$n[i],method)
      rows[[paste(method,label)]] <- data.frame(chrom=chr,key,support=method,estimate)
    }
    cat(chr,method,length(pos),"sites,",nrow(observed),"windows\n")
  }
  path <- file.path(folder,paste0(chr,".tsv"))
  write_precise(bind_rows(rows),path,15)
  saveRDS(list(masks=masks,regions=regions),file.path(folder,paste0(chr,".rds")))
  list(file=data.frame(chrom=chr,sha=sha(path),code=program),counts=bind_rows(sizes))
}
results <- parallel::mclapply(autosomes,measure_exact,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(results,is.list,TRUE))
if (length(bad)) stop(autosomes[bad[1]]," ",results[[bad[1]]])
index <- bind_rows(lapply(results,"[[","file"))
responses <- bind_rows(lapply(autosomes,function(chr)
       tsv_decimal(file.path(folder,paste0(chr,".tsv")))))
write_precise(index,file.path(tables,"site_inputs.tsv"))
write_precise(bind_rows(lapply(results,"[[","counts")),file.path(tables,"site_support.tsv"))
write_precise(responses,file.path(tables,"site_by_chr.tsv.gz"),14)
saveRDS(responses,file.path(tables,"site_by_chr.rds"))
cat(nrow(responses),"panel and window summaries saved in",tables,"\n")
