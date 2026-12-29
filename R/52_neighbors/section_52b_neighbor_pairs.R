# 52_neighbors/section_52b_neighbor_pairs.R
# At similar starting levels of total modification, do neighboring
# CpGs with different shares have different Bap1 responses?
# Unit: a high/low share pair within a single eligible element.
# Inputs: 52a exact sites, 51j region assignments.
# Outputs: 52_neighbors/pairs/*.rds and *.tsv.gz, tables/nearby_inputs.tsv,
# nearby_by_chr.tsv.gz and pair_flow.tsv.gz. Working directory: research/R
# Rscript 52_neighbors/section_52b_neighbor_pairs.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
source("52_neighbors/pair_measurements.R")
root <- "52_neighbors"
tables <- file.path(root,"tables")
folder <- file.path(root,"pairs")
dir.create(folder,showWarnings=FALSE)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
sources <- read.delim(file.path(tables,"sites_with_counts.tsv"))
windows <- read.delim("51_dyads/tables/conditional_inputs.tsv")
data.table::setDTthreads(1L)
sha <- function(file) digest::digest(file=file,algo="sha256")
program <- sha(file.path(root,"section_52b_neighbor_pairs.R"))

# 1. For one chromosome inspect the distinction between coverage and
# eligibility. An untyped modified read contributes to S, while an
# unmeasured site can never enter the comparison.
probe <- readRDS(file.path(root,"counts/chr12.rds"))
quantities <- raw_percent(probe)
print(data.frame(pos=probe$pos[!quantities$complete],quantities$n[!quantities$complete,,drop=FALSE]))
trial <- responses(probe,quantities,tests$batch1)
print(head(trial$values[trial$valid,c("WT_train_S","WT_train_share","adult_S","adult_unresolved")]))

# 2. Look up the held-aside control measurements in every window and
# require a share gap of at least 20 points but at most five points
# separation in total. The 1e-8 allowance is in the original definition.
compare_window <- function(chr,panel,window,pair,sites,d,values,minimum) {
  x <- values$values
  use <- values$valid[sites$index]
  r <- sites$region[use]
  where <- sites$index[use]
  index <- candidate_pairs(r,d$pos[where])
  left <- where[index$a]
  right <- where[index$b]
  gap <- x[left,"WT_train_share"]-x[right,"WT_train_share"]
  keep <- abs(gap)>=20-1e-8 & abs(x[left,"WT_train_S"]-x[right,"WT_train_S"])<=5+1e-8
  center <- r[index$a[keep]]
  high <- ifelse(gap[keep]>0,left[keep],right[keep])
  low <- ifelse(gap[keep]>0,right[keep],left[keep])
  labels <- select_pairs(d,high,low,center,x,minimum)
  header <- data.frame(panel,window,chrom=chr,pair)
  flow <- data.frame(header,sites=length(use),eligible=sum(use),candidates=length(gap),
                      selected=sum(keep),primary=sum(labels$near200))
  # Retain all qualifying coordinates. Restriction flags are aligned
  # with those coordinates. A pair can pass multiple sensitivity tests.
  membership <- list(center=center,high=d$pos[high],low=d$pos[low],keep=labels)

  # 3. A region with ten pairs and a region with one pair each get
  # total weight one. Preserve the per-element high-minus-low estimates
  # from the main <=200 bp test for direct count verification.
  totals <- list()
  details <- NULL
  for (rule in names(labels)) {
    i <- labels[[rule]]
    if (!any(i)) next
    a <- high[i]
    b <- low[i]
    mid <- center[i]
    locus <- unique(mid)
    id <- match(mid,locus)
    n <- tabulate(id)
    weight <- 1/n[id]
    first <- cbind(x[a,,drop=FALSE],distance=abs(d$pos[a]-mid))
    second <- cbind(x[b,,drop=FALSE],distance=abs(d$pos[b]-mid))
    stopifnot(all(is.finite(first)),all(is.finite(second)),all(diff(locus)>0),
              max(abs(rowsum(weight,id)-1))<1e-10)
    means <- rbind(drop(crossprod(weight,first)),drop(crossprod(weight,second)))
    totals[[rule]] <- data.frame(header,rule,n=length(locus),pairs=length(a),
        gap_sum=sum(weight*abs(d$pos[a]-d$pos[b])),role=c("high","low"),means,row.names=NULL)
    if (rule=="near200") {
      difference <- rowsum((first-second)*weight,id,reorder=FALSE)
      details <- data.frame(difference,center=locus,n_pairs=n,header,row.names=NULL)
    }
  }
  list(sums=bind_rows(totals),details=details,flow=flow,pairs=membership)
}

# 4. Identify every participating pool and rerun all six comparisons.
# The 13-digit chromosome exchange used by 52c is stored separately
# from the exact coordinate lists and unrounded local contrasts.
by_chromosome <- function(chr) {
  record <- sources[sources$chrom==chr,]
  input <- file.path(root,"counts",paste0(chr,".rds"))
  stopifnot(record$sha256==sha(input))
  d <- readRDS(input)
  counts <- raw_percent(d)
  input_rows <- windows[windows$chrom==chr,]
  groups <- lapply(seq_len(nrow(input_rows)),function(k) {
    item <- input_rows[k,]
    path <- file.path("51_dyads/matches",paste0(item$panel,"_",chr,"_",item$window,".rds"))
    stopifnot(item$sha256==sha(path))
    x <- readRDS(path)
    index <- match(x$dyad,d$pos)
    stopifnot(!anyNA(index),all(d$pos[index]==x$dyad))
    list(region=x$region,index=index)
  })
  results <- list()
  for (pair in names(tests)) {
    y <- responses(d,counts,tests[[pair]])
    for (k in seq_along(groups)) {
      panel <- input_rows$panel[k]
      window <- input_rows$window[k]
      results[[paste(panel,window,pair)]] <- compare_window(chr,panel,window,pair,groups[[k]],d,y,counts$minimum)
    }
  }
  sums <- bind_rows(lapply(results,"[[","sums"))
  detail <- bind_rows(lapply(results,"[[","details"))
  flow <- bind_rows(lapply(results,"[[","flow"))
  address <- file.path(folder,paste0(chr,"_pairs.rds"))
  elements <- file.path(folder,paste0(chr,".rds"))
  total <- file.path(folder,paste0(chr,".tsv.gz"))
  saveRDS(lapply(results,"[[","pairs"),address)
  saveRDS(detail,elements)
  write_precise(sums,total,13)
  cat(chr,nrow(detail),"element comparisons",sum(flow$primary),"primary pair occurrences\n")
  list(files=data.frame(chrom=chr,sha=sha(total),intervals=sha(elements),code=program,source=record$sha256,
                        pairs=sha(address)),flow=flow)
}
jobs <- parallel::mclapply(sources$chrom,by_chromosome,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(jobs,is.list,TRUE))
if (length(bad)) stop(sources$chrom[bad[1]]," ",jobs[[bad[1]]])
manifest <- bind_rows(lapply(jobs,"[[","files"))
flow <- bind_rows(lapply(jobs,"[[","flow"))
totals <- bind_rows(lapply(manifest$chrom,function(chr)
      data.table::fread(file.path(folder,paste0(chr,".tsv.gz")),data.table=FALSE)))
write_precise(manifest,file.path(tables,"nearby_inputs.tsv"))
write_precise(flow,file.path(tables,"pair_flow.tsv.gz"))
write_precise(totals,file.path(tables,"nearby_by_chr.tsv.gz"),12)
saveRDS(totals,file.path(tables,"nearby_by_chr.rds"))
cat(nrow(totals),"chromosome-role records saved in",tables,"\n")
