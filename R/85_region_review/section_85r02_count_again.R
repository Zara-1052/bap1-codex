# 85_region_review/section_85r02_count_again.R
# Can a cumulative sum over individual CpGs recover every 25 kb measurement?
# Unit: a reference CG dyad in a 25 kb mm10 interval, one column per pool.
# Inputs: 01b–c rate and count grids, 45a pool order, 80f coordinates, mm10 FASTA.
# Outputs: 85_region_review/tables/{cg_sums.rds,cg_first_bin.tsv}
# Working directory: research/R
# Rscript 85_region_review/section_85r02_count_again.R

source("85_region_review/regional_measurements.R")
source("shared/measurements.R")
dir.create(region_tables,recursive=TRUE,showWarnings=FALSE)
genome <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"reference_data/mm10.fa")
samples <- read.delim("45_acquisition/tables/libraries.tsv")
expected <- read.delim("45_acquisition/tables/tiles.tsv")
bins <- regional_data()[regional_keys]
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
fields <- c("num_mC","num_hmC","num_modC","num_C","num_total")
labels <- c("M","H","T")

# 1. Use the C of a reference CG on the forward strand. Demand all
# 32 track entries and positive classified depth for all 16 libraries.
# Check the actual reference sequence at every candidate dyad.
position_counts <- function(chr) {
  grid <- read_sites(chr)
  pos <- grid$pos
  stopifnot(identical(dimnames(grid$milli)[[2]],samples$sample_id),!is.unsorted(pos,strictly=TRUE))
  seq <- Rsamtools::scanFa(genome,param=GenomicRanges::GRanges(chr,IRanges::IRanges(1L,mm10_lengths()[chr])))[[1]]
  dyads <- BiocGenerics::start(Biostrings::matchPattern("CG",seq))-1L
  bad <- which(!pos %in% dyads)
  if (length(bad)) stop(chr," unmatched CG at ",pos[bad[1]])
  known <- rowSums(grid$milli>=0L,dims=1L,na.rm=TRUE)==32L
  stopifnot(all(known==grid$common))
  calls <- list()
  for (age in c("P12","adult")) {
    raw <- read_counts(age,chr)
    stopifnot(identical(dimnames(raw)[[2]],samples$sample_id[samples$stage==age]),
              identical(dimnames(raw)[[3]],fields),nrow(raw)==length(pos))
    positive <- (raw[, ,3]+raw[, ,4])>0L
    known <- known & rowSums(positive)==8L
    calls[[age]] <- raw
  }
  stopifnot(sum(known)==expected$dyads[expected$chrom==chr])
  list(pos=pos[known],keep=known,calls=calls)
}

# 2. The cumulative count up to a boundary excludes that boundary.
# Subtracting left from right therefore includes the first site and
# excludes the first site in the next bin. All positions receive one vote.
sum_chromosome <- function(chr) {
  s <- position_counts(chr)
  d <- bins[bins$chrom==chr, ]
  left <- findInterval(d$start,s$pos,left.open=TRUE)
  right <- findInterval(d$end,s$pos,left.open=TRUE)
  d$exact_n <- right-left
  stopifnot(all(d$exact_n>0L))
  for (age in names(s$calls)) {
    raw <- s$calls[[age]][s$keep,,1:4,drop=FALSE]
    stopifnot(min(raw)>=0,all(raw[,,1]+raw[,,2]<=raw[,,3]))
    for (j in 1:8) {
      offset <- j-1L+if (age=="adult") 8L else 0L
      depth <- raw[,j,3]+raw[,j,4]
      for (k in 1:3) {
        fraction <- raw[,j,k]/depth
        cumulative <- c(0,as.numeric(stats::filter(fraction,1,method="recursive")))
        total <- cumulative[right+1L]-cumulative[left+1L]
        d[[paste0(labels[k],offset)]] <- total/d$exact_n*100
      }
      if (chr=="chr1" && offset==8L) {
        index <- (left[1]+1L):right[1]
        example <- data.frame(chrom=chr,start=d$start[1],pos=s$pos[index],
                              raw[index,j, ],depth=depth[index],total_percent=100*fraction[index])
        print(head(example))
        print(c(mean_sites=mean(example$total_percent),cumulative=d$T8[1]))
        write_precise(example,file.path(region_tables,"cg_first_bin.tsv"))
      }
    }
  }
  cat(chr,nrow(d),"regions and",sum(d$exact_n),"measured sites\n")
  d
}

# 3. Retain all libraries including those on regions outside the later
# prediction panel. The 80a calculation used a direct grouped sum.
by_chr <- parallel::mclapply(autosomes,sum_chromosome,mc.cores=workers,mc.preschedule=FALSE)
failed <- which(!vapply(by_chr,is.data.frame,TRUE))
if (length(failed)) stop(autosomes[failed[1]]," ",by_chr[[failed[1]]])
values <- do.call(rbind,by_chr)
stopifnot(!anyDuplicated(values[regional_keys]))
saveRDS(values,file.path(region_tables,"cg_sums.rds"))
cat(nrow(values),"bin counts and",nrow(values)*48,"per-pool measurements in",region_tables,"\n")
