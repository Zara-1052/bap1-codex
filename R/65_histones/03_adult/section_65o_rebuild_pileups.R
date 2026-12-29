# 65_histones/03_adult/section_65o_rebuild_pileups.R
# Which fragment rules reproduce the heights and areas in adult SEACR files?
# Unit    One measured peak by same-mark public library and fragment class.
# Inputs  65n assignments, 65n2 candidates and sampled rows, retained proper pairs.
# Outputs 65_histones/03_adult/tables/pileups/<accession>.rds with sampled
#         peaks, every chr11/19 peak, autosomal maxima and library checks.
# From research/R in mariner_env run
# Rscript 65_histones/03_adult/section_65o_rebuild_pileups.R

suppressPackageStartupMessages(library(IRanges))
source("shared/formats.R")
source("65_histones/03_adult/seacr_pileup.R")
folder <- "65_histones/03_adult/tables"
out <- file.path(folder,"pileups")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
samples <- read.delim(file.path(folder,"libraries.tsv"))
assignment <- read.delim(file.path(folder,"readcount_map.tsv"))
sampled <- read.delim(file.path(folder,"sampled_peaks.tsv.gz"))
eligible <- readRDS(file.path(folder,"eligible_peaks.rds"))
genome <- read.table("/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10.chrom.sizes",
                     col.names=c("chrom","bp"))
autosomes <- paste0("chr",1:19)
sizes <- setNames(genome$bp,genome$chrom)
lower_cutoffs <- c("SRR37101558","SRR37101543","SRR37101573")
# To repeat a particular measurement, supply one mark in HISTONE_ASSAY
# or a comma-separated list of accessions in HISTONE_LIBRARY.
assay <- Sys.getenv("HISTONE_ASSAY","all")
selected <- Sys.getenv("HISTONE_LIBRARY","")
if (assay!="all") samples <- samples[samples$mark==assay,]
if (nzchar(selected)) samples <- samples[samples$run %in% strsplit(selected,",")[[1]],]
stopifnot(nrow(samples)>0L)
data.table::setDTthreads(1L)
arrow <- reticulate::import("pyarrow",convert=FALSE)
arrow$set_cpu_count(1L)
arrow$set_io_thread_count(1L)

# 1. Form two separate identity tests. Score the auditor's sample
# against every public library of the same mark. On chr11 and chr19
# independently evaluate every peak in all same-mark control files.
# The read-count assignment determines the expected file when we
# compare fragmentation rules across the rest of the autosomes.
targets <- function(sample) {
  own <- assignment$sid[match(sample$run,assignment$count_assigned_run)]
  fields <- c("mark","sid","chrom","line","start","end","auc","maxsig",
              "rs","re","open_end","n_pieces")
  draws <- sampled[sampled$mark==sample$mark,c(fields,"score_order")]
  all <- eligible[startsWith(names(eligible),paste0(sample$mark,"_"))]
  control <- do.call(rbind,lapply(all,function(d) d[d$chrom %in% c("chr11","chr19"),fields]))
  genome <- all[[paste(sample$mark,own,sep="_")]][fields]
  stopifnot(nrow(genome)>0L,nrow(draws)==500L*length(all))
  list(own=own,draws=draws,control=control,genome=genome)
}

# 2. Measure one chromosome. The sparse sweep tests both the full
# interval and the high region. The second method uses every fragment
# start. It should agree for all peaks of the assigned file.
one_chromosome <- function(d,chr,t,extra) {
  x <- t$draws[t$draws$chrom==chr,]
  test <- t$control[t$control$chrom==chr,]
  y <- t$genome[t$genome$chrom==chr,]
  chr_test <- chr %in% c("chr11","chr19")
  classes <- fragment_classes(d$left,d$span,d$mapq)
  regions <- rbind(x[names(y)],test,y)
  relevant <- informative(d$left,d$left+d$span,regions)
  results <- list()
  for (variant in names(classes)) {
    keep <- classes[[variant]] & relevant
    cov <- coverage_at_peaks(d$left,d$span,keep,sizes[[chr]])
    if (nrow(x)) {
      value <- interval_summary(cov,x)
      x[[paste0(variant,"_reg")]] <- value$mx
      x[[paste0(variant,"_peak")]] <- value$whole_max
      if (variant=="all_dup") x$auc_all_dup <- value$sm
    }
    if (chr_test) {
      b <- if (variant=="all_dup") test else test[test$sid==t$own,]
      results[[variant]] <- data.frame(b,variant,interval_summary(cov,b))
    }
    if (nrow(y)) {
      height <- point_max(d$left[keep],d$left[keep]+d$span[keep],y$rs,y$re)
      sweep <- viewMaxs(Views(cov,start=y$rs+1L,end=y$re))
      if (any(height!=sweep)) {
        print(head(y[height!=sweep,])); stop("Point and interval methods disagree on ",chr)
      }
      y[[variant]] <- height
    }
  }
  # The lower cutoffs test three named libraries at every autosomal peak.
  if (extra && nrow(y)) for (q in c(1L,2L,10L)) {
    k <- relevant & d$mapq>=q
    y[[paste0("q",q)]] <- point_max(d$left[k],d$left[k]+d$span[k],y$rs,y$re)
  }
  list(sampled=if (nrow(x)) x else NULL,control=do.call(rbind,results),
       maxima=if (nrow(y)) y else NULL,
       duplicates=sum(!classes$all_dedup),short=sum(classes$lt120_dup))
}

# 3. Keep pairs intact across Parquet row groups. Assemble one
# chromosome at a time after checking the original order of pairs.
measure <- function(sample) {
  if (digest::digest(sample$path,file=TRUE,algo="sha256")!=sample$sha256)
    stop("Unexpected paired file for ",sample$run)
  f <- read_parquet(sample$path,c("ch","left","span","mapq"))
  stopifnot(nrow(f)==sample$autosomes,!anyNA(f),all(f$ch %in% 1:19))
  ordered <- !is.unsorted(f$ch) && !is.unsorted(f$ch*2^28+f$left)
  by_chr <- split(seq_len(nrow(f)),factor(f$ch,levels=1:19))
  t <- targets(sample)
  pieces <- lapply(seq_along(autosomes),function(i) {
    fragment <- f[by_chr[[i]],]
    one_chromosome(fragment,autosomes[i],t,sample$run %in% lower_cutoffs)
  })
  duplicates <- sum(vapply(pieces,"[[",numeric(1),"duplicates"))
  small <- sum(vapply(pieces,"[[",numeric(1),"short"))
  qc <- data.frame(mark=sample$mark,run=sample$run,public_name=sample$public_name,
       date=sample$date,spots=sample$spots,fragments=nrow(f),fragments_per_spot=nrow(f)/sample$spots,
       sorted_input=ordered,mapq_lt30=sum(f$mapq<30L),mapq0=sum(f$mapq==0L),
       lt120_fraction=small/nrow(f),dup_fraction=duplicates/nrow(f),path=sample$path)
  list(library=qc,expected=t$own,sampled=do.call(rbind,lapply(pieces,"[[","sampled")),
       control=do.call(rbind,lapply(pieces,"[[","control")),
       maxima=do.call(rbind,lapply(pieces,"[[","maxima")))
}

# 4. Examine one example before repeating the calculation.
save_result <- function(result) {
  file <- file.path(out,paste0(result$library$run,".rds"))
  saveRDS(result,file)
  cat(format(Sys.time()),result$library$public_name,nrow(result$maxima),"peak maxima in",file,"\n")
}
first <- measure(samples[1,])
print(first$library)
print(head(first$maxima[c("chrom","rs","re","maxsig","all_dup","all_dedup","lt120_dup")]))
save_result(first)
for (i in seq_len(nrow(samples))[-1L]) save_result(measure(samples[i,]))
