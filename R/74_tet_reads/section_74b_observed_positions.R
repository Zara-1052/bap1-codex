# 74_tet_reads/section_74b_observed_positions.R
# How much common support survives the six-channel requirement?
# Unit: a matched strand or dyad, or a measured event within a P7 stratum.
# Inputs: 69h count archives, 70b tracks and 74a coordinates.
# Outputs: 74_tet_reads/sums/chr*.rds and tables/channel_support.tsv
# Working directory: research/R
# Rscript 74_tet_reads/section_74b_observed_positions.R

suppressPackageStartupMessages(library(dplyr))
source("74_tet_reads/position_sums.R")
source("shared/precision.R")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
out <- Sys.getenv("BAP1_DIRECT_SUMS",file.path(direct_root,"sums"))
counts <- pc_count_root()
dir.create(out,showWarnings=FALSE,recursive=TRUE)
data.table::setDTthreads(1L)
libraries <- read.delim("69_strand_index/tables/run_identities.tsv")
stopifnot(identical(libraries$run,pc_runs))
print(data.frame(run=pc_runs,channel=pc_channels))
# For a selective rebuild specify chromosome names separated by spaces.
chroms <- strsplit(Sys.getenv("BAP1_DIRECT_CHROMS",paste(chromosomes,collapse=" "))," ")[[1]]
stopifnot(all(chroms %in% chromosomes),!anyDuplicated(chroms))

# 1. On chromosome 1 follow an R1 hit through the two strands, the
# pooled counts, the six-channel screen and the signed BS - OxBS.
inspect_core <- function(positions,observations,ref,core) {
  j <- core$index
  i <- j[observations$dyad6$ok[j]][1L]
  if (is.na(i)) stop("No six-channel R1 dyad at the example centers")
  strand <- strand_rows(i)
  cat("Plus C",positions[i],"and minus G",positions[i]+1L,"\n")
  print(observations$strand6$n[strand, ])
  print(observations$strand6$C[strand, ])
  ratios <- observations$dyad6$C[i, ]/observations$dyad6$n[i, ]
  print(ratios)
  print(100*((ratios[2]-ratios[1])-mean(c(ratios[4]-ratios[3],ratios[6]-ratios[5]))))
  print(position_totals(j,observations$dyad6,ref$dyad))
  print(head(stratum_totals(strand_rows(j),observations$strand6,ref)[,1:9]))
}

# 2. The pooled-control comparison adds counts before dividing.
# Using separate controls requires both WT pairs to be measured.
# The stratum analysis instead accepts any measured site with a P7
# value on its other strand. It will match distributions in 74d.
chromosome_sums <- function(chr) {
  profile <- pc_dna(chr)
  reference <- reference_channels(profile)
  members <- direct_sets(chr)
  n <- length(profile$pos)
  positions <- bins <- totals <- list()
  for (mode in direct_modes) {
    raw <- channel_counts(chr,mode,n,counts)
    support <- direct_support(raw)
    if (chr=="chr1" && mode=="r1") inspect_core(profile$pos,support,reference,members[["pc_late core"]])
    totals[[mode]] <- data.frame(chrom=chr,mode=mode,as.list(colSums(raw$n)),
             as.list(vapply(support,function(x) sum(x$ok),0.0)))
    grouped <- lapply(members,group_totals,experiments=support,ref=reference)
    positions[[mode]] <- data.frame(chrom=chr,mode=mode,bind_rows(lapply(grouped,"[[","position")))
    bins[[mode]] <- data.frame(chrom=chr,mode=mode,bind_rows(lapply(grouped,"[[","bins")))
    cat(chr,mode,"covered dyads in all six",sum(support$dyad6$ok),"\n")
    rm(raw,support,grouped)
    invisible(gc())
  }
  saveRDS(list(position=bind_rows(positions),bins=bind_rows(bins),inputs=bind_rows(totals)),
          file.path(out,paste0(chr,".rds")))
  bind_rows(totals)
}

# 3. Repeat for each autosome, retaining the per-chromosome totals
# for later resampling. Zero coverage never becomes a zero fraction.
by_chromosome <- parallel::mclapply(chroms,chromosome_sums,mc.cores=workers,mc.preschedule=FALSE)
failed <- !vapply(by_chromosome,is.data.frame,TRUE)
if (any(failed)) { print(by_chromosome[failed][[1]]); stop("Incomplete on ",paste(chroms[failed],collapse=" ")) }
overall <- bind_rows(by_chromosome)
print(overall %>% group_by(mode) %>% summarise(across(where(is.numeric),sum)))
if (setequal(chroms,chromosomes)) write_precise(overall,file.path(direct_tables,"channel_support.tsv"))
cat("Raw position and stratum sums saved under",out,"\n")
