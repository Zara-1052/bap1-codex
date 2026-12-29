# 63_chromatin_identity/section_63t_historical_pairs.R
# Why did the initial RING1B read counts suggest a different conclusion?
# Unit    One pair of laboratory libraries with reads, or distinct read-one templates.
# Inputs  63a RING1B BAM paths, 63s adult public H2AK119ub and 63b flank boundaries.
# Outputs 63_chromatin_identity/initial/{ring1b_reads,ring1b_dedup_counts,pair_odds,ring1b_dedup_pair_odds}.tsv.
# From research/R in mariner_env run   Rscript 63_chromatin_identity/section_63t_historical_pairs.R

source("shared/precision.R")
source("63_chromatin_identity/locus_windows.R")
source("63_chromatin_identity/bap1_fragments.R")
source("63_chromatin_identity/retention.R")
out <- "63_chromatin_identity/initial"
libraries <- read.delim("63_chromatin_identity/tables/libraries.tsv")
bams <- subset(libraries,source=="bam" & mark=="RING1B")
bams <- bams[order(bams$rep),]
stopifnot(identical(bams$rep,c(1:6,9:10)))
labels <- c("RING1B p1 (260810 idx1 vs idx2, Ring1Bmut1)","RING1B p2 (idx3 vs idx4, Ring1Bmut2)",
            "RING1B p3 (idx5 vs idx6, Ring1Bmut3)","RING1B p4 (260430 idx9 vs idx10, Ring1Bmut4)")
data.table::setDTthreads(1L)

# 1. The first tally queried one continuous 10 kb flank on either
# side. A read spanning the boundary between Ldist and prom counts
# once here. The split read tally in 63c counts it in both parts.
windows <- data.frame(start=c(31254032L,31243400L,31257400L),end=c(31256791L,31253400L,31267400L))
reads <- dedup <- scan <- lanes <- list()
for (i in seq_len(nrow(bams))) {
  path <- bams$path[i]
  pair <- paste0("p",ceiling(i/2))
  counts <- vapply(seq_len(nrow(windows)),function(j) {
    x <- scan_interval(path,"chr14",windows$start[j],windows$end[j],c("mapq","flag"))
    c(q0=sum(bitwAnd(x$flag,3844L)==0L),q30=sum(usable_read(x)))
  },numeric(2))
  core <- counts["q30",1]
  flank <- sum(counts["q30",2:3])
  reads[[i]] <- data.frame(bam=basename(path),q0_core=counts["q0",1],q0_flank=sum(counts["q0",2:3]),
                          q30_core=core,q30_flank=flank,q30_core_ratio=core/(core+flank))

  # 2. Reconstruct the revised count. Keep read one with proper-pair
  # flag and MAPQ 30, then collapse endpoints once across the entire
  # padded interval. This revision imposed no additional length limit.
  x <- scan_interval(path,"chr14",31242400L,31268400L,c("pos","mpos","flag","mapq","isize","qname"))
  use <- which(bitwAnd(x$flag,66L)==66L & bitwAnd(x$flag,2304L)==0L & x$mapq>=30L)
  keys <- unique(data.frame(left=pmin(x$pos[use],x$mpos[use])-1L,span=abs(x$isize[use])))
  mid <- keys$left+keys$span%/%2L
  per_window <- vapply(seq_len(nrow(windows)),function(j)
    sum(mid>=windows$start[j] & mid<windows$end[j]),0)
  dedup[[i]] <- data.frame(pair,genotype=bams$label[i],index=bams$rep[i],core=per_window[1],
    flank=sum(per_window[2:3]),read1_records=length(use),unique_fragments=nrow(keys),bam=basename(path))
  lane <- table(sub("^[^:]+:[^:]+:([^:]+:[^:]+):.*","\\1",x$qname))
  lanes[[i]] <- data.frame(library=bams$library[i],lane=names(lane),reads=as.vector(lane))
}
reads <- do.call(rbind,reads)
dedup <- do.call(rbind,dedup)
print(dedup[c("pair","genotype","read1_records","unique_fragments","core","flank")])
write_precise(reads,file.path(out,"ring1b_reads.tsv"))
write_precise(dedup,file.path(out,"ring1b_dedup_counts.tsv"))
write_precise(do.call(rbind,lanes),file.path(out,"ring1b_lanes.tsv"))

# 3. In this earlier audit the point estimate as well as the interval
# was conditional on the 2 x 2 table margins. The pooled odds ratio
# uses the summed counts. It is distinct from the paired estimate in 63k.
conditional_test <- function(label,mut_core,mut_flank,ctrl_core,ctrl_flank) {
  test <- retained_odds(mut_core,mut_flank,ctrl_core,ctrl_flank,conditional=TRUE)
  data.frame(pair=label,mut_core,mut_flank,ctrl_core,ctrl_flank,
             odds_ratio=test[1],lo=test[2],hi=test[3],row.names=NULL)
}
historical <- corrected <- list()
for (i in 1:4) {
  m <- 2L*i
  c <- m-1L
  historical[[i]] <- conditional_test(labels[i],reads$q30_core[m],reads$q30_flank[m],
                                      reads$q30_core[c],reads$q30_flank[c])
  corrected[[i]] <- conditional_test(paste0("p",i),dedup$core[m],dedup$flank[m],
                                     dedup$core[c],dedup$flank[c])
}
m <- dedup$genotype=="mut"
corrected[[5]] <- conditional_test("all",sum(dedup$core[m]),sum(dedup$flank[m]),
                                    sum(dedup$core[!m]),sum(dedup$flank[!m]))

# 4. Compare the original Ctrl3 fragment table with controls and the
# same-date mutant pair. Repeat the three comparisons after collapse.
ub <- subset(read.delim(file.path(out,"fragment_coverage.tsv")),startsWith(library,"H2AK119ubLate"))
ub_tests <- function(d) {
  tests <- list()
  choose <- function(ids) {
    x <- d[match(paste0("H2AK119ubLate",ids),d$library),]
    stopifnot(!anyNA(x$core))
    c(sum(x$core),sum(x$flank))
  }
  ctrl3 <- choose("Ctrl3")
  ctrl4 <- choose("Ctrl4")
  others <- choose(paste0("Ctrl",c(1,2,4,5,6)))
  mut34 <- choose(c("Mut3","Mut4"))
  rbind(conditional_test("H2AK119ub Ctrl3 vs Ctrl4 (same date 2024-07-25)",ctrl3[1],ctrl3[2],ctrl4[1],ctrl4[2]),
        conditional_test("H2AK119ub Ctrl3 vs other five controls",ctrl3[1],ctrl3[2],others[1],others[2]),
        conditional_test("H2AK119ub Mut3+Mut4 vs Ctrl4 (2024-07-25)",mut34[1],mut34[2],ctrl4[1],ctrl4[2]))
}
before <- rbind(do.call(rbind,historical),ub_tests(subset(ub,version=="historical")))
after <- do.call(rbind,corrected)
print(before)
print(after)
write_precise(before,file.path(out,"pair_odds.tsv"))
write_precise(after,file.path(out,"ring1b_dedup_pair_odds.tsv"))
write_precise(ub_tests(subset(ub,version=="collapsed")),file.path(out,"ub_dedup_pair_odds.tsv"))
cat("Saved initial and revised conditional odds in",out,"\n")
