# 65_gst_runs/section_65ga05_read_rules.R
# Do the exported counts follow proper pairing, or any mapped pair?
# Unit    A GST peak, one candidate alignment file and one read membership rule.
# Inputs  65ga01 libraries and 65ga03 count-conditioned random region draws.
# Outputs 65_gst_runs/tables/ read_rule_counts.tsv.gz and read_rule_summary.tsv.
# From research/R in mariner_env on EC2 run
# Rscript 65_gst_runs/section_65ga05_read_rules.R

suppressPackageStartupMessages({library(Rsamtools);library(GenomicAlignments);library(dplyr)})
source("65_gst_runs/input_tables.R")
source("65_gst_runs/indexed_reads.R")
lib <- gst_libraries()
loci <- read_gst("read_rule_loci.tsv")
flank <- 1000L
columns <- c("qname","flag","mapq","rname","mrnm","pos","mpos","isize","cigar")
s48 <- which(lib$short=="250724_index_42_P90_mut1")
s50 <- which(lib$short=="250724_index_44_P90_mut2")
apr <- match(c(17,19,21,18,20,22),ifelse(lib$batch=="260404",lib$index,NA))
stopifnot(length(s48)==1L,length(s50)==1L,!anyNA(apr))

# 1. For a single interval, screen primary mapped ends. A query name
# can be counted once even if both sequenced ends overlap. Compare
# this to counting ends separately and to counting the full insert.
count_rules <- function(x,s,e) {
  keep <- bitwAnd(x$flag,0x904L)==0L
  first <- x$pos
  last <- x$pos+cigarWidthAlongReferenceSpace(x$cigar)-1L
  overlapping <- keep & first<=e & last>=s
  proper <- overlapping & bitwAnd(x$flag,2L)!=0L
  mate <- keep & bitwAnd(x$flag,8L)==0L
  same <- mate & as.character(x$rname)==as.character(x$mrnm)
  template_start <- pmin(first,x$mpos)
  template_end <- template_start+abs(x$isize)-1L
  spans <- same & x$isize!=0L & template_start<=e & template_end>=s
  n <- function(use) length(unique(x$qname[which(use)]))
  c(pairs_proper=n(proper),names_mapped=n(overlapping),reads_mapped=sum(overlapping),
    both_mapped=n(overlapping & mate),both_same_chr=n(overlapping & same),
    mapq_ge1=n(overlapping & same & x$mapq>=1L),fragment=n(spans))
}
test <- filter(loci,label=="aug_S48")[1,]
d <- GRanges(test$seqnames,IRanges(test$start,test$end))
reads <- scanBam(lib$bam[s48],param=ScanBamParam(which=d,what=columns))[[1L]]
print(test)
print(count_rules(reads,test$start,test$end))

# 2. The first check queried only overlapping reads. The second
# used a 1 kb expansion to recover non-overlapping ends of inserts.
# Retain the actual integer count for each sampled coordinate.
probe <- function(d,i) {
  pad <- if (d$seed[1]==11L) flank else 0L
  intervals <- GRanges(d$seqnames,IRanges(pmax(1L,d$start-pad),d$end+pad))
  obs <- query_reads(lib$bam[i],intervals,columns)
  counts <- t(vapply(seq_len(nrow(d)),function(k) count_rules(obs[[k]],d$start[k],d$end[k]),numeric(7)))
  data.frame(d,bam=sub("_GST.*","",basename(lib$bam[i])),region=peak_key(d),counts)
}
targets <- list()
for (label in unique(loci$label)) {
  d <- loci[loci$label==label,]
  files <- if (startsWith(label,"map_")) apr else if (grepl("S48",label)) s48 else s50
  targets[[label]] <- bind_rows(lapply(files,function(i) probe(d,i)))
  cat(label,nrow(d),"sampled intervals,",length(files),"candidate files\n")
}
observed <- bind_rows(targets)
stopifnot(!anyDuplicated(observed[c("label","bam","source_row")]))
write_precise(observed,file.path(run_tables,"read_rule_counts.tsv.gz"))

# 3. A lower log-ratio SD signals a better column match. Report
# exact and within-one agreement against the unscaled export too.
rules <- c("pairs_proper","names_mapped","reads_mapped","both_mapped","both_same_chr","mapq_ge1","fragment")
rates <- observed %>%
  tidyr::pivot_longer(all_of(rules),names_to="rule",values_to="count") %>%
  filter((seed==7L & rule %in% rules[1:3]) | (seed==11L & rule %in% rules[c(1,4:7)])) %>%
  group_by(seed,label,column,bam,rule) %>%
  summarise(n=n(),exact=mean(count==exported),within1=mean(abs(count-exported)<=1),
    median_difference=median(count-exported),ratio=sum(count)/sum(exported),
    sd_log2=sd(log2((count+.5)/(exported+.5))),.groups="drop")
print(filter(rates,seed==11L,rule %in% c("pairs_proper","both_mapped")),width=Inf)
write_precise(rates,file.path(run_tables,"read_rule_summary.tsv"))
cat("Saved",nrow(observed),"read-rule comparisons in",run_tables,"\n")
