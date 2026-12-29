# 25_assays/section_25v2_comparison_inputs.R
# Which records entered the RING1B and compartment repair checks?
# Unit    One stored fragment, adult PC1 window or control H3K27ac peak.
# Inputs  Two 260430 control Parquets, 22c PC1 bins and K27ac_ctrl.bed.
# Outputs 25_assays/tables/revisions/{early_columns,early_counts,pc1_support,ac_overlap}.tsv.
# From research/R in mariner_env on EC2 run
# Rscript 25_assays/section_25v2_comparison_inputs.R

suppressPackageStartupMessages({library(GenomicRanges);library(dplyr)})
source("shared/precision.R")
source("shared/formats.R")
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained")
source_paths <- c(polycomb="polycomb/bam_fragments/Ring1Bctrl4.parquet",
                  repaired="opus/fragments/RING1B_260430_9_ctrl.parquet")
control <- file.path(Sys.getenv("LAB_2","/data2/rs_256"),
   "workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi/K27ac_ctrl.bed")
pc <- read.delim("22_ubiquitin/tables/pc_quintiles.tsv.gz")
out <- "25_assays/tables/revisions"
autosomes <- paste0("chr",1:19)

# 1. In this earlier preparation the two exports have different
# fifth columns. One stores strand, the other the sign of read 1's
# template length. Compare fragment counts independently of that field.
library_record <- function(label) {
  path <- file.path(retained,source_paths[[label]])
  x <- read_parquet(path)
  stopifnot(identical(names(x)[1:4],c("ch","left","span","mapq")),all(x$ch %in% 1:19))
  schema <- data.frame(version=label,column=seq_along(x),name=names(x),
    R_type=vapply(x,typeof,""),first=vapply(x,function(v) as.character(v[1]),""),row.names=NULL)
  by_chrom <- data.frame(chrom=autosomes,version=label,
     templates=tabulate(x$ch,nbins=19L),q30=tabulate(x$ch[x$mapq>=30],nbins=19L))
  list(schema=schema,counts=by_chrom)
}
a <- library_record("polycomb")
b <- library_record("repaired")
fields <- bind_rows(a$schema,b$schema)
counts <- bind_rows(a$counts,b$counts)
print(fields)
print(counts %>% group_by(version) %>% summarise(across(c(templates,q30),sum)))
write_precise(fields,file.path(out,"early_columns.tsv"))
write_precise(counts,file.path(out,"early_counts.tsv"))

# 2. The repair used every available autosomal PC1 bin before
# assigning control quintiles. Check both missing values among
# supplied bins and gaps where a peak had no PC1 observation.
ac <- read.delim(control,header=FALSE)[,1:3]
names(ac) <- c("chrom","start","end")
ac <- filter(ac,chrom %in% autosomes)
stopifnot(!anyDuplicated(pc[c("chrom","start","end")]))
support <- pc %>% arrange(chrom,start) %>% group_by(chrom) %>%
    summarise(windows=n(),missing=sum(!is.finite(adult_ctrl)),unclean=sum(!clean),
        overlap=sum(start<lag(cummax(end)),na.rm=TRUE),.groups="drop")
print(support)
stopifnot(sum(support$overlap)==0)
# BED uses [start,end). A single base overlap suffices for this
# diagnostic. 22c assigns 50 bp bins before comparing fragment shares.
to_range <- function(d) GRanges(d$chrom,IRanges(start=d$start+1L,end=d$end))
peak <- to_range(ac)
bins <- to_range(pc)
hits <- findOverlaps(peak,bins,ignore.strand=TRUE)
pieces <- pintersect(peak[queryHits(hits)],bins[subjectHits(hits)],ignore.strand=TRUE)
covered <- rowsum(width(pieces),queryHits(hits))
ac$covered_bp <- 0L
ac$covered_bp[as.integer(rownames(covered))] <- covered[,1L]
ac$overlap_other_ac <- countOverlaps(peak,peak,ignore.strand=TRUE)-1L
ac$pc_windows <- countOverlaps(peak,bins,ignore.strand=TRUE)
ac$missing_bp <- ac$end-ac$start-ac$covered_bp
stopifnot(min(ac$missing_bp)>=0)
print(table(has_PC1=ac$pc_windows>0,all_bases=ac$missing_bp==0))
print(head(filter(ac,missing_bp>0)))
write_precise(support,file.path(out,"pc1_support.tsv"))
write_precise(ac,file.path(out,"ac_overlap.tsv"))
cat("Saved the repaired control and interval-support checks in",out,"\n")

