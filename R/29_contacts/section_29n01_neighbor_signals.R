# 29_contacts/section_29n01_neighbor_signals.R
# At equal distances from an active H2AK119ub gain, does the favored side share its H3K27me3 response?
# Unit    a focal 4,001 bp summit window inside one observed 25 kb bin, and candidate neighboring bins
# Inputs  29d1 matched sites, 34d regional library signals, 04 lengths and lab control boundaries
# Outputs 29_contacts/tables/ neighborhood centers, split library shifts and control domains
# Working directory research/R
# Rscript 29_contacts/section_29n01_neighbor_signals.R

library(data.table)
setDTthreads(1L)
source("29_polycomb/landmark_signals.R")
out <- "29_contacts/tables"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
repo <- file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),"mariner_hi-c")
matched <- readRDS("29_polycomb/tables/prediction/matched_sites.rds")
regional <- readRDS("34_regional/tables/multi25.rds")
sizes <- fread("04_reference/tables/sequence.tsv",select=c("chrom","length"))
size_bp <- 25000L
boundaries <- c(P13="early",adult="late")

# 29n01.1  Choose one focal summit per 25 kb location ----
# This earlier question used all 19 autosomes, including chromosome 9.
# At equal control H3K27ac prefer the first summit along the chromosome.
# Preserve the nonselected summits so the choice is inspectable.
counts <- matched[,.(landmark,chrom,center,held,ac_c,me3_a_d,me3_b_d)]
counts[,bin:=center%/%size_bp]
setorder(counts,-ac_c,center)
counts[,representative:=!duplicated(counts,by=c("chrom","bin"))]
usable <- regional[clean==TRUE]
stopifnot(all(usable$start%%size_bp==0L),all(usable$end-usable$start==size_bp),
          !anyDuplicated(usable,by=c("chrom","start")))
counts[,known:=!is.na(usable[counts[,.(chrom,start=bin*size_bp)],on=.(chrom,start),which=TRUE])]
counts[,included:=representative & known]
print(counts[,.(peaks=.N,one_per_bin=sum(representative),measured=sum(included)),by=held])
print(head(counts[representative==FALSE]))
fwrite(counts,file.path(out,"neighbor_selection.tsv.gz"),sep="\t")
saveRDS(counts[included==TRUE],file.path(out,"neighbor_focal.rds"))

# 29n01.2  Keep independent H3K27me3 halves at center and partner ----
# A partner's first two libraries are compared to the center's
# second two, then the halves are exchanged. Use the P12 control
# signal and genotype change for separate alternative explanations.
observed <- usable[,.(chrom,start,end)]
for (stage in c("adult","P12")) {
  ids <- c(track_key(stage,"me3","ctrl"),track_key(stage,"me3","mut"))
  stopifnot(length(ids)==8)
  log_height <- signal_log(as.matrix(usable[,..ids]))
  baseline <- log_height[,1:4]
  difference <- log_height[,5:8]-baseline
  prefix <- if (stage=="adult") "A" else "P"
  observed[,(paste0(prefix,c("_wt","_diff"))):=list(ordered_mean(baseline),ordered_mean(difference))]
  for (fold in 0:1) {
    half <- 2L*fold+1:2
    fields <- paste0(prefix,fold,c("_diff","_wt"))
    observed[,(fields):=list(ordered_mean(difference[,half]),ordered_mean(baseline[,half]))]
  }
}
k36 <- c(track_key("adult","k36me2","ctrl"),track_key("adult","k36me2","mut"))
stopifnot(length(k36)==10L)
x <- signal_log(as.matrix(usable[,..k36]))
observed[,Kdiff:=ordered_mean(x[,6:10]-x[,1:5])]
print(observed[1:3,.(chrom,start,A0_diff,A1_diff,P_wt,P_diff,Kdiff)])
saveRDS(observed,file.path(out,"neighbor_25kb.rds"))

# 29n01.3  Locate control domain boundaries on each age-specific grid ----
# A partial last 5 kb bin can complete a group of five. Counting
# complete 25 kb intervals directly caused the first run to stop.
# Each midpoint receives the number of preceding consensus boundaries.
grid <- sizes[chrom %in% unique(counts$chrom)]
grid[,original_full:=length%/%size_bp]
grid[,bins:=((length+4999L)%/%5000L)%/%5L]
print(grid[original_full!=bins])
fwrite(grid,file.path(out,"neighbor_grid.tsv"),sep="\t")
domains <- list()
for (stage in names(boundaries)) {
  path <- file.path(repo,"tads/results",boundaries[[stage]],"consensus/consensus_control.tsv")
  control <- fread(path)
  chromosomes <- sort(grid$chrom,method="radix")
  for (chr in chromosomes) {
    n <- grid[chrom==chr,bins]
    cuts <- sort(control$Coordinate[control$chr==chr])
    stopifnot(length(cuts)>0,!anyDuplicated(cuts))
    midpoint <- (seq_len(n)-1L)*size_bp+12500L
    domains[[paste(stage,chr)]] <- data.table(age=stage,chrom=chr,bin=seq_len(n)-1L,
            midpoint=midpoint,domain=findInterval(midpoint,cuts,left.open=TRUE))
  }
}
fwrite(rbindlist(domains),file.path(out,"neighbor_domains.tsv.gz"),sep="\t")
cat("Saved focal sites, neighboring measurements and domain membership in",out,"\n")
