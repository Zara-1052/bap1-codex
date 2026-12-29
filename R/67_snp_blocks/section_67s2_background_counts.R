# 67_snp_blocks/section_67s2_background_counts.R
# Are excess ALT observations dispersed across sites, and could a shared lane explain them?
# Unit    One subsampled chromatin library, its measured B6-like 2 Mb regions and sequencing lane.
# Inputs  Retained shared11 summaries or 67s, 67e2 lane prefixes, 67b metadata and 67q k6 sums.
# Outputs 67_snp_blocks/strain/{background,site_multiplicity,lanes,k6_2mb}.tsv.
# From research/R run   Rscript 67_snp_blocks/section_67s2_background_counts.R

source("shared/precision.R")
input <- Sys.getenv("SNP_STRAIN_COUNTS","../reviews/opus_audit/snp_blocks/verify/results")
out <- Sys.getenv("SNP_STRAIN_OUTPUT","67_snp_blocks/strain")
genome <- Sys.getenv("SNP_SCAN_OUTPUT","67_snp_blocks/genome")
samples <- subset(read.delim("67_snp_blocks/tables/libraries.tsv"),depth=="subsampled")
lane <- read.delim("67_snp_blocks/tables/subsample_lanes.tsv")
data <- read.delim(file.path(input,"me1_background.tsv"))
data.table::setDTthreads(1L)
dir.create(out,recursive=TRUE,showWarnings=FALSE)
stopifnot(identical(samples$lib,data$lib),identical(samples$genotype,data$genotype))

# 1. The uncapped B6-like count columns survive the source cleanup.
# Recompute ALT fraction there and check how many integer totals
# can yield the reported all-site and other-base fractions.
compatible_count <- function(depth,rate,other=FALSE) {
  center <- if (other) depth*rate/(1-rate) else depth*rate
  # The five-digit export uncertainty is below 1 observation for
  # these depths and fractions. Check that limit before enumeration.
  bound <- .5*10^(floor(log10(rate))-4)
  if (depth*bound/(1-rate-bound)^2>=1) stop("Wider search required at ",depth)
  n <- seq.int(max(0L,floor(center)-1L),ceiling(center)+1L)
  f <- if (other) n/(n+depth) else n/depth
  good <- n[sprintf("%.5g",f)==sprintf("%.5g",rate)]
  if (length(good)!=1L) stop("Indeterminate count at depth ",depth)
  as.integer(good)
}
summary <- data[c("lib","genotype","reads","windows","b6_windows","b6win_reads","b6win_alt")]
summary$alt_all <- mapply(compatible_count,data$reads,data$alt_frac_all)
summary$other <- mapply(compatible_count,data$reads,data$other_base_rate,MoreArgs=list(other=TRUE))
summary$alt_frac_all <- with(summary,alt_all/reads)
summary$other_base_rate <- with(summary,other/(reads+other))
summary$b6win_alt_frac <- with(summary,b6win_alt/b6win_reads)
print(range(summary$b6win_alt_frac[samples$assay=="H3K27me1"]))
print(range(summary$b6win_alt_frac[samples$assay!="H3K27me1"]))
write_precise(summary,file.path(out,"background.tsv"))

# 2. At most three ALT observations occurred at any reported site.
# For each admissible number of tripletons the other two counts
# follow from the number of occupied sites and the number of reads.
# A reported top-1% share can distinguish the remaining possibilities.
multiplicity <- function(d) {
  total <- d$b6win_alt
  distinct <- d$distinct_alt_sites_b6win
  peak <- d$max_alt_at_one_site
  if (peak>3L) stop("Evaluate counts above three for ",d$lib)
  three <- 0:floor((total-distinct)/2)
  two <- total-distinct-2*three
  one <- distinct-two-three
  maximum <- ifelse(three>0,3L,ifelse(two>0,2L,1L))
  n <- max(1L,ceiling(.01*distinct))
  top <- 3*pmin(n,three)+2*pmin(pmax(n-three,0),two)+pmax(n-three-two,0)
  matches <- sprintf("%.5g",top/total)==sprintf("%.5g",d$top1pct_site_share_of_alt)
  solutions <- data.frame(lib=d$lib,one,two,three,maximum,top_sites=n,top,share=top/total,matches)
  subset(solutions,one>=0 & two>=0 & maximum==peak)
}
counts <- do.call(rbind,lapply(seq_len(nrow(data)),function(i) multiplicity(data[i,])))
print(subset(counts,matches & startsWith(lib,"H3K27me1")))
write_precise(counts,file.path(out,"site_multiplicity.tsv"))

# 3. Only assign a lane when its identifier survived renaming. The
# 20,000 names are the input prefix checked in 67e2. Other libraries
# can share a lane without sharing the elevated ALT signal.
id <- match(samples$lib,lane$lib)
location <- sub("[(].*","",lane$examples[id])
valid <- lane$identities[id]==1L & lengths(strsplit(location,":"))==4L
locations <- data.frame(samples[c("lib","assay","genotype","collection_date")],
  instrument_run_flowcell_lane=ifelse(valid,location,NA_character_),
  b6_alt_pct=100*summary$b6win_alt_frac,other_pct=100*summary$other_base_rate)
print(subset(locations,grepl("22N537LT3:7",instrument_run_flowcell_lane)))
write_precise(locations,file.path(out,"lanes.tsv"))

# 4. The shared11 window files are missing. Apply the same 2 Mb
# operation separately to the available k6 sums. Selection and depth
# capping differ, so this comparison tests robustness to the panel.
k6 <- read.delim(file.path(genome,"sums.tsv.gz"))
k6 <- subset(k6,lib %in% samples$lib & chrom!="chrX")
k6$bin <- k6$mb%/%2L
bins <- aggregate(cbind(a,nn)~lib+chrom+bin,k6,sum)
bins$alt <- bins$a/bins$nn
bins$measured <- bins$nn>=15L
bins$b6 <- bins$measured & bins$alt<.15
write_precise(bins,file.path(out,"k6_2mb.tsv"))
background <- aggregate(cbind(a,nn)~lib,subset(bins,b6),sum)
background$alt_frac <- background$a/background$nn
background$assay <- samples$assay[match(background$lib,samples$lib)]
print(aggregate(alt_frac~assay,background,range))
write_precise(background,file.path(out,"k6_background.tsv"))
cat("Saved 24 library assessments in",out,"\n")
