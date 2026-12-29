# 65_methylation_panels/section_65p15_domains.R
# Are apparent GST losses concentrated in a few H3K27me3 domains?
# Unit    A group of nearby H3K27me3 intervals with at least one marked peak.
# Inputs  65p05 GST states and the adult H3K27me3 reference BED.
# Outputs 65_methylation_panels/tables/ domain_membership.rds, domain_summary.tsv,
#         domain_draws.tsv.gz and largest_domains.tsv.
# From research/R in mariner_env run   Rscript 65_methylation_panels/section_65p15_domains.R

suppressPackageStartupMessages({library(GenomicRanges);library(dplyr)})
source("65_methylation_panels/panel_inputs.R")
source("65_methylation_panels/chromatin_context.R")
source("65_methylation_panels/autosome_resampling.R")
marks <- read_chip("H3K27me3")
g <- read_panel_file("gst_states.rds")
distance_limit <- 10000L
replicates <- 2000L
seed <- 20261219L

# 1. Sort exactly as in the review, using textual chromosome order.
# Merge only when the next left edge is no more than 10 kb beyond
# the furthest end already reached on the same chromosome. Keep the
# original zero-based group ID and use the first overlapping interval.
marks <- marks[order(marks$chr,marks$start,method="radix"),]
domain_assignment <- function(bed) {
  k <- marks
  k$start <- k$start+as.integer(bed)
  k <- k %>% group_by(chr) %>% mutate(new=start>dplyr::lag(cummax(as.numeric(end)),default=-Inf)+distance_limit) %>% ungroup()
  k$domain <- cumsum(k$new)-1L
  broad <- if (bed) g$bed_state %in% polycomb else g$pc_broad
  d <- g[broad,c("input_row","chr","start","end","mecp2_class")]
  ref <- GRanges(k$chr,IRanges(k$start,k$end))
  query <- GRanges(d$chr,IRanges(d$start,d$end))
  i <- findOverlaps(query,ref,select="first",ignore.strand=TRUE)
  d$domain <- ifelse(is.na(i),-1L,k$domain[i])
  expected <- if(bed) g$me3_bed[broad] else g$H3K27me3[broad]
  stopifnot(identical(d$domain>=0L,expected))
  list(intervals=k,peaks=d,broad=broad)
}
original <- domain_assignment(FALSE)
print(head(original$intervals))
print(with(original$peaks,table(mecp2_class,domain>=0L)))

# 2. The original randomization resampled only the Polycomb side.
# Keep non-Polycomb counts fixed. Resample both response categories
# in a domain together. A broad-state peak with no H3K27me3 hit has
# no domain and is omitted from this comparison.
resample_domains <- function(label,panel) {
  marked <- panel$peaks %>% filter(domain>=0L)
  cells <- marked %>% filter(mecp2_class!="MeCP2 Up") %>% group_by(domain) %>%
    summarise(down=sum(mecp2_class=="MeCP2 Down"),ns=sum(mecp2_class=="Not Significant"),.groups="drop")
  large <- cells %>% filter(down>0L) %>% arrange(desc(down),domain)
  other <- g[!panel$broad & g$mecp2_class!="MeCP2 Up",]
  b <- sum(other$mecp2_class=="MeCP2 Down")
  d <- sum(other$mecp2_class=="Not Significant")
  n <- nrow(cells)
  generator <- reticulate::import("numpy",convert=FALSE)$random$default_rng(seed)
  samples <- array_from_file(generator$integers(0L,n,size=reticulate::tuple(replicates,n)))
  draw_hash <- digest::digest(writeBin(as.integer(t(samples)),raw(),size=4L,endian="little"),
                               algo="sha256",serialize=FALSE)
  count <- function(x) rowSums(matrix(x[samples+1L],nrow=replicates))
  a <- count(cells$down)
  c <- count(cells$ns)
  ratio <- (a*d)/(c*b)
  original <- (sum(cells$down)*as.numeric(d))/(sum(cells$ns)*as.numeric(b))

  # 3. A comment in the source also proposed resampling non-Polycomb
  # chromosomes. Run this separately with the next draws in the stream,
  # including all contigs contributing below-threshold or Down peaks.
  other_counts <- rowsum(cbind(down=1.0*(other$mecp2_class=="MeCP2 Down"),
            ns=1.0*(other$mecp2_class=="Not Significant")),other$chr)
  n_chr <- nrow(other_counts)
  pick <- array_from_file(generator$integers(0L,n_chr,size=reticulate::tuple(replicates,n_chr)))+1L
  b_alt <- rowSums(matrix(other_counts[pick,1],nrow=replicates))
  d_alt <- rowSums(matrix(other_counts[pick,2],nrow=replicates))
  both <- (a*d_alt)/(c*b_alt)
  limits <- percentiles(ratio)
  sensitivity <- percentiles(both)
  summary <- data.frame(label,all_marked_down=sum(panel$peaks$mecp2_class=="MeCP2 Down"),
    assigned_down=sum(cells$down),assigned_ns=sum(cells$ns),other_down=b,other_ns=d,
    domains_all=n_distinct(marked$domain),domains_down=nrow(large),domains_bootstrap=n,
    share_in_ten=sum(head(large$down,10))/sum(cells$down),OR=original,
    lo=limits[1],hi=limits[2],both_lo=sensitivity[1],both_hi=sensitivity[2],
    draws=replicates*n,sha256=draw_hash)
  list(summary=summary,draws=data.frame(label,draw=seq_len(replicates),a,c,b_alt,d_alt,ratio,both),
       assignments=panel,cells=cells,other=other_counts,sampled_chromosomes=pick,large=head(large,10))
}
lab <- resample_domains("historical",original)
bed <- resample_domains("bed",domain_assignment(TRUE))
results <- bind_rows(lab$summary,bed$summary)
print(results)
print(lab$large)
write_precise(results,file.path(panel_dir,"domain_summary.tsv"))
write_precise(bind_rows(lab$draws,bed$draws),file.path(panel_dir,"domain_draws.tsv.gz"))
write_precise(bind_rows(lab=lab$large,bed=bed$large,.id="version"),file.path(panel_dir,"largest_domains.tsv"))
saveRDS(list(lab=lab,bed=bed),file.path(panel_dir,"domain_membership.rds"))
cat("Saved both sets of domain assignments and resampled intervals in",panel_dir,"\n")
