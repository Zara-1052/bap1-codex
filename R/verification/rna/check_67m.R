# From research/R after replay_67_summary.py and replay_67_b6n.py   Rscript verification/rna/check_67m.R
source("verification/rna/snp_checks.R")
replay <- "verification/rna/iterations/67_summary"
private <- "verification/rna/iterations/67_b6n"
checks <- list()

# Exact comparisons on the seven retained positions and their
# separately reweighted counts. No unobserved site is inferred.
x <- read67("b6n_nearby_counts.tsv")
names(x)[3:5] <- c("pos","ref","alt")
checks$positions <- release67("b6n_sites_near_bap1.tsv",x,digits=NULL)
reference <- read67("b6n_private_sites_by_library.tsv",private)
checks$local <- compare_sheet(read67("b6n_local_library.tsv")[names(reference)],reference,
  "seven-position libraries")
checks$bins <- compare_sheet(read67("b6n_local_bins.tsv"),read67("b6n_private_sites_by_10mb.tsv.gz",private),
  "seven-position bins",key=c("lib","chrom","bin"))
lines <- readLines(file.path(reference67,"readme_stats.txt"))
summary <- subset(read67("b6n_local_totals.tsv"),method=="alignment keys")
report <- with(summary,sprintf("[4] chr14:28-35 Mb B6N-private sites, %s: libraries %d, all-ALT %d, ALT %d / REF %d",
  genotype,libraries,all_nonref,non_reference,ref))
stopifnot(all(report %in% lines))
p <- read67("b6n_pooled.tsv")
for (pos in unique(p$pos1)) {
  z <- p[p$pos1==pos,]
  text <- with(z,paste(sprintf("%s:%d/%d",genotype,non_reference,ref),collapse="; "))
  stopifnot(paste(pos,text) %in% trimws(lines))
}

# Independent conditional test on whole-genome library fractions.
# Quantify the losses from upstream rounding rather than accepting a
# free tolerance on historical printed values.
p <- subset(read67("b6n_rank_test.tsv"),version=="released_library")
checks$p <- compare_sheet(p["p"],read67("b6n_p.tsv",replay),"Mann-Whitney",
                          atol=1e-10,rtol=1e-10,hits="p")
means <- subset(read67("b6n_group_means.tsv"),version=="released_library")
report <- with(means,sprintf("[4] B6N alt frac %s: n=%d mean %.3f range %.3f-%.3f",
                            genotype,libraries,mean,minimum,maximum))
stopifnot(all(report %in% lines))
x <- read67("b6n_from_bins.tsv")
M <- read67("b6n_private_sites_by_library.tsv",reference67)
j <- match(x$lib,M$lib)
stopifnot(!anyNA(j),all(x$n==M$reads[j]))
x$from_bins <- as.numeric(sprintf("%.4g",x$alt_frac))
x$from_library <- M$alt_frac[j]
x$changed <- x$from_bins!=x$from_library
x$delta <- x$from_bins-x$from_library
x$compatible <- as.numeric(sprintf("%.4g",x$low))<=x$from_library &
                as.numeric(sprintf("%.4g",x$high))>=x$from_library
print(subset(x,changed))
write_precise(x,"verification/rna/67m_bin_rounding.tsv")
stopifnot(all(x$compatible))
checks$chrom <- compare_sheet(subset(read67("b6n_chromosomes.tsv"),genotype!="both"),
  read67("chromosomes.tsv",private),"per chromosome",key=c("genotype","chrom"))
checks$linked <- compare_sheet(read67("b6n_chr8.tsv"),read67("linked.tsv",private),
  "linked chr8",key="genotype")
z <- read67("bap1_resolution.tsv")
y <- read67("coverage.tsv",private)
checks$coverage <- compare_sheet(z[names(y)],y,"Bap1 local measurements")
stopifnot(z$measured[z$contains_exon]==0L)
# Counts at 129 sites are supplied upstream. The independent
# comparison here concerns library metadata, dosage and shared depth.
original <- read67("bap1_power_by_library.tsv",reference67)
cols <- c("lib","genotype","shared_site_reads_w30_31","dose_w30_31")
checks$depth <- compare_sheet(read67("bap1_support.tsv")[cols],original[cols],
                              "129 depth and dosage",atol=0,rtol=0)
h <- read67("local_power_methods.tsv")
v <- readLines(file.path(audit,"verify/logs/analyze_regional_k6.log"))
a <- subset(h,method=="deduplicated")
b <- subset(h,method=="pileup")
stopifnot(with(a,sprintf("[5] reads at 129-informative sites chr14:30-32 per library: median %.0f, min %d (%s); total alt reads %d of %d",
  median,minimum,min_library,non_reference,reads)) %in% lines)
stopifnot(any(grepl(with(b,sprintf("total ALT %d of %d reads; per-library reads median %.0f min %d (%s)",
  non_reference,reads,median,minimum,min_library)),v,fixed=TRUE)))
for (f in c("k6/bap1_129.tsv","s11/bap1_129.tsv")) {
  x <- subset(read67("local_power_libraries.tsv"),method=="pileup")
  y <- read67(f,review67)
  d <- with(x,data.frame(lib,nalt=alt_reads,n=reads,sites=sites_with_reads,genotype))
  checks[[f]] <- compare_sheet(d,y,paste(f,"retained comparison"),key="lib")
}
for (folder in c(reference67,replay)) {
  expected <- read67("background_by_library.tsv",folder)
  names(expected)[1] <- "lib"
  x <- read67("background_rates.tsv")[c("lib","b6window_shared_alt")]
  if (folder==reference67) x <- display67(x,5L)
  cutoff <- if (folder==reference67) 0 else 1e-12
  checks[[folder]] <- compare_sheet(x,expected[names(x)],paste("B6 background",folder),
                                   key="lib",atol=cutoff,rtol=cutoff)
}
rna <- read67("bap1_rna_identity.tsv")
prior <- read67("bap1_deletion_per_library.tsv","../investigations/rna/tables")
checks$rna <- compare_sheet(rna[names(prior)],prior,"deletion signature",key="sample")
linked <- subset(rna,group=="linked Cre control")
stopifnot(nrow(linked)==1L,linked$sample=="RNAseqLateCtrl6",linked$ub=="H2AK119ubLateCtrl3",
          linked$cre_pairs==230L,linked$nearby_REF==1L,linked$junction_5_to_13_unique_BAM_reads==0L)
write_checks(do.call(rbind,checks),"verification/rna/67m.tsv")
