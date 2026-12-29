# 28_spike/section_28s_coverage_uniformity.R
# Do the putative calibration fragments span the chromosome? Does
# their coverage differ between mutant and control libraries?
# Unit: one distinct E. coli interval per library, then a 10 kb bin.
# Inputs: 28r competitive assignments, 28o contig sizes and 28o2 mask.
# Outputs: tables/coverage/ midpoint counts, uniformity statistics,
# simulation values, regression inputs, hotspots and genotype tests.
# Working directory: research/R
# Rscript 28_spike/section_28s_coverage_uniformity.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("shared/formats.R")
np <- reticulate::import("numpy",convert=FALSE)
root <- "28_spike/tables"
in_dir <- file.path(root,"competitive/connected")
mask <- fread(file.path(root,"reference/bridged_mask.tsv"))
chromosome <- fread(file.path(root,"reference/nonmouse_contigs.tsv"))[contig=="ecoli_MG1655",size_bp]
width <- 10000L
origin <- 3925744L
first_seed <- 20261219L
replicates <- 200L

# 28s.1  Count each pair of endpoints once within each library ----
# Uniformity omits whole 10 kb bins overlapping the mask. For the
# calibration itself, 28r removes individual overlapping fragments.
# Keep the last partial bin in the exported matrix only.
grid <- data.table(bin=seq_len(ceiling(chromosome/width))-1L)
grid[,start:=bin*width]
grid[,in_mask:=vapply(start,function(s)any(s<mask$end & s+width>mask$start),logical(1))]
full <- grid$start+width<=chromosome
centers <- (grid$bin[full]+.5)*width
distance <- abs(centers-origin)
distance <- pmin(distance,chromosome-distance)/(chromosome/2)
gini <- function(x) {
  ordered <- sort(x)
  n <- length(x)
  if(!sum(x)) return(NA_real_)
  sum((2*seq_len(n)-n-1)*ordered)/(n*sum(x))
}

for (group in c("pilot","expansion")) {
  out <- file.path(root,"coverage",group)
  dir.create(out,showWarnings=FALSE,recursive=TRUE)
  samples <- fread(file.path(in_dir,group,"library_summary.tsv"))
  libraries <- samples$library
  counts <- copy(grid)
  midpoint_records <- list()
  for (lib in libraries) {
    pairs <- readRDS(file.path(in_dir,"scores",paste0(lib,".rds")))
    primary <- pairs[species=="ecoli" & retained]
    positions <- unique(primary[,.(start,end)])
    positions[,bin:=((start+end)%/%2L)%/%width]
    n <- tabulate(positions$bin+1L,nbins=nrow(grid))
    stopifnot(sum(n)==samples[library==lib,ecoli_unique])
    counts[,(lib):=n]
    midpoint_records[[lib]] <- cbind(library=lib,positions)
  }
  write_precise(rbindlist(midpoint_records),file.path(out,"distinct_intervals.tsv.gz"))
  write_precise(counts,file.path(out,"ecoli_bins_10kb_unique.tsv"))
  print(counts[1:4,1:7])

  # 28s.2  Ask whether the observed inequality exceeds finite-count variation ----
  # Conditional on each library total, divide the probability equally
  # among the allowed bins. The archived field says Poisson, but it
  # sampled a multinomial with a fixed sum. Reuse the PCG64 primitive.
  rng <- np$random$default_rng(first_seed)
  uniformity <- simulations <- trends <- list()
  for (lib in libraries) {
    observed <- counts[[lib]][full]
    valid <- !counts$in_mask[full]
    # Fit distance only on the unmasked bins, even for the row whose
    # inequality statistic uses all full bins. This is a natural log.
    y <- log(observed[valid]+.5)
    x <- distance[valid]
    fit <- lm(y~x)
    trends[[lib]] <- data.table(library=lib,bin=counts$bin[full][valid],x,y,predicted=fitted(fit))
    for (exclude in c(FALSE,TRUE)) {
      z <- if (exclude) observed[valid] else observed
      n <- length(z)
      total <- sum(z)
      simulated <- reticulate::py_to_r(rng$multinomial(as.integer(total),np$array(rep(1/n,n)),size=replicates))
      stopifnot(all(rowSums(simulated)==total))
      null <- apply(simulated,1L,gini)
      key <- paste(lib,exclude)
      simulations[[key]] <- data.table(library=lib,masked=exclude,draw=seq_along(null),gini=null)
      uniformity[[key]] <- data.table(library=lib,masked=exclude,bins=n,fragments=total,
           mean=mean(z),median=median(z),max=max(z),max_over_median=max(z)/max(median(z),.5),
           zero_bins=sum(z==0),gini=gini(z),gini_poisson_expected=mean(null),
           gini_poisson_sd=sqrt(mean((null-mean(null))^2)),
           ori_ter_ratio_fit=exp(-unname(coef(fit)[2L])),ori_ter_r=cor(x,y))
    }
  }
  distributions <- rbindlist(uniformity)
  write_precise(distributions,file.path(out,"ecoli_uniformity.tsv"))
  write_precise(rbindlist(simulations),file.path(out,"multinomial_gini.tsv.gz"))
  write_precise(rbindlist(trends),file.path(out,"gradient.tsv.gz"))
  print(distributions[masked==TRUE,.(library,gini,gini_poisson_expected,ori_ter_ratio_fit)])

  # 28s.3  Locate contiguous holes and unusually high coverage ----
  # Pool distinct interval counts by summing within-library counts.
  # The same endpoints shared by two libraries still contribute twice.
  all <- counts[full]
  all[,pooled:=rowSums(.SD),.SDcols=libraries]
  med <- median(all$pooled)
  all[,zero_run:=rleid(pooled==0)]
  gaps <- data.table(start=integer(),end=integer(),bins=integer())
  if (any(all$pooled==0L)) gaps <- all[pooled==0L,
      .(start=min(start),end=max(start)+width,bins=.N),by=zero_run][,!"zero_run"]
  all[,poisson_p:=ppois(pooled-1L,max(med,.5),lower.tail=FALSE)]
  all[,hot:=pooled>=5*max(med,1) & poisson_p<1e-6]
  peaks <- all[hot==TRUE,.(bin,start,pooled,pooled_median=med,in_mask)]
  low <- all[pooled<.3*med,.(start,in_mask,pooled,pooled_median=med)]
  write_precise(gaps,file.path(out,"ecoli_zero_runs_pooled.tsv"))
  write_precise(peaks,file.path(out,"ecoli_hotspots.tsv"))
  write_precise(low,file.path(out,"ecoli_low_bins.tsv"))
  write_precise(all[,.(bin,start,pooled,zero_run,poisson_p,hot,in_mask)],file.path(out,"pooled.tsv"))

  # 28s.4  Test the mutant share conditional on the pooled bin total ----
  # The expected mutant fraction pools all full bins, including masked
  # territory. Correct each sample panel's nonempty bins as one family.
  mutant <- samples[genotype=="mut",library]
  control <- samples[genotype=="ctrl",library]
  all[,mut:=rowSums(.SD),.SDcols=mutant]
  all[,ctrl:=rowSums(.SD),.SDcols=control]
  expected <- sum(all$mut)/sum(all$mut+all$ctrl)
  tests <- all[mut+ctrl>0,.(bin,start,mut,ctrl,in_mask)]
  tests[,log2_mut_ctrl_vs_global:=log2(((mut+.5)/(ctrl+.5))/(expected/(1-expected)))]
  tests[,p:=mapply(function(a,b)binom.test(a,a+b,p=expected)$p.value,mut,ctrl)]
  tests[,q:=p.adjust(p,"BH")]
  setorder(tests,p)
  write_precise(tests,file.path(out,"ecoli_genotype_bins.tsv"))
  cat(group,nrow(gaps),"gaps,",nrow(peaks),"hotspots and",sum(tests$q<.05),"BH calls among",
       nrow(tests),"eligible bins. Mutant fraction",expected,"\nSaved",out,"\n")
}
