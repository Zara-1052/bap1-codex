# 50_assay_controls/section_50d_opposite_control.R
# Does the same position create an apparent deficit of protection
# when pUC19 should instead be methylated?
# Unit: a strand position in one of eight EM-seq libraries, then a pool.
# Inputs: 50a dyad map, original EM methylKit exports, non-CG library metadata.
# Outputs: 50_assay_controls/tables/em_{inputs,mask_samples,mask_summary,
# coverage_excess}.tsv, em_control_calls.tsv.gz and em_masks.rds.
# Working directory: research/R
# Rscript 50_assay_controls/section_50d_opposite_control.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
repos <- Sys.getenv("BAP1_REPOS","/data2/codex/repos")
meta_path <- Sys.getenv("BAP1_EM_META","../investigations/noncg/results/deep_meta.tsv")
tables <- Sys.getenv("BAP1_CONTROL_TABLES","50_assay_controls/tables")
dir.create(tables,recursive=TRUE,showWarnings=FALSE)
key <- readRDS("50_assay_controls/tables/library_key.rds")
meta <- read.delim(meta_path)
margins <- c(0,1,5,10,15,20,25,30,50,75,100,150,200,300,400)
left <- 237L
right <- 309L
stopifnot(nrow(meta)==8,!anyDuplicated(meta$sample_id))

# 1. For a reverse call the reported position is the paired G in the
# forward reference. A dyad starting at 236 touches the interval even
# though its forward base is just outside. Treat this choice explicitly.
recover_counts <- function(file) {
  d <- read.delim(file)
  stopifnot(!anyDuplicated(d$base),nrow(d)==length(key$positions),all(d$chr=="plasmid_puc19c"),
       setequal(d$strand,c("R","F")),all(d$coverage>0 & d$coverage<10000),
       all(abs(d$freqC+d$freqT-100)<.011))
  d <- d %>% mutate(pos0=base-1L,dyad=pos0-as.integer(strand=="R"))
  stopifnot(all(d$dyad %in% key$plus),all(table(d$dyad)==2))
  # At these depths the gap between adjacent integer counts is greater
  # than .01 percentage points. Only one count can round to the report.
  d$m <- round(d$coverage*d$freqC/100)
  d$u <- d$coverage-d$m
  difference <- abs(100*d$m/d$coverage-d$freqC)
  if (any(difference>.00500001)) {
    print(d[which.max(difference),])
    stop("Integer reconstruction failed for ",file)
  }
  d$relative_coverage <- d$coverage/median(d$coverage)
  d
}
samples <- inputs <- list()
for (i in seq_len(nrow(meta))) {
  z <- meta[i,]
  library <- sub("^.*index_","",z$library)
  path <- file.path(repos,"new/puc19_cpg",paste0(library,"_pUC19_CpG.tsv"))
  calls <- recover_counts(path)
  measured <- sum(calls$m)/sum(calls$coverage)
  stopifnot(abs(measured-z$puc19_cpg_rate)<.000051)
  inputs[[i]] <- data.frame(sample=z$sample_id,path,sha256=digest::digest(file=path,algo="sha256"),
                            reported=z$puc19_cpg_rate,observed=measured)
  samples[[i]] <- data.frame(calls,sample=z$sample_id,genotype=z$genotype,sex=z$sex)
}
observed <- bind_rows(samples)
print(observed %>% filter(dyad==left-1L) %>% dplyr::select(sample,pos0,strand,dyad,coverage,m,u))
write_precise(bind_rows(inputs),file.path(tables,"em_inputs.tsv"))
write_precise(observed,file.path(tables,"em_control_calls.tsv.gz"))

# 2. Preserve both the paired-dyad and single-base versions of the
# exclusion. Extending the interval was an exploratory response to
# seeing elevated coverage at nearby sites.
inside <- with(observed,dyad>=left & dyad+1L<right)
touching <- with(observed,dyad>=left-1L & dyad<right)
near <- function(width) observed$pos0>=left-width & observed$pos0<right+width
keep <- list(full=rep(TRUE,nrow(observed)),remove_dyads=!touching,remove_inside_dyads=!inside)
for (width in margins) keep[[paste0("pad_",width)]] <- !near(width)
saveRDS(data.frame(observed[c("sample","pos0","dyad")],keep),file.path(tables,"em_masks.rds"))
pool_rates <- function(use) {
  observed[use,] %>% group_by(sample,genotype,sex) %>%
    summarise(n_sites=n(),median_cov=median(coverage),mean_site_pct=mean(freqC),
              m=sum(m),u=sum(u),coverage=sum(coverage),.groups="drop") %>%
    mutate(rate_pct=100*m/coverage)
}

# 3. Weight by coverage within each library. The genotype averages
# then give each library equal weight. Compare the equal-position
# alternative and compute a Welch interval over four pools per group.
compare <- function(x) {
  a <- filter(x,genotype=="ctrl")
  b <- filter(x,genotype=="mut")
  stopifnot(nrow(a)==4,nrow(b)==4,length(unique(x$n_sites))==1)
  va <- var(a$rate_pct)/4
  vb <- var(b$rate_pct)/4
  df <- (va+vb)^2/((va^2+vb^2)/3)
  half <- qt(.975,df)*sqrt(va+vb)
  delta <- mean(b$rate_pct)-mean(a$rate_pct)
  data.frame(n_sites_per_sample=x$n_sites[1],ctrl_mean=mean(a$rate_pct),mut_mean=mean(b$rate_pct),
             delta_pp=delta,lo=delta-half,hi=delta+half,
             mut_minus_ctrl_equal_site=mean(b$mean_site_pct)-mean(a$mean_site_pct))
}
rates <- lapply(keep,pool_rates)
by_pool <- bind_rows(rates,.id="mask")
comparisons <- bind_rows(lapply(rates,compare),.id="mask")
print(comparisons)
write_precise(by_pool,file.path(tables,"em_mask_samples.tsv"))
write_precise(comparisons,file.path(tables,"em_mask_summary.tsv"))

# 4. A second DNA source might also increase the number of aligned
# bases. Estimate local depth from all other controls, scaled by the
# target library's depth outside the 20 bp margin. This reference is
# left out of itself for every control library.
background <- observed[!near(20),] %>% group_by(sample) %>%
  summarise(other_cov=sum(coverage),.groups="drop")
excess <- function(included) {
  totals <- observed[included,] %>% group_by(sample,genotype) %>%
    summarise(n_sites=n(),cov=sum(coverage),m=sum(m),u=sum(u),.groups="drop") %>%
    inner_join(background,by="sample",relationship="one-to-one")
  rows <- lapply(seq_len(nrow(totals)),function(i) {
    target <- totals[i,]
    ctrl <- filter(totals,genotype=="ctrl",sample!=target$sample)
    scale <- target$other_cov/sum(ctrl$other_cov)
    more_depth <- target$cov-scale*sum(ctrl$cov)
    more_methylated <- target$m-scale*sum(ctrl$m)
    data.frame(target,observed_expected=target$cov/(scale*sum(ctrl$cov)),
      coverage_excess=more_depth,m_excess=more_methylated,
      excess_pct=if (target$genotype=="mut") 100*more_methylated/more_depth else NA_real_)
  })
  bind_rows(rows)
}
regions <- list(contained_dyads=inside,edge_touching=touching,padded=near(20))
extra <- bind_rows(lapply(regions,excess),.id="region")
print(filter(extra,region=="contained_dyads") %>%
        dplyr::select(sample,n_sites,cov,other_cov,observed_expected,excess_pct))
write_precise(extra,file.path(tables,"em_coverage_excess.tsv"))
cat("EM-seq reconstruction, exclusions and coverage tests in",tables,"\n")
