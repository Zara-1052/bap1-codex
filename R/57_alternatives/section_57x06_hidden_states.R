# 57_alternatives/section_57x06_hidden_states.R
# How much heterogeneity would fixed conditional strand odds require?
# Unit: one genomic CpG measured in an adult pair, keeping both strands in reference order.
# Inputs: 57a paired EM data, 57c design and 57x01 assignments.
# Outputs: 57_alternatives/tables/latent*.tsv and *_screens.tsv.gz, latent_sites.rds,
# latent_omissions.rds and latent_thresholds.tsv.
# Working directory: research/R
# Rscript 57_alternatives/section_57x06_hidden_states.R

suppressPackageStartupMessages(library(dplyr))
source("57_alternatives/mixture_moments.R")
em <- em_panel()
panel <- em$panel
p <- em$percent/100
chrom <- match(panel$chrom,autosomes)
design <- readRDS(file.path(em_tables,"design.rds"))
groups <- c("gain","strong_A","loss","stable","gain_KR","gain_Aclow","gain_remainder")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))

# 1. Two different calls on the same strand have joint modification
# probability y(y-1)/[n(n-1)] in sampling without replacement. Under
# binomial sampling this estimates the square of the underlying probability.
a <- assignments[1,]
i <- which(screen_sites(panel,a$screen)$gain & em$min_depth>=3L)
y <- em$methylated[i,a$j,]
n <- em$depth[i,a$j,]
squared <- y*(y-1)/(n*(n-1))
one <- mixture_moments(p[i,a$j,],p[i,a$j+4L,],squared)
print(head(data.frame(panel[i,1:3],plus=y[,1],plus_n=n[,1],square=squared[,1],one)))
print(summarize_mixture(chrom[i],one)[1,])

# 2. Hold each selection fixed in the genomic omissions. At ordinary
# gains also separate nine groups defined exclusively in the other sex.
# Round fractions to nine places before applying the half-open cutoffs.
test_pair <- function(id) {
  a <- assignments[id,]
  masks <- screen_sites(panel,a$screen)
  masks$strong_A <- masks$gain & abs(design[,"A"])>=2
  records <- bins <- sites <- strata <- list()
  for (group in groups) {
    cutoffs <- if (group %in% c("gain","strong_A")) c(2L,3L,5L) else 3L
    for (minimum in cutoffs) {
      i <- which(masks[[group]] & em$min_depth>=minimum)
      control <- p[i,a$j,]
      mutant <- p[i,a$j+4L,]
      n <- em$depth[i,a$j,]
      y <- em$methylated[i,a$j,]
      independent <- p[i,a$opp,]
      sites[[paste(group,minimum)]] <- i
      u <- mixture_moments(control,mutant,y*(y-1)/(n*(n-1)))
      alt <- mixture_moments(control,mutant,independent=independent)
      for (method in c("same","other_sex")) {
        result <- summarize_mixture(chrom[i],if (method=="same") u else alt)
        key <- data.frame(group,minimum,method,pair=a$pair,screen=a$screen)
        records[[length(records)+1L]] <- list(key=key,result=result,n=length(i))
      }
      if (group!="gain" || minimum!=3L) next
      baseline <- rowMeans(independent)
      difference <- rowMeans(p[i,a$opp+4L,])-baseline
      start_bin <- findInterval(round(baseline,9),c(.5,.8))
      change_bin <- findInterval(round(difference,9),c(-.1,.1))
      strata <- data.frame(pair=a$pair,screen=a$screen,row=i,baseline,difference,start_bin,change_bin)
      for (start in 0:2) for (change in 0:2) {
        take <- which(start_bin==start & change_bin==change)
        stopifnot(length(take)>100L)
        sites[[paste("stratum",start,change)]] <- i[take]
        result <- summarize_mixture(chrom[i[take]],u[take,])
        key <- data.frame(start,change,pair=a$pair,screen=a$screen)
        bins[[length(bins)+1L]] <- list(key=key,result=result,n=length(take))
      }
    }
  }
  cat(id,length(records),"comparisons and",length(bins),"strata\n")
  list(latent=records,latent_strata=bins,sites=sites,strata=strata)
}
fits <- parallel::mclapply(rownames(assignments),test_pair,mc.cores=workers)
names(fits) <- rownames(assignments)
bad <- which(!vapply(fits,is.list,TRUE))
if (length(bad)) stop(fits[[bad[1]]])

# 3. The covariance is in squared percentage points. Its square root
# is a lower bound on a root mean square spread, conditional on fixed
# odds across states. No particular population fraction is identified.
omissions <- list()
for (name in c("latent","latent_strata")) {
  rows <- do.call(c,unname(lapply(fits,"[[",name)))
  keys <- bind_rows(lapply(rows,"[[","key"))
  values <- lapply(rows,"[[","result")
  screen_table <- cbind(keys,sites=vapply(rows,"[[",0L,"n"),do.call(rbind,lapply(values,function(z) z[1,])))
  summary <- combine_assignments(keys,values)
  omissions[[name]] <- values
  write_precise(screen_table,file.path(review_folder,paste0(name,"_screens.tsv.gz")))
  write_precise(summary,file.path(review_folder,paste0(name,".tsv")))
  if (name=="latent") {
    thresholds <- filter(summary,metric=="covariance_floor_pp2") %>%
        mutate(rms_minimum_points=sqrt(pmax(value,0)))
    print(filter(thresholds,group %in% c("gain","loss")))
    write_precise(thresholds,file.path(review_folder,"latent_thresholds.tsv"))
  } else print(filter(summary,metric=="unchanged"))
}
saveRDS(lapply(fits,"[[","sites"),file.path(review_folder,"latent_sites.rds"))
saveRDS(bind_rows(lapply(fits,"[[","strata")),file.path(review_folder,"latent_bins.rds"))
saveRDS(omissions,file.path(review_folder,"latent_omissions.rds"))
cat("Saved covariance and three-state comparisons in",review_folder,"\n")
