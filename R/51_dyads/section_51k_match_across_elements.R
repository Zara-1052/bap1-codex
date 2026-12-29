# 51_dyads/section_51k_match_across_elements.R
# Does the center differ from the flanks at similar control levels?
# Unit: an observed CpG occurrence with initial weight 1/n in its own
# window. Different elements may supply the matched positions.
# Inputs: 51j shared centers and flanks.
# Outputs: 51_dyads/tables/{matched_support,matched_splits}.tsv.gz,
# matched_average.tsv, matched_cells.rds and matched_example.tsv.gz.
# Working directory: research/R
# Rscript 51_dyads/section_51k_match_across_elements.R

suppressPackageStartupMessages(library(dplyr))
source("51_dyads/positions.R")
source("51_dyads/baseline.R")
source("shared/precision.R")
tables <- "51_dyads/tables"
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
rules <- c("raw","S5","S2.5","S1","MH5","MH2.5","S2.5_H5","S1_H1")
data.table::setDTthreads(1L)

# 1. In one split, hold the first female and the second female
# control out of the binning. Match on the other two controls'
# total modification in one-point intervals.
loss <- load_windows("atac_loss")
values <- site_metrics(loss$rates,test_pools[[1]])
bin <- baseline_group(values,"S1")
print(head(cbind(loss$sites,values[,1:8],bin)))

# 2. If a and b are the total weights in one stratum at the center
# and flanks, give it mass ab/(a+b). Also target the observed center
# or flank distribution on common support in sensitivity comparisons.
balance <- function(group,zone,base,distribution,minimum) {
  n <- max(group)+1
  code <- 1+group+zone*n
  counts <- matrix(tabulate(code,2*n),ncol=2)
  mass <- matrix(index_sum(base,code,2*n),ncol=2)
  keep <- counts[,1]>=minimum & counts[,2]>=minimum
  if (!any(keep)) stop("No matched stratum")
  a <- mass[keep,1]
  b <- mass[keep,2]
  target <- switch(distribution,overlap=a*b/(a+b),core=a,flank=b)
  target <- target/sum(target)
  multiplier <- matrix(0,n,2)
  multiplier[keep,] <- target/mass[keep,,drop=FALSE]
  weight <- base*multiplier[code]
  achieved <- matrix(index_sum(weight,code,2*n),ncol=2)
  stopifnot(max(abs(achieved[,1]-achieved[,2]))<1e-11,max(abs(colSums(achieved)-1))<1e-11)
  support <- data.frame(cells=sum(keep),available=sum(rowSums(counts)>0))
  for (j in 1:2) {
    name <- c("core","flank")[j]
    w <- weight[zone==j-1L]
    support[[paste0(name,"_occurrences")]] <- sum(counts[,j])
    support[[paste0(name,"_in_support")]] <- sum(counts[keep,j])
    support[[paste0(name,"_mass_kept")]] <- sum(mass[keep,j])/sum(mass[,j])
    support[[paste0(name,"_dyad_ess")]] <- 1/sum(w^2)
    support[[paste0(name,"_max_weight")]] <- max(w)
  }
  cells <- data.frame(cell=seq_len(n)-1L,core_n=counts[,1],flank_n=counts[,2],
            core_mass=mass[,1],flank_mass=mass[,2],keep,core_multiplier=multiplier[,1],
            flank_multiplier=multiplier[,2],goal=achieved[,1])
  list(weight=weight,support=support,cells=cells)
}
first <- balance(bin,loss$sites$zone,loss$sites$weight,"overlap",10)
print(first$support)
print(head(first$cells))
write_precise(data.frame(loss$sites,bin,matched=first$weight),file.path(tables,"matched_example.tsv.gz"))
print(weighted_arms(values,loss$sites$chr,loss$sites$zone,first$weight,1))

# 3. Repeat for each reference and early chromatin panel. Omission
# intervals describe variation over chromosomes with weights fixed.
compare_panel <- function(panel) {
  measurements <- load_windows(panel)
  sites <- measurements$sites
  support <- results <- cells <- list()
  for (pair in test_pools) {
    x <- site_metrics(measurements$rates,pair)
    test_pair <- paste(pair,collapse="_")
    for (rule in rules) {
      code <- baseline_group(x,rule)
      targets <- if (rule %in% c("S1","MH2.5","S2.5_H5")) c("overlap","core","flank") else "overlap"
      for (distribution in targets) {
        limits <- if (rule %in% c("MH2.5","S1_H1") && distribution=="overlap") c(10,1) else 10
        for (minimum in limits) {
          key <- data.frame(panel,rule,distribution,minimum,test_pair)
          tag <- paste(panel,rule,distribution,minimum,test_pair)
          fit <- balance(code,sites$zone,sites$weight,distribution,minimum)
          support[[tag]] <- data.frame(key,fit$support)
          cells[[tag]] <- fit$cells
          estimates <- weighted_arms(x,sites$chr,sites$zone,fit$weight,1)
          results[[tag]] <- data.frame(key,estimates %>% rename(core=first,flank=second))
        }
      }
    }
  }
  cat(panel,nrow(sites),"occurrences,",length(results),"comparisons\n")
  list(support=bind_rows(support),estimates=bind_rows(results),cells=cells)
}
groups <- parallel::mclapply(screen_panels,compare_panel,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(groups,is.list,TRUE))
if (length(bad)) stop(screen_panels[bad[1]]," ",groups[[bad[1]]])
support <- bind_rows(lapply(groups,"[[","support"))
estimates <- bind_rows(lapply(groups,"[[","estimates"))
average <- estimates %>% group_by(panel,rule,distribution,minimum,metric) %>%
  summarise(core=mean(core),flank=mean(flank),gap=mean(value),min_gap=min(value),max_gap=max(value),
       smallest_lo=min(lo),largest_hi=max(hi),.groups="drop")
print(filter(average,panel=="atac_loss",distribution=="overlap",minimum==10,
             metric %in% c("train_S","S","H","MH"),rule %in% c("raw","S1","MH2.5")))
saveRDS(do.call(c,lapply(groups,"[[","cells")),file.path(tables,"matched_cells.rds"))
saveRDS(estimates,file.path(tables,"matched_splits.rds"))
write_precise(support,file.path(tables,"matched_support.tsv.gz"),10)
write_precise(estimates,file.path(tables,"matched_splits.tsv.gz"),10)
write_precise(average,file.path(tables,"matched_average.tsv"),10)
cat("Matched support, multipliers and results in",tables,"\n")
