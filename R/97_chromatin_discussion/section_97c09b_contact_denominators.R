# 97_chromatin_discussion/section_97c09b_contact_denominators.R
# Why do the notes give both 25% and 22% losses for adult interchromosomal contacts?
# Unit    A balanced contact total over one panel in one Hi-C library, then three mice per genotype.
# Inputs  39_contact_reviews/tables/by_library.tsv (39i1), grid.rds (39g2), 39g limits.
# Outputs 97_chromatin_discussion/tables/contact_{pairs,preference,changes}.tsv.
# From research/R in mariner_env run
# Rscript 97_chromatin_discussion/section_97c09b_contact_denominators.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "97_chromatin_discussion/tables"
dir.create(out,recursive=TRUE,showWarnings=FALSE)

source("39_contact_reviews/histone_panels.R")
folder <- "39_contact_reviews/tables"
contacts <- read.delim(file.path(folder,"by_library.tsv"))
grid <- as.data.frame(readRDS(file.path(folder,"grid.rds")))
panels <- c("hub","ordinary","early_hub")

# 1. Confirm the physical separation and the denominator of possible
# pairs. Two endpoints can qualify even if the measured count is zero.
# 'hub' and 'ordinary' are selected by adult control H3K27me3.
# 'early_hub' is selected with P12 controls to test age dependence.
width <- unique(with(subset(grid,valid),end-start))
stopifnot(length(width)==1L)
minimum_cis <- width*cis_limits$long[1]
possible <- function(label) {
  members <- grid[grid[[label]],]
  starts <- split(members$start,members$chrom)
  distant <- vapply(starts,function(z) sum(outer(z,z,"-")>=minimum_cis),0)
  n <- as.numeric(lengths(starts))
  data.frame(panel=label,band=c("long","trans"),minimum_Mb=c(minimum_cis/1e6,NA),
    all_bins=nrow(members),n_pairs=c(sum(distant),(sum(n)^2-sum(n^2))/2))
}
opportunities <- bind_rows(lapply(panels,possible))
print(opportunities)
write_precise(opportunities,file.path(out,"contact_pairs.tsv"))

# 2. Conditional counts from 39h preserve each endpoint's contact
# total for a given range or partner chromosome. The first change in
# the note compares a contact preference across genotypes at strong
# windows alone. We can read it without using the ordinary group.
selected <- contacts %>% filter(panel %in% panels,scheme=="balanced",
    band %in% c("long","trans"),omit=="none") %>%
    select(sample,age,genotype,panel,band,all_bins,n_pairs,observed,conditional) %>%
    mutate(preference=log2(observed/conditional))
bad <- anti_join(selected,opportunities,by=c("panel","band","all_bins","n_pairs"))
if(nrow(bad)) { print(bad[1,]);stop("Check panel and band support") }
stopifnot(!anyDuplicated(selected[c("sample","panel","band")]),all(is.finite(selected$preference)))
print(filter(selected,band=="trans",panel=="hub",age=="adult"))

# 3. The second number subtracts the ordinary group's log preference
# within the same mouse. Keep that pairing when estimating uncertainty.
strong <- filter(selected,panel=="hub")
ordinary <- filter(selected,panel=="ordinary") %>% select(sample,age,genotype,band,comparison=preference)
pairing <- c("sample","age","genotype","band")
unmatched <- anti_join(strong,ordinary,by=pairing)
stopifnot(!nrow(unmatched),nrow(ordinary)==nrow(strong))
relative <- inner_join(strong,ordinary,by=pairing,relationship="one-to-one") %>%
    transmute(sample,age,genotype,panel="hub_minus_ordinary",band,
              preference=preference-comparison)
ratios <- bind_rows(selected,relative)
write_precise(ratios,file.path(out,"contact_preference.tsv"))

# 4. Welch intervals measure variation over libraries. Estimate the
# difference on log2 scale, then transform both limits. A positive
# loss amount reverses the order of those limits.
changes <- function(data) {
  x <- data$preference[data$genotype=="mut"]
  y <- data$preference[data$genotype=="ctrl"]
  stopifnot(length(x)==3,length(y)==3)
  fit <- t.test(x,y,var.equal=FALSE)
  delta <- mean(x)-mean(y)
  pct <- function(value) 100*(2^value-1)
  data.frame(ctrl_log2=mean(y),mut_log2=mean(x),delta_log2=delta,
    lo=fit$conf.int[1],hi=fit$conf.int[2],df=unname(fit$parameter),
    pct=pct(delta),pct_lo=pct(fit$conf.int[1]),pct_hi=pct(fit$conf.int[2]))
}
effects <- ratios %>% group_by(panel,band,comparison=age) %>%
  group_modify(~changes(.x)) %>% ungroup() %>%
  mutate(loss=-pct,loss_lo=-pct_hi,loss_hi=-pct_lo)
print(filter(effects,comparison=="adult",band=="trans") %>% select(panel,pct,loss_lo,loss_hi))
write_precise(effects,file.path(out,"contact_changes.tsv"))
cat("Saved preference changes and denominators in",out,"\n")

