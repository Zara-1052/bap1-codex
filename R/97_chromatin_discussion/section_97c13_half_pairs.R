# 97_chromatin_discussion/section_97c13_half_pairs.R
# What did the missing read-1 orientations change at the adult-selected peaks?
# Unit    A proper autosomal fragment, an adult H3K27ac peak, and a choice of held-out dates.
# Inputs  20b per-BAM counts, 22g membership, library totals and peak counts from both P12 conversions.
# Outputs 97_chromatin_discussion/tables/{pair_counts,age_splits,age_fraction}.tsv.
# From research/R in mariner_env run
# Rscript 97_chromatin_discussion/section_97c13_half_pairs.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "97_chromatin_discussion/tables"
dir.create(out,recursive=TRUE,showWarnings=FALSE)

bam_folder <- "20_fragments/tables"
current <- "22_ubiquitin/tables/temporal"
earlier <- "22_ubiquitin/tables/historical/temporal"
selected_group <- "canonical_ubUp_acDown"
example <- "H2AK119ubEarlyCtrl2"

# 1. Start with P12 H2AK119ub control 2. Count one proper primary
# read 1 per autosomal template with |TLEN| < 65,535. The historical
# code additionally required positive TLEN. Keep all-chromosome
# totals and later MAPQ filters separate from this comparison.
libraries <- read.delim(file.path(bam_folder,"local_bams.tsv"))
panel <- libraries %>% filter(stage=="P12" | (assay=="Ring1B" & stage=="adult")) %>%
  select(sample,bam,assay,stage,gt,role)
one_bam <- function(sample) read.delim(file.path(bam_folder,"bam_counts",paste0(sample,".tsv")))
print(one_bam(example))
totals <- bind_rows(lapply(panel$sample,one_bam)) %>%
    select(sample,bam,proper,autosomes,read1,historical,read1_q30,historical_q30)
counts <- panel %>% left_join(totals,by=c("sample","bam"),relationship="one-to-one") %>%
    mutate(retained=100*historical/read1,recovered=read1-historical)
stopifnot(!anyNA(counts),all(counts$historical<=counts$read1),all(counts$read1<=counts$autosomes))
print(count(counts,assay,gt))
print(range(counts$retained))
write_precise(counts,file.path(out,"pair_counts.tsv"))

# 2. Fix the adult-selected members in each split. Up and down
# require adult selection log2 changes >= +0.5 for H2AK119ub and
# <= -0.5 for H3K27ac respectively. Each mark contributes at least
# 60 fragments across all adult libraries before selection.
splits <- read.delim(file.path(current,"selection_dates.tsv"))
members <- as.data.frame(readRDS(file.path(current,"memberships.rds")))
before <- as.data.frame(readRDS(file.path(earlier,"memberships.rds")))
stopifnot(identical(members[c("id","split","group")],before[c("id","split","group")]),
          !anyDuplicated(members[c("id","split")]))
sites <- subset(members,group==selected_group)
stopifnot(all(sites$ub_select>=.5 & sites$ac_select<=-.5))
print(head(subset(sites,split==1)))
dates <- read.delim(file.path(current,"libraries.tsv"))
chosen <- function(s) strsplit(s,"|",fixed=TRUE)[[1]]

# 3. Recover one mean log2 mutant/control change per peak. First
# take genotype means of library CPM within a collection date.
# Then give dates equal weight in the average of the log ratios.
date_effects <- function(folder) {
  z <- read.delim(file.path(folder,"peak_counts.tsv.gz"),check.names=FALSE)
  meta <- read.delim(file.path(folder,"libraries.tsv"))
  stopifnot(identical(meta$name,dates$name),!anyDuplicated(z$id))
  raw <- as.matrix(z[,meta$name])
  rownames(raw) <- z$id
  cpm <- sweep(raw+.5,2,meta$readable_total,"/")*1e6
  recent <- meta$age=="adult"
  eligible <- rowSums(raw[,recent & meta$mark=="ub"])>=60 &
              rowSums(raw[,recent & meta$mark=="ac"])>=60
  stopifnot(all(eligible[sites$id]))
  by_date <- unique(meta[c("mark","age","date")])
  effects <- lapply(seq_len(nrow(by_date)),function(i) {
    d <- by_date[i,]
    use <- meta$age==d$age & meta$mark==d$mark & meta$date==d$date
    a <- rowMeans(cpm[,use & meta$genotype=="ctrl",drop=FALSE])
    b <- rowMeans(cpm[,use & meta$genotype=="mut",drop=FALSE])
    log2(b)-log2(a)
  })
  list(design=by_date,log2=do.call(cbind,effects))
}
half <- date_effects(earlier)
full <- date_effects(current)
adult <- full$design$age=="adult"
stopifnot(identical(half$design,full$design),identical(half$log2[,adult],full$log2[,adult]))

# 4. Hold out all other adult dates for each mark separately.
# P12 has no role in selection. The same libraries reappear in
# different splits, so the 36 choices are not independent cohorts.
estimate <- function(i) {
  choice <- splits[i,]
  ids <- sites$id[sites$split==choice$split]
  choose_ub <- chosen(choice$ub_sel)
  choose_ac <- chosen(choice$ac_sel)
  panel_mean <- function(x,mark,age,omit=character()) {
    design <- x$design
    include <- design$mark==mark & design$age==age & !design$date %in% omit
    stopifnot(any(include))
    mean(rowMeans(x$log2[ids,include,drop=FALSE]))
  }
  data.frame(choice,n=length(ids),
    adult_ub=panel_mean(full,"ub","adult",choose_ub),adult_ac=panel_mean(full,"ac","adult",choose_ac),
    old_ub=panel_mean(half,"ub","P12"),old_ac=panel_mean(half,"ac","P12"),
    new_ub=panel_mean(full,"ub","P12"),new_ac=panel_mean(full,"ac","P12"))
}
estimates <- bind_rows(lapply(seq_len(nrow(splits)),estimate))
print(head(estimates,3))
write_precise(estimates,file.path(out,"age_splits.tsv"))

# 5. The quoted statistic divides the mean of the early effects by
# the mean of the held-out adult effects on a log2 scale. Averaging
# ratios over splits would weight the smaller adult effects more.
fractions <- estimates %>% summarise(n_splits=n(),elements=mean(n),low=min(n),high=max(n),
    across(adult_ub:new_ac,mean))
fractions <- fractions %>% mutate(ub_old=100*old_ub/adult_ub,ub_new=100*new_ub/adult_ub,
      ac_old=100*old_ac/adult_ac,ac_new=100*new_ac/adult_ac)
print(fractions)
write_precise(fractions,file.path(out,"age_fraction.tsv"))
cat("Saved fragment recoveries and P12 fractions in",out,"\n")

