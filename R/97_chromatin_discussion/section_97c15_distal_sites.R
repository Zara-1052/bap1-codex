# 97_chromatin_discussion/section_97c15_distal_sites.R
# Is the H2AK119ub gradient already evident when independent acetylation collections rank distal sites?
# Unit    An external Frank DNase position within one split, then one library by decile.
# Inputs  41e Frank anchors, 87t02 matrix.rds and libraries.tsv, using 87u06–07 ranking and averaging conventions.
# Outputs 97_chromatin_discussion/tables/distal_* with five rankings, 50 centered estimates and 20 means.
# From research/R in mariner_env run
# Rscript 97_chromatin_discussion/section_97c15_distal_sites.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "97_chromatin_discussion/tables"
dir.create(out,recursive=TRUE,showWarnings=FALSE)

folder <- "87_activity_history/tables"
matrix_data <- readRDS(file.path(folder,"matrix.rds"))
# Reconstruct the external selection before examining any adult data.
# Require a clean site more than 2 kb from a TSS outside CpG islands.
anchors <- as.data.frame(readRDS("41_development/tables/frank/anchors.rds"))
roster <- anchors %>% mutate(source_index=row_number()-1L) %>%
    filter(clean,tss_dist>2000,!cgi) %>% select(source_index,chrom,center)
available <- filter(matrix_data,panel=="frank")
key <- c("source_index","chrom","center")
missing <- anti_join(roster,available,by=key)
if(nrow(missing)) { print(missing[1,]);stop("Check distal site") }
sites <- inner_join(roster,available,by=key,relationship="one-to-one")
stopifnot(identical(sites$source_index,available$source_index))
libraries <- read.delim(file.path(folder,"libraries.tsv"))
deciles <- 10L
# 87t02's ub *_outer counts include midpoints at absolute distances
# 1,001 to 3,000 bp. H3K27ac ranking uses the 1,001 bp center.
# To change these boundaries, regenerate 87t02 with the same limits.
inner <- 1000L
outer <- 3000L
stopifnot(!anyDuplicated(sites$source_index),!anyDuplicated(libraries$sample))
cohort <- count(libraries,age,mark,genotype,name="libraries")
print(cohort)
write_precise(cohort,file.path(out,"distal_cohort.tsv"))
cat(nrow(sites),"external sites\n")

# 1. At each age, rank with H3K27ac controls except the held
# collection. Exclude the ranking dates from H2AK119ub measurement.
# A library may contribute to several splits.
measure_split <- function(age_id,hold) {
  rankers <- filter(libraries,age==age_id,mark=="ac",genotype=="ctrl",date!=hold)
  measured <- filter(libraries,age==age_id,mark=="ub",!date %in% rankers$date)
  stopifnot(!any(measured$date %in% rankers$date),all(c("ctrl","mut") %in% measured$genotype))
  acetylation <- sweep(1e6*as.matrix(sites[rankers$sample]),2,rankers$total,"/")
  # Add in library order. Rank ties share the same decile.
  average <- Reduce("+",as.list(as.data.frame(acetylation)))/nrow(rankers)
  groups <- ceiling(deciles*(rank(average,ties.method="average")/length(average)))
  size <- tabulate(groups,nbins=deciles)
  stopifnot(all(size>0))
  members <- data.frame(age=age_id,ac_hold=hold,source_index=sites$source_index,chrom=sites$chrom,center=sites$center,rank_cpm=average,bin=groups)
  uses <- bind_rows(ranking=rankers,test_ub=measured,.id="role") %>%
    transmute(age,ac_hold=hold,role,sample,date,mark,genotype)
  ub <- as.matrix(sites[paste0(measured$sample,"_outer")])
  cpm <- sweep(1e6*ub,2,measured$total,"/")
  by_bin <- rowsum(cpm,groups,reorder=TRUE)/size
  colnames(by_bin) <- measured$sample
  stopifnot(min(by_bin)>0)

  # 2. For the text, each mouse contributes its own log ratio of
  # the two ends. Contrast genotypes after taking that logarithm.
  ratio <- log2(by_bin[deciles,]/by_bin[1,])
  ctrl <- measured$genotype=="ctrl"
  tails <- data.frame(age=age_id,ac_hold=hold,n_sites=nrow(sites),
    n_controls=nrow(rankers),n_ctl_hold=sum(ctrl),low=1,high=deciles,
    inner_exclusive=inner,outer_inclusive=outer,ctrl=mean(ratio[ctrl]),
    mut=mean(ratio[!ctrl]),delta=mean(ratio[!ctrl])-mean(ratio[ctrl]))

  # 3. For the dashed curves, average CPM within genotype first,
  # then subtract the mean log ratio over all ten deciles. The
  # vertical difference need not equal the text's contrast exactly.
  wt <- rowMeans(by_bin[,ctrl,drop=FALSE])
  ko <- rowMeans(by_bin[,!ctrl,drop=FALSE])
  change <- log2(ko/wt)
  line <- data.frame(age=age_id,ac_hold=hold,bin=seq_len(deciles),n=size,
       ctrl_cpm=wt,mut_cpm=ko,log_shift=change,shift_centered=change-mean(change))
  library_values <- data.frame(age=age_id,ac_hold=hold,sample=rep(measured$sample,each=deciles),
        genotype=rep(measured$genotype,each=deciles),bin=rep(seq_len(deciles),nrow(measured)),
        n=rep(size,nrow(measured)),mean_cpm=as.vector(by_bin))
  list(members=members,uses=uses,tail=tails,line=line,values=library_values)
}
first <- measure_split("P12","2023-08-15")
print(first$uses)
print(first$tail)
print(first$line)

# 4. Each collection gets one vote in the caption and in the solid
# curves. The historical plot read split values at 11 significant
# digits. Save both that handoff and the full-precision means.
dates <- libraries %>% filter(mark=="ac") %>% distinct(age,date) %>% arrange(age,date)
results <- Map(measure_split,dates$age,dates$date)
members <- bind_rows(lapply(results,"[[","members"))
uses <- bind_rows(lapply(results,"[[","uses"))
tails <- bind_rows(lapply(results,"[[","tail"))
profiles <- bind_rows(lapply(results,"[[","line"))
values <- bind_rows(lapply(results,"[[","values"))
curves <- profiles %>% group_by(age,bin) %>% summarise(splits=n(),unrounded=mean(shift_centered),
   mean_shift=mean(as.numeric(sprintf("%.11g",shift_centered))),.groups="drop")
comparison <- tails %>% group_by(age) %>% summarise(splits=n(),smallest=min(delta),
    largest=max(delta),mean_log_contrast=mean(delta),.groups="drop") %>%
  left_join(curves %>% group_by(age) %>% summarise(plotted=mean_shift[bin==deciles]-mean_shift[bin==1]),
    by="age",relationship="one-to-one") %>% mutate(gap=plotted-mean_log_contrast)
print(comparison)
print(uses %>% filter(role=="test_ub") %>% count(age,sample,name="times_used"))
write_precise(members,file.path(out,"distal_members.tsv.gz"))
write_precise(uses,file.path(out,"distal_samples.tsv"))
write_precise(values,file.path(out,"distal_libraries.tsv"))
write_precise(tails,file.path(out,"distal_tails.tsv"))
write_precise(profiles,file.path(out,"distal_splits.tsv"))
write_precise(curves,file.path(out,"distal_curves.tsv"))
write_precise(comparison,file.path(out,"distal_contrasts.tsv"))
cat("Saved the distal rank comparison, caption and plotted means in",out,"\n")
