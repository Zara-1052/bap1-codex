# 97_chromatin_discussion/section_97c19_histone_timing.R
# Does selecting on adult H3K36me2 change separate the H3K27me3 response at both ages?
# Unit    One eligible summit in a sample split, then a pair of matched H3K27me3 library labels.
# Inputs  29h01–03 K36 cohorts, adjusted site weights and two signal panels. Library identities from 29c09.
# Outputs 97_chromatin_discussion/tables/timing_* including the 36 splits and both age comparisons.
# From research/R in mariner_env run
# Rscript 97_chromatin_discussion/section_97c19_histone_timing.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "97_chromatin_discussion/tables"
dir.create(out,recursive=TRUE,showWarnings=FALSE)

base <- "29_timing/tables"
roster <- read.delim(file.path(base,"timing_populations.tsv.gz")) %>% filter(population=="primary")
plans <- read.delim(file.path(base,"timing_split.tsv.gz")) %>% filter(population=="primary",rule=="base")
assignments <- readRDS(file.path(base,"timing_assignments.rds"))$primary_base
signal <- readRDS(file.path(base,"timing_k36.rds"))$k36me2[roster$index,,,drop=FALSE]
tracks <- read.delim(file.path(base,"timing_tracks.tsv"))
libraries <- read.delim("29_coding/tables/libraries.tsv") %>% filter(assay %in% c("early","adult")) %>%
    transmute(age=ifelse(assay=="early","P12","adult"),condition,rep,sex,collection,key)
sites <- read.delim(file.path(out,"peak_evidence.tsv.gz"))
stopifnot(setequal(sites$landmark,roster$landmark),!anyDuplicated(roster$landmark))

# 1. Two adult H3K36me2 pairs rank sites, two supply separate
# controls for balancing, and two measure the held contrast. All
# six pairs enter, including pair 4 after the cohort review. P12
# H3K27me3 remains an outcome and is absent from these weights.
change <- signal[,2,]-signal[,1,]
pair_ids <- function(value) as.integer(strsplit(value,",",fixed=TRUE)[[1]])
pool_rotation <- function(i) {
  p <- plans[i,]
  assigned <- assignments[[p$split+1L]]
  choose <- pair_ids(p$assignment)
  check <- pair_ids(p$validation)
  stopifnot(identical(sort(c(choose,pair_ids(p$baseline),check)),1:6))
  score <- rowMeans(change[,choose,drop=FALSE])
  cut <- quantile(score,c(.25,.75),names=FALSE)
  upper <- which(score>=cut[2])
  lower <- which(score<=cut[1])
  stopifnot(identical(upper,assigned$index[assigned$upper]),
            identical(lower,assigned$index[!assigned$upper]))
  w <- matrix(0,nrow(roster),2,dimnames=list(roster$landmark,c("upper","lower")))
  w[assigned$index,1] <- assigned$high
  w[assigned$index,2] <- assigned$low
  stopifnot(all(abs(colSums(w)-1)<1e-12))
  difference <- w[,1]-w[,2]
  support <- data.frame(split=p$split,assignment=p$assignment,baseline=p$baseline,validation=p$validation,
      upper=length(upper),lower=length(lower),cut_lo=cut[1],cut_hi=cut[2],
      ess_upper=1/sum(w[,1]^2),ess_lower=1/sum(w[,2]^2),
      validation_k36=sum(difference*rowMeans(change[,check,drop=FALSE])))
  list(weights=w,support=support)
}
print(pool_rotation(1)$support)
rotations <- lapply(seq_len(nrow(plans)),pool_rotation)
weights <- Reduce("+",lapply(rotations,"[[","weights"))/length(rotations)
weights <- sweep(weights,2,colSums(weights),"/")
support <- bind_rows(lapply(rotations,"[[","support"))
print(with(support,c(mean(ess_upper),mean(ess_lower),mean(validation_k36))))
print(table(upper=weights[,1]>0,lower=weights[,2]>0))
write_precise(support,file.path(out,"timing_rotations.tsv"))
write_precise(data.frame(landmark=rownames(weights),weights),file.path(out,"timing_weights.tsv.gz"))

# 2. Compare weighted arithmetic means in 4,001 bp windows in
# each H3K27me3 library. Regroup adult tracks 2, 1, 3, 4 by their
# verified sample numbers. The separate fragment figure uses CPM
# from MAPQ >= 30. Both contrasts cancel one multiplier per library.
sample_ids <- inner_join(tracks,libraries,by=c("age","condition","rep"),relationship="one-to-one")
stopifnot(nrow(sample_ids)==nrow(libraries))
measure <- function(mode,stage) {
  d <- filter(sample_ids,age==stage)
  ids <- if(mode=="plot") d$track else d$key
  y <- readRDS(file.path(base,"signals",paste0(mode,".rds")))$signal[[stage]]$local
  stopifnot(!anyDuplicated(rownames(y)),all(rownames(weights) %in% rownames(y)),
            setequal(ids,colnames(y)))
  averages <- crossprod(weights,y[rownames(weights),ids,drop=FALSE])
  data.frame(stage,mode,sample=ids,d[c("condition","rep","sex","collection")],
      upper=averages[1,],lower=averages[2,],contrast=log2(averages[1,]/averages[2,]),row.names=NULL)
}
values <- bind_rows(measure("plot","P12"),measure("plot","adult"),
                    measure("map30","P12"),measure("map30","adult"))
print(head(values))
write_precise(values,file.path(out,"timing_libraries.tsv"))

# 3. Pair library labels within age, sex and collection. These
# labels do not identify littermates. Use each pair once and
# compare ages as independent groups for the interaction.
pairs <- values %>% select(stage,mode,rep,sex,collection,condition,contrast) %>%
   tidyr::pivot_wider(names_from=condition,values_from=contrast) %>%
   mutate(effect=mut-ctrl)
stopifnot(!anyNA(pairs),all(with(pairs,table(stage,mode))==4))
ci <- function(x) {
  bounds <- t.test(x)$conf.int
  data.frame(n=length(x),estimate=mean(x),low=bounds[1],high=bounds[2])
}
ages <- pairs %>% group_by(mode,stage) %>% group_modify(~ci(.x$effect)) %>% ungroup()
difference <- pairs %>% group_by(mode) %>% group_modify(~{
   a <- .x$effect[.x$stage=="adult"]
   b <- .x$effect[.x$stage=="P12"]
   bounds <- t.test(a,b,var.equal=FALSE)$conf.int
   data.frame(estimate=mean(a)-mean(b),low=bounds[1],high=bounds[2])
}) %>% ungroup()
print(ages)
print(difference)
write_precise(pairs,file.path(out,"timing_pairs.tsv"))
write_precise(ages,file.path(out,"timing_ages.tsv"))
write_precise(difference,file.path(out,"timing_interactions.tsv"))
cat("Saved the plotted-track and mapped-fragment age results in",out,"\n")

