# 54_biochemical_review/section_54b04_strand_checks.R
# Do TET3 effects agree across assays, genomic strands and external scores?
# Unit    One six-base word or its 16 possible extensions to an eight-base word.
# Inputs  54e02 protected counts, 54e03 pooled rates and the 54e04 biochemical scores.
# Outputs tables/core.tsv, strand.tsv, correlations.tsv, profiles.tsv, core_pairs.tsv and orientation.tsv.
# From research/R in mariner_env run
# Rscript 54_biochemical_review/section_54b04_strand_checks.R

suppressPackageStartupMessages(library(dplyr))
source("54_enzyme_controls/enzyme_inputs.R")
tables <- "54_biochemical_review/tables"
masks <- c("expanded_nonCGI","all")
cores <- c("ACGA","CCGA","CCGT","ACGC","CCGC","GCGA")
endpoints <- c("WGBS_6h_pp","WGBS_18h_pp","ACE_0h_pp","ACE_12h_pp")
rates <- c("WGBS_pp_per_h","ACE_pp_per_h")
fields <- c(endpoints,rates)
external <- c("A","B","TM","TH","E1","E2","D1")

# 1. The TET3 motif rule favors CCGT over ACGG. Does ACE protection
# increase more on CCGT? A smaller starting value could be a baseline
# difference, so look at changes as well as the endpoint percentages.
outside <- read_control("rates/expanded_nonCGI.tsv")
all_calls <- read_control("rates/all.tsv")
pooled <- bind_rows(outside,all_calls)
stopifnot(!anyDuplicated(pooled[c("scope","hexamer")]),
          all(reverse_word(pooled$hexamer)==pooled$rc))
ccgt <- outside %>% filter(substr(hexamer,2,5)=="CCGT") %>%
  select(hexamer,rc,ACE_0h_pp,ACE_12h_pp)
acgg <- outside %>% select(rc=hexamer,other_0h=ACE_0h_pp,other_12h=ACE_12h_pp)
missing_partner <- anti_join(ccgt,acgg,by="rc")
stopifnot(nrow(missing_partner)==0L)
paired <- left_join(ccgt,acgg,by="rc",relationship="one-to-one") %>%
  mutate(change=ACE_12h_pp-ACE_0h_pp,other_change=other_12h-other_0h,
         extra_gain_pp=change-other_change)
print(paired)
cat(sprintf("CCGT minus ACGG, mean ACE gain over 12 h %+.3f points. %d of %d positive.\n",
            mean(paired$extra_gain_pp),sum(paired$extra_gain_pp>0),nrow(paired)))

# 2. Test this contrast separately on reads from genomic C and
# genomic G. Each assay percentage has the same weight in its triplicate.
counts <- read_control("counts/counts.tsv") %>% filter(scope %in% masks)
if (any(counts$calls==0)) {
  print(head(filter(counts,calls==0)))
  stop("Cannot form a separate-strand rate")
}
triplicates <- counts %>%
  mutate(percent=100*protected/calls, endpoint=paste0(assay,"_",hour,"h_pp")) %>%
  group_by(scope,strand,hexamer,endpoint) %>%
  summarise(n=n_distinct(gsm),rows=n(),rate=mean(percent),.groups="drop")
stopifnot(all(triplicates$rows==3L & triplicates$n==3L))
split_reads <- triplicates %>%
  select(-n,-rows) %>%
  tidyr::pivot_wider(names_from=endpoint,values_from=rate) %>%
  mutate(rc=reverse_word(hexamer),
         WGBS_pp_per_h=(WGBS_6h_pp-WGBS_18h_pp)/12,
         ACE_pp_per_h=(ACE_12h_pp-ACE_0h_pp)/12)
# "pooled" means counts were combined across genomic strands before
# percentages were taken. It need not equal the mean of the two estimates.
profiles <- bind_rows(mutate(pooled,strand="pooled"),split_reads) %>%
  select(scope,strand,hexamer,rc,all_of(fields))
print(table(profiles$scope,profiles$strand))
stopifnot(all(table(profiles$scope,profiles$strand)==256L),
          !anyDuplicated(profiles[c("scope","strand","hexamer")]),
          !anyNA(profiles))

# 3. Compare each oriented central word with its own complement.
# The first three cores match [AC]CG[AT] on only one side. The next
# three compare other asymmetric cores. Use every flanking pair once.
long <- tidyr::pivot_longer(profiles,all_of(fields),names_to="field",values_to="first")
partner <- long %>% select(scope,strand,rc=hexamer,field,second=first)
keys <- c("scope","strand","rc","field")
unmatched <- anti_join(long,partner,by=keys)
stopifnot(nrow(unmatched)==0L)
differences <- left_join(long,partner,by=keys,relationship="one-to-one") %>%
    mutate(core=substr(hexamer,2,5),partner=substr(rc,2,5),gap=first-second)
core_pairs <- differences %>% filter(core %in% cores)
stopifnot(!any(core_pairs$partner %in% cores))
summary_pairs <- core_pairs %>%
  group_by(scope,strand,core,partner,field) %>%
  summarise(n=n(),positive=sum(gap>0),mean=mean(first),opposite=mean(second),
            difference=mean(gap),min_difference=min(gap),max_difference=max(gap),.groups="drop")
stopifnot(all(summary_pairs$n==16L))
core <- summary_pairs %>% filter(strand=="pooled") %>% select(-strand)
strand <- summary_pairs %>% filter(strand!="pooled")
print(filter(summary_pairs,scope==masks[1],core=="CCGT",field %in% rates))
orientation <- differences %>% filter(strand!="pooled") %>%
  select(scope,hexamer,field,strand,gap) %>%
  tidyr::pivot_wider(names_from=strand,values_from=gap) %>%
  group_by(scope,field) %>% summarise(r=cor(.data[["+"]],.data[["-"]]),.groups="drop")
print(orientation)

# 4. A biochemical predictor is defined on eight bases. Match each
# orientation by the six bases at positions 2 through 7 in R.
scores <- read_control("biochemical_scores.tsv.gz")
stopifnot(nrow(scores)==4096L,!anyDuplicated(scores$plus_word),
          all(reverse_word(scores$plus_word)==scores$minus_word))
scores$word <- substr(scores$plus_word,2,7)
scores$other_word <- substr(scores$minus_word,2,7)
stopifnot(all(table(scores$word)==16L))
print(head(scores[c("plus_word","minus_word","word","other_word","difference_TM")]))
# Baselines are the level at 0 h for ACE and at 6 h for WGBS.
# A correlation using both orientations of a pair adds no independent
# observations. The comparison is descriptive and has no fitted p value.
compare_scores <- function(mask) {
  values <- filter(pooled,scope==mask)
  i <- match(scores$word,values$hexamer)
  j <- match(scores$other_word,values$hexamer)
  stopifnot(!anyNA(i),!anyNA(j),all(values$rc[i]==values$hexamer[j]))
  observed <- c(rates,"ACE_0h_pp","WGBS_6h_pp")
  first <- values[i,observed]
  gaps <- first - values[j,observed]
  for (name in external) {
    first[[name]] <- scores[[paste0("plus_",name)]]
    gaps[[name]] <- scores[[paste0("difference_",name)]]
  }
  bind_rows(lapply(rates,function(target) {
    data.frame(scope=mask,target=target,predictor=names(first),
               r_forward=as.vector(cor(first[[target]],first)),
               r_direction=as.vector(cor(gaps[[target]],gaps)))
  }))
}
correlations <- bind_rows(lapply(masks,compare_scores))
print(subset(correlations,scope==masks[1] & predictor %in% c("TM","E1","A")))
write_precise(profiles,file.path(tables,"profiles.tsv"))
write_precise(core_pairs,file.path(tables,"core_pairs.tsv"))
write_precise(core,file.path(tables,"core.tsv"))
write_precise(strand,file.path(tables,"strand.tsv"))
write_precise(orientation,file.path(tables,"orientation.tsv"))
write_precise(correlations,file.path(tables,"correlations.tsv"))
cat(nrow(summary_pairs),"core comparisons and",nrow(correlations),
    "score checks saved in",tables,"\n")
