# 97_explanations/section_97ex04_matched_windows.R
# Do the averages near 55% and 69% refer to the match on H2AK119ub gain?
# Unit    One 500 bp window with positive weight in one assignment.
# Inputs  45l marker and age screens, 55b2 calibration weights, 59i–j
#         H2AK119ub reads and weights, 79a pool names and 79g strand results.
# Outputs 97_explanations/tables/window_{eligibility.tsv.gz,weights.tsv.gz,
#         levels.tsv,means.tsv,strands.tsv}.
# From research/R in mariner_env run   Rscript 97_explanations/section_97ex04_matched_windows.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "97_explanations/tables"
panel <- readRDS("45_acquisition/tables/windows.rds")
libraries <- read.delim("45_acquisition/tables/libraries.tsv")
tests <- read.delim("79_same_sites/regions/assignments.tsv")
dna <- readRDS("79_same_sites/tables/window_dna.rds")
calibration <- readRDS("55_regulatory/ordered/gain_quadratic_main_weights.rds")
ub <- readRDS("59_masking/tables/raw_ub_6.rds")
read_match <- readRDS("59_masking/tables/rematch_ub_6_windows.rds")
transfers <- read.delim("79_same_sites/tables/assignments.tsv")
observed <- readRDS("79_same_sites/tables/transferred.rds")
id <- "w11F"

# 1. Adult mutant chromatin defines these exploratory groups. Keep
# the two discarded groups visible. Position is the original 45l
# zero-based row, not the row after any one screen.
stopifnot(identical(panel$chrom,dna$chrom),all(panel$start==dna$start),
  identical(panel$chrom,ub$chrom),all(panel$start==ub$start),
  !anyDuplicated(panel[c("chrom","start")]),all(panel$end==panel$start+500L))
eligible <- panel %>% transmute(site=row_number()-1L,chrom,start,end,n,gain11,gain12,gain21,gain22,
  KR=k4_pool>=10 & k4_d>.5 & ring_pool>=10 & ring_d>.5,
  Ac=ac_pool>=10 & ac_d< -0.5,
  arm=case_when(KR & Ac~"both", KR~"KR", Ac~"Ac", TRUE~"neither"),
  ub_count=ub$lab_count,ub_log2=ub$lab_logFC,
  positive_read_screen=ub_count>=3*6 & ub_log2>.5)
stopifnot(all(eligible$positive_read_screen==ub$lab_hit))
print(with(eligible[eligible$gain11,],table(arm,positive_read_screen)))
write_precise(eligible,file.path(out,"window_eligibility.tsv.gz"))

# 2. For each test sex there are four choices of discovery controls.
# The first comparison balances predicted normal DNA and annotation.
# The additional adjustment uses external measurements and a subset
# of other mutant responses. It can absorb part of the phenomenon.
normal <- calibration %>% filter((mode=="core" & model=="calibrated") |
                                (mode=="common" & model=="full")) %>%
    transmute(population=if_else(mode=="core","calibrated","additional"),
       assignment=paste0("w",early,adult,test_sex),site,
       arm=if_else(case,"KR","Ac"),weight)

# A separate match requires a measured H2AK119ub increase in six
# adult pairs. Its weights balance both the baseline and the change.
# 59i added 0.25 CPM to each group mean before taking a log ratio.
raw_U <- read_match %>% filter(scenario=="read_only") %>%
    transmute(population="read_only",assignment=paste0("w",early,adult,test_sex),
              site,arm,weight)
weights <- bind_rows(normal,raw_U) %>% left_join(eligible,by=c("site","arm"),relationship="many-to-one")
stopifnot(!anyNA(weights),min(weights$weight)>0,all(weights$positive_read_screen[weights$population=="read_only"]),
          !anyDuplicated(weights[c("assignment","site","population")]))
weights$assigned_gain <- FALSE
for (name in tests$column) {
  here <- weights$assignment==name
  weights$assigned_gain[here] <- weights[[paste0("gain",substr(name,2,3))]][here]
}
if (!all(weights$assigned_gain)) {
  print(head(weights[!weights$assigned_gain,]))
  stop("A positive weight fell outside its discovery screen")
}
write_precise(weights,file.path(out,"window_weights.tsv.gz"))

# 3. Follow one assignment to its four held-out pools. Compute
# percentages for each group before subtracting mutant minus control.
offset <- setNames(libraries$offset,libraries$sample_id)
groups <- c("P12_control","P12_mutant","adult_control","adult_mutant")
pool_columns <- function(name) {
  labels <- unlist(tests[tests$column==name,groups],use.names=FALSE)
  stopifnot(length(labels)==4L,all(labels %in% names(offset)))
  paste0("total",offset[labels])
}
one <- filter(weights,assignment==id,population=="calibrated",arm=="KR")
first <- dna[one$site+1L,pool_columns(id)]
print(head(cbind(one[c("site","chrom","start","weight")],first)))
print(colSums(first*one$weight))

# Give each assignment equal weight at the end. In particular a
# repeated adult pool never acquires extra weight because more windows
# happened to be eligible in one of its two early screens.
summaries <- list()
for (name in tests$column) {
  w <- filter(weights,assignment==name)
  signal <- dna[w$site+1L,pool_columns(name)]
  names(signal) <- groups
  summaries[[name]] <- bind_cols(w,signal) %>% group_by(population,assignment,arm) %>%
    summarise(windows=n(),mass=sum(weight),effective=mass^2/sum(weight^2),
         across(all_of(c(groups,"ub_log2")),~ weighted.mean(.x,weight)),.groups="drop") %>%
    mutate(P12=P12_mutant-P12_control,adult=adult_mutant-adult_control)
}
levels <- bind_rows(summaries)
stopifnot(max(abs(levels$mass-1))<1e-9,all(table(levels$population,levels$arm)==nrow(tests)))
means <- levels %>% group_by(population,arm) %>%
    summarise(across(c(P12_control,P12_mutant,adult_control,adult_mutant,P12,adult,ub_log2),mean),
              low_n=min(windows),high_n=max(windows),.groups="drop")
print(as.data.frame(means))
write_precise(levels,file.path(out,"window_levels.tsv"))
write_precise(means,file.path(out,"window_means.tsv"))

# 4. Observing the two strands in both assays selects only part of
# the original match. Recover the exact mass at each represented
# window from the sampled CpGs. The strand analysis averages the
# two strand percentages, giving them equal weight regardless of depth.
represented <- observed %>% filter(label=="all",mode %in% c("core","common")) %>%
   mutate(population=if_else(mode=="core","calibrated","additional"),
          assignment=paste0("w",screen,substr(pair,1,1))) %>%
   group_by(population,assignment,arm,site) %>% summarise(carried=sum(weight),.groups="drop")
linked <- left_join(normal,represented,by=c("population","assignment","arm","site"),relationship="one-to-one")
lost <- anti_join(represented,normal,by=c("population","assignment","arm","site"))
stopifnot(!nrow(lost),max(abs(linked$weight-linked$carried),na.rm=TRUE)<1e-12)
print(head(filter(linked,is.na(carried))))
links <- linked %>% group_by(population,assignment,arm) %>%
     summarise(all_windows=n(),transferred=sum(!is.na(carried)),retained=sum(carried,na.rm=TRUE),.groups="drop")
strands <- transfers %>% filter(label=="all",mode %in% c("core","common")) %>%
   transmute(population=if_else(mode=="core","calibrated","additional"),arm,
     assignment=paste0("w",screen,substr(pair,1,1)),pair,sites,windows,original_windows,mass,
     T_d_mean,T_d_slope,EM_d_mean,EM_d_slope) %>%
   left_join(links,by=c("population","assignment","arm"),relationship="one-to-one")
stopifnot(!anyNA(strands),all(strands$windows==strands$transferred),
  all(strands$original_windows==strands$all_windows),max(abs(strands$mass-strands$retained))<1e-10)
print(strands %>% group_by(population,arm) %>%
      summarise(across(c(T_d_mean,T_d_slope,EM_d_mean,EM_d_slope,retained),mean),.groups="drop"))
write_precise(strands,file.path(out,"window_strands.tsv"))
cat("Saved the window populations and separate strand comparison in",out,"\n")
