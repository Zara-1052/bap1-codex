# 62_mixture_critique/section_62s_adult_pairs.R
# Does a single adult pair carry the difference between KR and Ac, or either strand slope?
# Unit    One mutant and control pool with the same sex and batch, each from three mice.
# Inputs  55b and 55e held-out assignments, 57d and 58e adult coefficients, 62a libraries.
# Outputs 62_mixture_critique/tables/observed_pairs*.tsv and pool_*.tsv.
# From research/R run   Rscript 62_mixture_critique/section_62s_adult_pairs.R

suppressPackageStartupMessages(library(dplyr))
source("62_mixture_critique/dna_inputs.R")
regulatory <- Sys.getenv("DNA_REGULATORY","55_regulatory/tables")
em_file <- "57_em/tables/effects.tsv.gz"
evoc_file <- "58_evoc/tables/estimates.tsv.gz"
pairs <- c("F1","F2","M1","M2")
libraries <- read.delim(file.path(out,"libraries.tsv"))

# 1. In 55 the adult number refers to the batch that supplied the controls
# for the screen. The other batch supplied the pair being measured.
adult <- libraries %>% filter(stage=="adult") %>%
  mutate(pair=paste0(toupper(substr(sex,1,1)),batch))
stopifnot(all(table(adult$pair,adult$condition)==1L),
          identical(adult$pair[adult$condition=="control"],pairs))
print(adult[,c("sample_id","condition","pair")])
main <- read.delim(file.path(regulatory,"gain_quadratic_main_assignments.tsv.gz"))
local <- read.delim(file.path(regulatory,"geography_screens.tsv.gz"))
dna <- bind_rows(
  main %>% filter(mode=="core",model=="calibrated") %>% mutate(method="calibrated"),
  main %>% filter(mode=="common",model=="full") %>% mutate(method="chromatin"),
  local %>% filter(scope=="rise",model=="Ub") %>% mutate(method="local_ub")
) %>% transmute(method,early,screen_batch=adult,pair=paste0(test_sex,3L-adult),
                arm=recode(arm,case="KR",other="Ac",difference="KR_minus_Ac"),total_adult)
duplicates <- dna %>% count(method,early,pair,arm) %>% filter(n!=1L)
if (nrow(duplicates)) {
  print(head(duplicates))
  stop("Repeated adult measurements within an early screen")
}
stopifnot(all(table(dna$method,dna$early,dna$pair,dna$arm)==1L),
          setequal(dna$early,1:2),setequal(dna$pair,pairs),all(main$direction=="gain"))
print(dna %>% filter(pair=="F1",method=="calibrated"))

# 2. Keep the original KR minus Ac subtraction for each screen. Mean
# over early screens within each pair, then give each pair one vote.
# The audit input had eleven significant digits for DNA amounts.
dna$handoff <- as.numeric(sprintf("%.11g",dna$total_adult))
averages <- dna %>% group_by(method,arm,pair) %>%
  summarise(value=mean(total_adult),handoff=mean(handoff),.groups="drop") %>%
  mutate(term=paste(method,arm,sep="_"))
for (method in unique(averages$method)) {
  m <- averages[averages$method==method,]
  by_pair <- xtabs(value ~ pair+arm,m)
  stopifnot(max(abs(by_pair[,"KR"]-by_pair[,"Ac"]-by_pair[,"KR_minus_Ac"]))<1e-9)
}
write_precise(dna,file.path(out,"pool_windows.tsv"))

# 3. For the same pairs the main assay fits used each pool's own
# coverage. Both files already average over the two early selections.
# A is the DNMT3A preference term. EM orders male pools first.
evoc <- read.delim(evoc_file) %>%
  filter(group=="gain",rule=="each1",term=="A",contrast=="adult",field %in% c("T","M","H"))
em <- read.delim(em_file) %>%
  filter(group=="gain",coverage=="each1",effect=="mut_minus_ctrl",response=="strand_T",term=="A")
stopifnot(nrow(evoc)==3L,nrow(em)==1L,setequal(evoc$field,c("T","M","H")))
strands <- bind_rows(
  evoc %>% transmute(term=paste0("evoc_slope_",field),across(all_of(pairs))),
  em %>% transmute(term="em_slope_T",across(all_of(pairs)))
)
slopes <- bind_rows(lapply(pairs,function(pair_id)
  data.frame(term=strands$term,pair=pair_id,value=strands[[pair_id]])))
slopes$handoff <- as.numeric(sprintf("%.12g",slopes$value))
values <- bind_rows(averages %>% select(term,pair,value,handoff),slopes)
stopifnot(all(table(values$term,values$pair)==1L))
write_precise(values,file.path(out,"pool_effects.tsv"))

# 4. This interval describes spread over four pairs. Their selection
# controls recur between folds. The omission below removes only a final
# measurement, so it does not test independence from a screening pool.
pair_summary <- function(term,x) {
  stopifnot(identical(names(x),pairs),all(is.finite(x)))
  mean_change <- mean(x)
  margin <- qt(.975,df=3)*sd(x)/sqrt(length(x))
  drop <- vapply(pairs,function(pair) mean(x[names(x)!=pair]),numeric(1))
  data.frame(term,t(x),value=mean_change,lo=mean_change-margin,hi=mean_change+margin,
             min_drop=min(drop),max_drop=max(drop),
             B1=mean(x[c("F1","M1")]),B2=mean(x[c("F2","M2")]),row.names=NULL)
}
example <- values %>% filter(term=="calibrated_KR_minus_Ac")
print(pair_summary("calibrated_KR_minus_Ac",setNames(example$value,example$pair)[pairs]))
terms <- c(unlist(lapply(c("calibrated","chromatin","local_ub"),function(method)
  paste(method,c("KR","Ac","KR_minus_Ac"),sep="_"))),
  "evoc_slope_T","evoc_slope_M","evoc_slope_H","em_slope_T")
effects <- printed <- omissions <- list()
for (term in terms) {
  d <- values[values$term==term,]
  x <- setNames(d$value,d$pair)[pairs]
  effects[[term]] <- pair_summary(term,x)
  printed[[term]] <- pair_summary(term,setNames(d$handoff,d$pair)[pairs])
  omissions[[term]] <- data.frame(term,omit=pairs,
    value=vapply(pairs,function(pair) mean(x[names(x)!=pair]),numeric(1)))
}
results <- bind_rows(effects)
print(results[,c("term","value","lo","hi","min_drop","max_drop")])
write_precise(results,file.path(out,"observed_pairs.tsv"))
write_precise(bind_rows(printed),file.path(out,"observed_pairs_handoff.tsv"))
write_precise(bind_rows(omissions),file.path(out,"pool_omissions.tsv"))
cat("Saved",nrow(results),"four-pair summaries and all individual omissions in",out,"\n")
