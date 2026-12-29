# 89_kinetics/section_89b_endpoints.R
# Which windows and libraries support the P12 and adult compositions?
# Unit is one window group by assignment, pool and omitted chromosome.
# Inputs are 89a chromosome sums and memberships plus 45b pool assignments.
# Outputs in 89_kinetics/tables are support.tsv, pool_means.tsv.gz and endpoints.tsv.
# Working directory is research/R
# Rscript 89_kinetics/section_89b_endpoints.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
source("45_acquisition/trajectories.R")
tables <- "89_kinetics/tables"
pool_roles <- read.delim("45_acquisition/tables/age_roles.tsv")
counts <- data.table::fread(file.path(tables,"window_counts.tsv.gz"),data.table=FALSE)
chromosomes <- data.table::fread(file.path(tables,"composition_chrom.tsv.gz"),data.table=FALSE)
chemistry <- c("mc","hmc","total","unresolved","mean_depth")
keys <- c("chrom","early","late","direction","selection","offset")
minimum_windows <- 20

# 1. Each control assignment supplies eight evaluation pools. Keep a row
# when one chromosome has no matching tiles. It contributes zero to both
# numerator and denominator, never a zero percentage in the final mean.
evaluate <- pool_roles %>%
  filter(role=="evaluation") %>%
  mutate(stage=paste(stage,if_else(condition=="control","ctrl","mut"),sep="_"),
         sex=if_else(sex=="female","F","M")) %>%
  select(early,late,offset,sample_id,stage,sex)
stopifnot(nrow(evaluate)==32,!anyDuplicated(evaluate[c("early","late","offset")]))
panel <- inner_join(counts,evaluate,by=c("early","late"),relationship="many-to-many")
stopifnot(nrow(panel)==8*nrow(counts))
missing <- anti_join(panel,chromosomes,by=keys)
unexpected <- anti_join(chromosomes,panel,by=keys)
cat(nrow(missing),"empty chromosome and pool entries,",nrow(unexpected),"unexpected entries\n")
if(any(missing$n>0) || nrow(unexpected)) {
  print(head(bind_rows(filter(missing,n>0),unexpected)))
  stop("Eligible chromosome and pool absent or repeated")
}
totals <- left_join(panel,select(chromosomes,all_of(c(keys,chemistry))),
                    by=keys,relationship="one-to-one") %>%
  mutate(across(all_of(chemistry), ~if_else(n==0,0,.x)))
stopifnot(!anyNA(totals))

# 2. Remove each chromosome's numerator and support together. Check this
# first for one held-out pool before extending to the complete panel.
example <- totals %>% filter(direction=="loss",selection=="at_least_20",
                              early==1,late==1,stage=="adult_mut",sex=="F")
print(example %>% select(chrom,n,hmc,mean_depth) %>% head())
cat("Adult mutant 5hmCG for",example$sample_id[1],"\n")
print(c(full=sum(example$hmc)/sum(example$n),
        omit_chr19=sum(example$hmc[example$chrom!="chr19"])/sum(example$n[example$chrom!="chr19"])))
fields <- c("n",chemistry)
grouped <- group_by(totals,direction,selection,early,late,stage,sex,sample_id,offset)
full <- summarise(grouped,omit="full",across(all_of(fields),sum),.groups="drop")
omitted <- reframe(grouped,omit=chrom,across(all_of(fields), ~sum(.x)-.x))
all_sums <- bind_rows(full,omitted)
sizes <- all_sums %>%
  group_by(direction,selection,early,late,omit) %>%
  summarise(pools=n(),denominators=n_distinct(n),windows=first(n),.groups="drop")
stopifnot(all(sizes$pools==8),all(sizes$denominators==1))

# 3. An entirely empty adult band cannot be fitted. In particular, a
# ≥20 point increase from a nonnegative value cannot end below 20.
# The original model also required ≥20 windows after every omission.
support <- sizes %>%
  group_by(direction,selection) %>%
  summarise(assignments=sum(omit=="full" & windows>0),
            n_min=min(windows[omit=="full"]),n_max=max(windows[omit=="full"]),
            omission_min=min(windows[omit!="full"]),.groups="drop") %>%
  mutate(status=case_when(assignments==0 ~ "absent in all assignments",
                          assignments<4 ~ "missing group",
                          omission_min < minimum_windows ~ "fewer than 20 windows at an omission",
                          TRUE ~ "eligible"))
print(filter(support,status!="eligible"))
write_precise(support,file.path(tables,"support.tsv"))

# 4. Each tile now has equal weight within a pool. Every assignment and
# sex gets equal weight across pools, even if their numbers of tiles differ.
means <- all_sums %>%
  semi_join(filter(support,status=="eligible"),by=c("direction","selection")) %>%
  mutate(across(all_of(chemistry), ~.x / n))
stopifnot(max(abs(with(means,mc+hmc+unresolved-total))) < 1e-6)
by_stage <- means %>% filter(omit=="full") %>%
  group_by(direction,selection,stage) %>%
  summarise(across(all_of(chemistry),mean),assignments=n(),.groups="drop")
stopifnot(all(by_stage$assignments==8))

# 5. Select a direction for the four peak-only panels using control total
# modification including unresolved calls. Compare the typed M+H separately.
paths <- by_stage %>% group_by(direction,selection) %>%
  summarise(normal_change=total[stage=="adult_ctrl"]-total[stage=="P12_ctrl"],.groups="drop") %>%
  mutate(path=case_when(direction!="by_mean" ~ direction,normal_change<0 ~ "loss",TRUE ~ "gain"))
print(filter(paths,direction=="by_mean"))
headers <- inner_join(paths,support,by=c("direction","selection"),relationship="one-to-one") %>%
  select(direction,path,selection,n_min,n_max)
endpoints <- left_join(by_stage,headers,by=c("direction","selection"),relationship="many-to-one") %>%
  arrange(direction,selection,match(stage,stage_names)) %>%
  select(direction,path,selection,n_min,n_max,stage,all_of(chemistry))
print(endpoints %>% filter(selection=="at_least_20") %>% mutate(typed=mc+hmc))
write_precise(means,file.path(tables,"pool_means.tsv.gz"))
write_precise(endpoints,file.path(tables,"endpoints.tsv"))
cat(nrow(endpoints),"endpoint rows saved under",tables,"\n")
