# 97_explanations/section_97ex02_strand_slopes.R
# Does the adult change with sequence come from 5mCG or 5hmCG?
# Unit    Slope in percentage points per one-orientation preference SD.
# Inputs  57a paired EM counts, 57c score design and sample coefficients,
#         58f and 97ex01 paired chemical slopes with common and varying support.
# Outputs 97_explanations/tables/{first_em_sites.tsv.gz,em_screens.tsv,
#         em_pairs.tsv,em_slopes.tsv,evoc_slopes.tsv,evoc_balance.tsv}.
# From research/R in mariner_env run   Rscript 97_explanations/section_97ex02_strand_slopes.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "97_explanations/tables"
em <- "57_em/tables"
observed <- readRDS(file.path(em,"paired.rds"))
design <- readRDS(file.path(em,"design.rds"))
fits <- read.delim(file.path(em,"pools.tsv.gz"))
libraries <- read.delim(file.path(out,"adult_pairs.tsv"))
chemical <- read.delim(file.path(out,"fit_pairs.tsv"))
example <- "ctrl_M1"

# 1. Start with one male adult control. Screen 12 uses P12 suffix 1
# and adult batch 2 controls. A gain here means an increase of at
# least 20 points in that separate developmental comparison.
p <- observed$panel
covered <- apply(observed$depth[,example,],1L,min)>=1L
use <- p$tail & p$gain12 & covered
plus <- 100*observed$methylated[use,example,1]/observed$depth[use,example,1]
minus <- 100*observed$methylated[use,example,2]/observed$depth[use,example,2]
strand <- data.frame(p[use,c("chrom","pos0","start")],design[use,],plus,minus,
                     difference=plus-minus)
print(head(strand))
write_precise(strand,file.path(out,"first_em_sites.tsv.gz"))

# The enzyme scores already are forward minus reverse, in units
# standardized separately over the two sets of 4,096 eight-base words.
# Keep all four scores and the two displaced controls in the fit.
model <- lm(difference ~ A+B+TM+D1+shift_A+shift_TM,data=strand)
print(coef(model))
cat(nrow(strand),"dyads in",example,"with a measured percentage on each strand\n")

# 2. Each adult is measured in two screens with different P12 controls.
# Average those screens within pair, retaining the actual support. The
# stable group uses the separate random sample and a ±5 point rule.
screens <- fits %>% filter(group %in% c("gain","stable"),response=="strand_T",coverage=="each1") %>%
    dplyr::select(group,sample,screen,pair,eligible,measured,A) %>%
    left_join(libraries %>% dplyr::select(sample=EM,pair,sex,batch,condition),by=c("sample","pair"))
stopifnot(!anyNA(screens),all(screens$screen%%10L!=screens$batch),
          !anyDuplicated(screens[c("group","sample","screen")]),
          all(table(screens$group,screens$sample)==2L))
pairs <- screens %>% group_by(group,pair) %>% summarise(
  control=mean(A[condition=="ctrl"]),mutant=mean(A[condition=="mut"]),
  change=mutant-control,.groups="drop")
print(pairs)
slopes <- pairs %>% group_by(group) %>% summarise(
  control=mean(control),mutant=mean(mutant),pairs=n(),se=sd(change)/sqrt(pairs),
  change=mean(change),low=change-qt(.975,pairs-1)*se,high=change+qt(.975,pairs-1)*se,
  attenuation_pct=100*(control-mutant)/control,.groups="drop")
print(slopes)
write_precise(screens,file.path(out,"em_screens.tsv"))
write_precise(pairs,file.path(out,"em_pairs.tsv"))
write_precise(slopes,file.path(out,"em_slopes.tsv"))

# 3. In evoC, distinguish the change with age in each genotype
# from the adult genotype difference. Each screen contributes equally.
# each1 requires one call per strand in the measured library.
# all1 and all3 require one or three in every one of the 16 libraries.
levels <- chemical %>% group_by(rule,field,age,genotype) %>%
  summarise(slope=mean(qr),minimum=min(available),maximum=max(available),screens=n(),.groups="drop")
print(filter(levels,rule=="each1",field=="T"))
effects <- levels %>% group_by(rule,field) %>% summarise(
   P12_ctrl=slope[age=="P12" & genotype=="ctrl"],P12_mut=slope[age=="P12" & genotype=="mut"],
   adult_ctrl=slope[age=="adult" & genotype=="ctrl"],adult_mut=slope[age=="adult" & genotype=="mut"],
   P12=P12_mut-P12_ctrl,adult=adult_mut-adult_ctrl,normal=adult_ctrl-P12_ctrl,
   mut_age=adult_mut-P12_mut,interaction=adult-P12,.groups="drop")
stopifnot(all(levels$screens==8L),max(abs(effects$interaction-(effects$mut_age-effects$normal)))<1e-12)
print(as.data.frame(effects))
write_precise(effects,file.path(out,"evoc_slopes.tsv"))

# 4. Oxidation transferring material solely from M to H preserves
# M+H. With identical design and coverage the coefficients must also
# add, with one more term for modified calls of unknown type.
balance <- bind_rows(lapply(c("P12","adult","normal","mut_age","interaction"),function(term) {
  effects %>% group_by(rule) %>% summarise(contrast=term,
      total=.data[[term]][field=="T"],m=.data[[term]][field=="M"],
      h=.data[[term]][field=="H"],untyped=.data[[term]][field=="untyped"],
      typed=m+h,remaining=total-typed-untyped,.groups="drop")
}))
stopifnot(max(abs(balance$remaining))<1e-10)
print(filter(balance,rule=="each1"))
write_precise(balance,file.path(out,"evoc_balance.tsv"))
cat("Saved the separate slope and chemical comparisons in",out,"\n")
