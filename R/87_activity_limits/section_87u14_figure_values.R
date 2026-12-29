# 87_activity_limits/section_87u14_figure_values.R
# Which measured quantities enter the developmental and activity figures?
# Unit: a weighted group, a library, or a withheld rank bin.
# Inputs: 87u03 control limits, 87u05 class effects, 87u07 deciles, 87u09 fifths and reference means.
# Outputs: figures/{reference,adult,classes,fifths,split_curves,figure_deciles,clipping}.tsv.
# Working directory: research/R
# Rscript 87_activity_limits/section_87u14_figure_values.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
root <- "87_activity_limits"
folder <- file.path(root,"figures")
dir.create(folder,showWarnings=FALSE)
table <- file.path(root,"tables")
balance <- read.delim(file.path(table,"specificity_balance.tsv"))
observed <- read.delim(file.path(table,"history_libraries.tsv"))
amounts <- read.delim(file.path(table,"amounts.tsv"))
quintiles <- read.delim(file.path(table,"quintiles.tsv"))
deciles <- read.delim(file.path(table,"deciles.tsv"))

# 1. Replay the eleven-significant-digit handoff to the figures.
# Divide each reference intensity by the mean across *both groups*
# at that age. Use actual days rather than equal spacing.
display <- function(x) as.numeric(sprintf("%.11g",x))
ref <- balance %>% filter(target=="Zhao",subset=="all",feature %in% c("d4","d8","d14")) %>%
    transmute(day=6+as.integer(sub("d","",feature)),high=display(high),low=display(low),
              average=(high+low)/2) %>% arrange(day) %>% mutate(first_x=row_number()-1L) %>%
    tidyr::pivot_longer(c(high,low),names_to="group",values_to="value") %>%
    mutate(relative=value/average)
print(ref)

# 2. Plot one symbol per library. Shade the entire range attainable
# in any control. Sort individuals by date and then by sample ID.
adult <- observed %>% filter(age=="adult",target=="Zhao",model=="all_measured",subset=="original") %>%
   arrange(genotype,date,sample) %>%
   mutate(observed=display(observed),maximum=display(max(hi_bound,na.rm=TRUE)),minimum=display(min(lo_bound,na.rm=TRUE)),
          center=as.numeric(genotype=="mut")) %>% group_by(genotype) %>%
   mutate(x=center+seq(-.2,.2,length.out=n()),average=mean(observed)) %>% ungroup()
classes <- amounts %>% filter(age=="adult",target=="Zhao",zone=="center") %>%
   transmute(mark,group,x=(mark=="ub")+ifelse(group=="high",-.085,.085),
             delta=display(delta),lo=display(lo),hi=display(hi))
fifths <- quintiles %>% filter(target=="Zhao",age=="adult") %>%
   transmute(date,rank,effect=display(effect),x=rank+(match(date,sort(unique(date)))-2)*.085) %>%
   group_by(rank) %>% mutate(average=mean(effect)) %>% ungroup()
print(fifths %>% distinct(rank,average))

# 3. Every date has equal weight in the decile figure. Independently
# derive the centered changes from ratio-of-mean CPM, then compare
# them with the saved within-split centering.
series <- deciles %>% filter(subset=="original",panel %in% c("frank","lineage"),
       (mark=="ac" & zone=="center") | (mark=="ub" & zone=="shoulders")) %>%
   select(panel,age,mark,zone,ac_hold,bin,ctrl_cpm,mut_cpm,shift_centered) %>%
   group_by(panel,age,mark,zone,ac_hold) %>%
   mutate(shift_centered=display(shift_centered),raw=log2(display(mut_cpm)/display(ctrl_cpm)),
          from_means=raw-mean(raw)) %>% ungroup()
mean_curves <- series %>% group_by(panel,age,mark,zone,bin) %>%
   summarize(mean_shift=mean(shift_centered),.groups="drop")
stopifnot(all(abs(series$from_means-series$shift_centered)<1e-9))
clipping <- series %>% mutate(early_min=ifelse(panel=="frank",-.72,-.48),
          early_max=ifelse(panel=="frank",.59,.52),revised_min=ifelse(panel=="frank",-.84,-.50),
          revised_max=ifelse(panel=="frank",.62,.65),
          clipped_first=shift_centered<early_min | shift_centered>early_max,
          clipped_final=shift_centered<revised_min | shift_centered>revised_max)
print(filter(clipping,clipped_first))
stopifnot(!any(clipping$clipped_final))
write_precise(ref,file.path(folder,"reference.tsv"))
write_precise(adult,file.path(folder,"adult.tsv"))
write_precise(classes,file.path(folder,"classes.tsv"))
write_precise(fifths,file.path(folder,"fifths.tsv"))
write_precise(series,file.path(folder,"split_curves.tsv"))
write_precise(mean_curves,file.path(folder,"figure_deciles.tsv"))
write_precise(clipping,file.path(folder,"clipping.tsv"))
cat("Saved",nrow(series),"split values and",nrow(mean_curves),"displayed means in",folder,"\n")
