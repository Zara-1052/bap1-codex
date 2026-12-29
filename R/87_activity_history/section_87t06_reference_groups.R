# 87_activity_history/section_87t06_reference_groups.R
# What does a “later” site mean in each normal reference?
# Unit: a distal DHS or a P14-active atlas site with a fixed chromosome and summit.
# Inputs: 41e peaks, 37r scores, 37s2 and 37t2 weights, 87t01 sites.
# Outputs: tables/history_groups.rds, reference_selection.rds, reference_support.tsv.
# Working directory: research/R
# Rscript 87_activity_history/section_87t06_reference_groups.R

suppressPackageStartupMessages(library(dplyr))
source("87_activity_history/history_counts.R")
source("87_activity_history/history_groups.R")
nuclear <- "37_nuclear/tables"
frank <- readRDS("41_development/tables/frank/anchors.rds")
scores <- read.delim(file.path(nuclear,"normal_lineage_scores_10g.tsv.gz"))
sites <- load_history("sites")
matched <- as.data.frame(readRDS(file.path(nuclear,"history_weights.rds")))
splits <- as.data.frame(readRDS(file.path(nuclear,"temporal_split_weights.rds")))

# 1. A strict Frank class requires both peak replicates at one age
# and neither at the other. Compare with a one-replicate rule only
# to show how many additional sites it admits.
frank_selection <- frank %>%
  transmute(chrom,center,source_index=row_number()-1L,ac_class,clean,distal,
    distal_check=tss_dist>2000 & !cgi, eligible=clean & distal_check,
    p7=(ac_P7_r1>0)+(ac_P7_r2>0),p60=(ac_P60_r1>0)+(ac_P60_r2>0),
    early=p7==2 & p60==0,late=p7==0 & p60==2,
    any_early=p7>=1 & p60==0,any_late=p7==0 & p60>=1)
print(with(frank_selection,table(eligible,ac_class)))
eligible <- filter(frank_selection,eligible)
print(colSums(eligible[c("early","late","any_early","any_late")]))
peaks <- cbind(high=scale_group(sites$panel=="frank" & sites$label=="Late"),
               low=scale_group(sites$panel=="frank" & sites$label=="Early"))

# 2. At a given P14 activity level there are two different questions.
# Which sites activate late in whole cerebellum at a similar sorted-cell
# ranking? Which activate later in sorted cells at a similar whole-tissue
# ranking? Each site may enter both analyses, once per question.
boundaries <- quantile(scores$d8,seq(0,1,.1),type=7)
mid <- cut(scores$d8,boundaries,include.lowest=TRUE,labels=FALSE)-1L
state <- conditional_history(scores$Frank,scores$Zhao,mid)
timing <- conditional_history(scores$Zhao,scores$Frank,mid)
atlas <- scores %>% select(source_index,chrom,center,d8,mid_bin,Frank,Zhao)
atlas$decile <- mid
print(table(state$group,timing$group))
example <- which(state$group==1 & timing$group==-1)
print(head(cbind(atlas,Frank_given_Zhao=state$group,Zhao_given_Frank=timing$group)[example,]))
selection <- list(frank=frank_selection,atlas=atlas,Frank=state,Zhao=timing,boundaries=boundaries)
saveRDS(selection,file.path(history_tables,"reference_selection.rds"))

# 3. Reuse the fitted 37s2 and 37t2 overlap weights. c identifies
# a control chromatin arm and h a DNA arm. DNA has no role in the
# chromatin-only model, so keep that model just once per c.
external <- matched %>% filter(model %in% c("all_measured","raw")) %>%
    transmute(target,model,c=-1L,h=-1L,source_index,chrom,center,high=w_high,low=w_low)
internal <- splits %>% filter(model=="study_both" | (model=="study_chromatin" & h==0)) %>%
    select(target,model,c,h,source_index,chrom,center,high,low)
controls <- bind_rows(external,internal)
key <- controls %>% distinct(target,model,c,h) %>% arrange(c>=0,target,model,c,h,.locale="C")
pairs <- lapply(seq_len(nrow(key)),function(i) {
  w <- semi_join(controls,key[i,],by=c("target","model","c","h"))
  indexed_groups(sites,w)
})
key <- bind_rows(data.frame(target="FrankPeaks",model="raw",c=-1L,h=-1L),key)
pairs <- c(list(peaks),pairs)
groups <- list(key=key,pairs=pairs)
saveRDS(groups,file.path(history_tables,"history_groups.rds"))

# 4. Effective size is the reciprocal sum of squared group weights.
# Inspect it alongside the count of sites with positive weight.
support <- bind_cols(key,bind_rows(lapply(pairs,function(w)
    data.frame(n_high=sum(w[,1]>0),n_low=sum(w[,2]>0),
               ess_high=1/sum(w[,1]^2),ess_low=1/sum(w[,2]^2)))))
print(support)
write_precise(support,file.path(history_tables,"reference_support.tsv"))
cat("Saved reference selections and",nrow(key),"pairs of weights in",history_tables,"\n")
