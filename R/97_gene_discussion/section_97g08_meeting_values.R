# 97_gene_discussion/section_97g08_meeting_values.R
# What belongs beside each estimate on the lab meeting slides?
# Release 1, 4–7, 27, 28 and HTML 13–17. Unit is one reported quantity.
# Inputs are the biological measurements and contrasts from 97g01–07.
# Output is 97_gene_discussion/tables/meeting_values.tsv.
# Working directory is research/R
# Rscript 97_gene_discussion/section_97g08_meeting_values.R

source("shared/precision.R")
tables <- "97_gene_discussion/tables"
read <- function(stem) read.delim(file.path(tables,paste0(stem,".tsv")))
values <- list()

# 1. Compare genes over all sampled positions. Inside the top genes
# compare just the two local fifths. Keep the high and low means that
# form the between-gene difference at both ages.
support <- subset(read("ranking_support"),ranking=="ac20")
levels <- subset(read("fifth_levels"),ranking=="ac20")
top <- subset(levels,fifth==5)
bottom <- subset(levels,fifth==1 & stage=="adult")
slopes <- subset(read("slopes"),ranking=="ac20" & stage=="adult")
changes <- subset(read("changes"),ranking=="ac20")
local <- subset(changes,contrast=="fifth5")
values$population <- c(genes=sum(support$genes),top=top$genes[1],
  other=sum(support$genes[support$fifth<5]),bins=sum(support$bins),
  per_tail=support$intervals_per_tail[support$fifth==5],kb=5,confidence_percent=95)
values$overall <- c(top_P12_control=top$overall[top$condition=="control" & top$stage=="P12"],
  top_P12_mutant=top$overall[top$condition=="mutant" & top$stage=="P12"],
  top_control=top$overall[top$condition=="control" & top$stage=="adult"],
  top_mutant=top$overall[top$condition=="mutant" & top$stage=="adult"],
  bottom_control=bottom$overall[bottom$condition=="control"],bottom_mutant=bottom$overall[bottom$condition=="mutant"],
  bottom_change=bottom$overall[bottom$condition=="mutant"]-bottom$overall[bottom$condition=="control"])
opening <- subset(slopes,contrast=="between")
inside <- subset(slopes,contrast=="fifth5")
values$gaps <- c(between_control=opening$control,between_mutant=opening$mutant,
  local_control=inside$control,local_mutant=inside$mutant,adult=inside$change,
  other=slopes$change[slopes$contrast=="other"],P12=local$estimate[local$stage=="P12"],
  adult_lo=local$lo[local$stage=="adult"],adult_hi=local$hi[local$stage=="adult"],
  age=local$estimate[local$stage=="interaction"],age_lo=local$lo[local$stage=="interaction"],
  age_hi=local$hi[local$stage=="interaction"])

# 2. Signed percentages of all CGs and of the typed amount use
# different denominators. Some speaker notes state the size of a loss.
parts <- read("local_amounts")
for (mark in c("M","H","T","F")) {
  row <- parts[parts$measurement==mark, ]
  values[[mark]] <- c(low=row$low,high=row$high)
  if(row$low<0) values[[mark]] <- c(values[[mark]],low_loss= -row$low)
  if(row$high<0) values[[mark]] <- c(values[[mark]],high_loss= -row$high)
}
values$terms <- c(amount=parts$gap[parts$measurement=="amount"],
                  composition=parts$gap[parts$measurement=="composition"])
matching <- subset(read("matched_changes"),local=="ac20" & gene_rank=="ac20")
matched <- subset(matching,match=="weighted")
values$balance <- c(all=matching$adult[matching$match=="full"],common=matching$adult[matching$match=="common"],
  top=matched$top_n,other=matched$other_n,weighted=matched$adult,lo=matched$adult_lo,
  hi=matched$adult_hi,width=.1)

# 3. The gene set based on ubiquitin gain peaks is independent of the
# fifth analysis. Its share term excludes 114 undefined denominators.
peak <- read("peak_effects")
H <- subset(peak,measure=="adult")
T_values <- subset(peak,measure=="total")
early <- subset(peak,measure=="P12" & arm=="difference")
comparison <- subset(read("peak_age"),method=="suffix_pairs" & arm=="difference")
typed <- read("peak_components")
values$peak <- c(genes=unique(H$genes),inside=H$points[H$arm=="inside"],rest=H$points[H$arm=="rest"],
  total_inside=T_values$points[T_values$arm=="inside"],total_rest=T_values$points[T_values$arm=="rest"],
  control_inside=T_values$control[T_values$arm=="inside"],control_rest=T_values$control[T_values$arm=="rest"],
  early=early$points,age=comparison$change,lo=comparison$lo,hi=comparison$hi,
  defined=unique(typed$genes),share_loss_inside= -typed$F[typed$arm=="inside"],
  share_loss_rest= -typed$F[typed$arm=="rest"])
accessible <- read("accessible_effects")
all <- subset(accessible,selection=="all")
open_only <- subset(accessible,selection=="ATAC")
change <- read("accessible_changes")
values$ATAC <- c(genes=unique(accessible$genes),
  all_inside=all$effect[all$arm=="inside"],all_rest=all$effect[all$arm=="rest"],
  all_gap=all$effect[all$arm=="difference"],open_inside=open_only$effect[open_only$arm=="inside"],
  open_rest=open_only$effect[open_only$arm=="rest"],open_gap=open_only$effect[open_only$arm=="difference"],
  lower=open_only$lo[open_only$arm=="difference"],upper=open_only$hi[open_only$arm=="difference"],
  inside_change=change$change[change$arm=="inside"],rest_change=change$change[change$arm=="rest"])

# 4. The chemistry check uses the overlap of the two assays in the same
# animals. Keep the chromosome interval separate from the pool interval.
donors <- read("shared_mice")
assays <- read("matched_chemistries")
values$shared <- c(mice=sum(donors$mice),genes=unique(assays$genes),
  high=unique(assays$high_sites),low=unique(assays$low_sites),
  sites=unique(assays$high_sites+assays$low_sites))
for (assay in c("EM","evoC")) {
  row <- assays[assays$measure==assay, ]
  values[[assay]] <- c(high=row$high,low=row$low,gap=row$gap,lo=row$lo,hi=row$hi)
}
display <- do.call(rbind,lapply(names(values),function(name)
  data.frame(topic=name,quantity=names(values[[name]]),value=unname(values[[name]]))))
stopifnot(!anyDuplicated(display[c("topic","quantity")]),!anyNA(display))
print(subset(display,topic %in% c("gaps","terms","balance","shared")))
write_precise(display,file.path(tables,"meeting_values.tsv"))
cat(nrow(display),"named estimates and settings saved under",tables,"\n")
