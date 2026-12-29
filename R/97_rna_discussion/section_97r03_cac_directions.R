# 97_rna_discussion/section_97r03_cac_directions.R
# How often does protected CAC move in the same direction as GST?
# Unit    One tested autosomal GST interval outside Cre regions.
# Inputs  66l4 pooled EM-seq and DiffBind fields, 96mc02 original interval widths.
# Outputs 97_rna_discussion/tables/cac_{directions.tsv,observations.tsv.gz,exceptions.tsv.gz}.
# From research/R in mariner_env run   Rscript 97_rna_discussion/section_97r03_cac_directions.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "97_rna_discussion/tables"
signals <- as.data.frame(readRDS("66_noncg/tables/GST401_inputs.rds"))
windows <- read.delim("96_matched_centers/tables/probe_members.tsv.gz")
fdr <- .05
tolerance_points <- 1e-6
display <- c(-19,36)

# 1. Rejoin by genomic interval and zero-based source row. Select the
# direction by GST alone, before examining the DNA values. The group
# tracks retain the same measured CAC positions in both conditions.
keys <- c("row","chr","start","end")
measurements <- signals %>%
  select(all_of(keys),Fold=prior_Fold,FDR=prior_FDR,core_cre,signal_ok)
unmatched <- anti_join(measurements,windows,by=keys)
if (nrow(unmatched)) {
  print(head(unmatched))
  stop("Missing CAC measurement row")
}
data <- left_join(windows,measurements,by=keys,relationship="one-to-one")
data$group_new <- with(data,case_when(
   FDR<fdr & Fold>0 ~ "up",FDR<fdr & Fold<0 ~ "down",TRUE ~ "invariant"))
stopifnot(nrow(data)==nrow(measurements),!anyNA(data$FDR),!any(data$core_cre),
          all(data$group==data$group_new),all(data$end-data$start==data$width))
print(table(data$group,data$width==401L))

# 2. At an interval with no observed pair, the DNA change is undefined.
# A tie is a measured change within a millionth of a percentage point.
# The displayed range clips the curve, leaving its denominator intact.
data <- data %>% mutate(control_pct=100*control/ifelse(sites>0,sites,NA_real_),
  mutant_pct=100*mutant/ifelse(sites>0,sites,NA_real_),
  delta=100*(mutant-control)/ifelse(sites>0,sites,NA_real_),
  call=case_when(is.na(delta)~"missing",delta>tolerance_points~"increase",
          delta< -tolerance_points~"decrease",TRUE~"tie"),
  no_reference_CG=reference_cg==0L & width==401L,
  within_axis=delta>=display[1] & delta<=display[2])
stopifnot(all(data$call==data$direction),identical(is.na(data$delta),is.na(data$points)),
          max(abs(data$points-data$delta),na.rm=TRUE)<1e-12)
print(table(data$group,data$call))
print(head(filter(data,group=="up",call=="decrease")))

# 3. A cumulative distribution counts all observed intervals up to x.
# At zero the complement is the fraction strictly positive. Here every
# tie is exactly zero. Rank tied rows by their original input order.
curve <- data %>% filter(!is.na(delta)) %>%
  arrange(match(group,c("down","invariant","up")),delta) %>%
  group_by(group) %>% mutate(cumulative=row_number()/n()) %>% ungroup()
stopifnot(all(curve$delta[curve$call=="tie"]==0))
exceptions <- data %>% filter(call %in% c("tie","missing") | width!=401L |
                       (group=="up" & call!="increase") | (group=="down" & call!="decrease"))
write_precise(curve,file.path(out,"cac_observations.tsv.gz"))
write_precise(exceptions,file.path(out,"cac_exceptions.tsv.gz"))

# 4. The slide counts use the submitted widths. The no-CG test
# additionally requires an exact 401 bp window and no reference CpG.
count_signs <- function(rows) {
  rows %>% group_by(group) %>% summarise(
    n_input=n(),n_with_sites=sum(sites>0L),missing=sum(call=="missing"),
    n_increase=sum(call=="increase"),n_decrease=sum(call=="decrease"),n_within=sum(call=="tie"),
    below_axis=sum(delta<display[1],na.rm=TRUE),above_axis=sum(delta>display[2],na.rm=TRUE),
    .groups="drop") %>%
    mutate(pct_up=100*n_increase/n_with_sites,pct_down=100*n_decrease/n_with_sites)
}
summary <- bind_rows(noncre=count_signs(data),noCG=count_signs(filter(data,no_reference_CG)),.id="subset")
stopifnot(all(summary$n_with_sites==summary$n_increase+summary$n_decrease+summary$n_within))
print(as.data.frame(summary))
write_precise(summary,file.path(out,"cac_directions.tsv"))
cat("Saved",nrow(curve),"observed intervals and",nrow(exceptions),"exceptions under",out,"\n")
# The separate 96mc02 width sensitivity reports the 401 bp subset.
# A direction from pooled EM-seq gives no per-window significance test.
