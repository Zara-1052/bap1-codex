# 60_composition/section_60m_class_ranges.R
# Can any substitution among mature reference classes match a single observed shift?
# Unit    A class mean or a sex-by-batch pair difference, in percentage points
# Inputs  60h laboratory changes, 60k2 and 60l2 reference profiles
# Outputs 60_composition/tables/{contrast_ranges,mixture_exchange}_* and atac_*.tsv
# From research/R in mariner_env run   Rscript 60_composition/section_60m_class_ranges.R

suppressPackageStartupMessages(library(dplyr))
source("60_composition/mixture_inputs.R")
out <- "60_composition/tables"
samples <- read.delim(file.path(out,"lab_samples.tsv"))
tables <- mixture_tables("sum")
primary <- mixture_data(tables)
x <- primary$targets[atac_targets, ]

# 60m.1  Compare lower versus higher ATAC at the center and in flanks
# This difference cancels any spatially uniform offset. If a fraction f
# of DNA is replaced, the largest possible contrast is f times the range
# among class profiles, conditional on these reference measurements.
classes <- data.frame(cell = colnames(x),loss_core = x[1, ],loss_flank = x[2, ],gain_core = x[3, ],gain_flank = x[4, ],
                      row.names = NULL) %>%
  mutate(loss_spatial = loss_core-loss_flank,gain_spatial = gain_core-gain_flank,
         cores = loss_core-gain_core,flanks = loss_flank-gain_flank)
print(classes)
lab <- as.matrix(primary$lab_target[1:4,pool_labels])
contrasts <- lab[1:2, ]-lab[3:4, ]
differences <- t(contrasts[,5:8]-contrasts[,1:4])
pairs <- data.frame(ctrl_id = samples$sample_id[1:4],mut_id = samples$sample_id[5:8],
                    core = differences[,1],flank = differences[,2],row.names = NULL)
print(pairs)
cat("Required replacement for central contrast",abs(mean(pairs$core))/diff(range(classes$cores)),"\n")
readr::write_tsv(classes,file.path(out,"atac_reference_summary.tsv"),num_threads = 1)
readr::write_tsv(pairs,file.path(out,"atac_sex_batch_differences.tsv"),num_threads = 1)

# 60m.2  Retain all sixteen within-stratum genotype reassignments
# Four pairs provide limited sign resolution even for consistent effects.
signs <- as.matrix(expand.grid(rep(list(c(-1,1)),4L)))[,4:1]
draw <- signs %*% differences/4
flips <- data.frame(assignment = apply(signs,1,function(x) paste(ifelse(x == 1,"+","-"),collapse = "")),
                    core_difference = draw[,1],flank_difference = draw[,2])
extreme <- colSums(sweep(abs(draw),2,abs(colMeans(differences))-1e-7,">="))
print(data.frame(extreme,assignments = nrow(signs),two_sided = extreme/nrow(signs)))
readr::write_tsv(flips,file.path(out,"atac_genotype_flips.tsv"),num_threads = 1)

# 60m.3  Test each absolute change on its own
# min_exchange_near uses whichever confidence limit is closer to zero,
# or zero if the interval contains zero. This calculation fixes offset at zero.
exchange <- function(s,spec) {
  z <- s$lab_target
  a <- s$targets
  low <- apply(a,1,min)
  high <- apply(a,1,max)
  span <- high-low
  data.frame(panel = z$panel,ctrl = z$control,mutant = z$mutant,delta = z$delta,lo = z$lo,hi = z$hi,
    min_type = s$classes[apply(a,1,which.min)],max_type = s$classes[apply(a,1,which.max)],
    min_pp = low,max_pp = high,range_pp = span,min_exchange = abs(z$delta)/span,
    min_exchange_near = pmax(0,z$lo,-z$hi)/span,spec,row.names = NULL)
}

# 60m.4  Repeat the contrasts under different reference and coverage choices
# First subtract within a library, then compare genotypes. For regional
# bins average high-minus-low U at the two PC extremes with equal weights.
questions <- list(closing_center = c(atac_loss_core = 1),opening_center = c(atac_gain_core = 1),
  center_contrast = c(atac_loss_core = 1,atac_gain_core = -1),
  flank_contrast = c(atac_loss_flank = 1,atac_gain_flank = -1),
  frank_centers = c(frank_Late_core = 1,frank_Early_core = -1),
  frank_flanks = c(frank_Late_flank = 1,frank_Early_flank = -1),
  U_low_PC = c(U5_P1 = 1,U1_P1 = -1),U_high_PC = c(U5_P5 = 1,U1_P5 = -1),
  U_both_PC = c(U5_P1 = .5,U1_P1 = -.5,U5_P5 = .5,U1_P5 = -.5))
contrast_range <- function(s,name,tag) {
  terms <- questions[[name]]
  idx <- match(names(terms),s$lab_target$panel)
  stopifnot(!anyNA(idx))
  reference <- drop(crossprod(terms,s$targets[idx, ,drop = FALSE]))
  observation <- drop(crossprod(terms,as.matrix(s$lab_target[idx,pool_labels])))
  delta <- observation[5:8]-observation[1:4]
  mean_pp <- mean(delta)
  margin <- qt(.975,3)*sd(delta)/2
  span <- diff(range(reference))
  data.frame(support = tag,contrast = name,mean_ctrl = mean(observation[1:4]),mean_mut = mean(observation[5:8]),
    delta = mean_pp,lo = mean_pp-margin,hi = mean_pp+margin,min_type = s$classes[which.min(reference)],
    max_type = s$classes[which.max(reference)],min_pp = min(reference),max_pp = max(reference),
    range_pp = span,least_tv = abs(mean_pp)/span,batch1 = mean(delta[c(1,3)]),batch2 = mean(delta[c(2,4)]),
    as.list(reference),check.names = FALSE,row.names = NULL)
}
for (kind in c("sum","mod")) {
  tables <- mixture_tables(kind)
  single <- bind_rows(lapply(versions,function(spec) exchange(mixture_data(tables,spec),spec)))
  support <- support_series(tables)
  ranges <- bind_rows(lapply(names(support),function(tag) {
    bind_rows(lapply(names(questions),function(name) contrast_range(support[[tag]],name,tag)))
  }))
  print(ranges %>% filter(contrast == "flank_contrast") %>% select(support,delta,lo,hi,range_pp,least_tv))
  readr::write_tsv(single,file.path(out,paste0("mixture_exchange_",kind,".tsv")),num_threads = 1)
  readr::write_tsv(ranges,file.path(out,paste0("contrast_ranges_",kind,".tsv")),num_threads = 1)
}
cat("Saved reference ranges and paired comparisons to",out,"\n")
