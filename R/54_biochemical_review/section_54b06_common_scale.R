# 54_biochemical_review/section_54b06_common_scale.R
# Can one linear change of scale explain the adult EM strand gaps and chromatin means?
# Unit    One of four adult control–mutant pool pairs evaluated on an identical CpG set.
# Inputs  57h target rows and support, 57i paired results and the chromosome omissions.
# Outputs tables/affine.tsv, affine_support.tsv, affine_inputs.tsv and affine_omissions.tsv.
# From research/R in mariner_env run
# Rscript 54_biochemical_review/section_54b06_common_scale.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
em <- "57_em/tables"
tables <- "54_biochemical_review/tables"
dir.create(tables,showWarnings=FALSE,recursive=TRUE)
rules <- c("all3","all1","all5")
pairs <- c("M1","M2","F1","F2")
arms <- c("gain_Aclow","gain_KR")
threshold <- "strong"
sides <- read.delim(file.path(em,"sides.tsv.gz"))
pair_array <- readRDS(file.path(em,"sides_omissions.rds"))
targets <- readRDS(file.path(em,"side_targets.rds"))
by_screen <- read.delim(file.path(em,"sides_observed.tsv.gz"))

# 1. Each position has an absolute DNMT3A score difference of at
# least 2 SDs. At depth three, both strands in all eight pools must
# have at least three calls. The regions were classified using controls
# for normal gain and adult mutant data for the chromatin comparison.
# 57h excludes overlap between the two chromatin classes.
support <- by_screen %>%
  filter(rule %in% rules,method==threshold,group %in% arms) %>%
  select(screen,pair,group,rule,eligible,sites,lowest,ctrl_high,ctrl_low,mut_high,mut_low)
for (screen in names(targets)) for (depth in rules) {
  groups <- targets[[screen]][paste(arms,threshold,depth)]
  overlapping <- intersect(groups[[1]]$rows,groups[[2]]$rows)
  if (length(overlapping)) stop("Shared CpG panel row ",overlapping[1]," in ",screen)
  for (i in seq_along(arms)) {
    use <- support$screen==screen & support$rule==depth & support$group==arms[i]
    ids <- groups[[i]]$rows
    stopifnot(!anyDuplicated(ids),sum(use)==2L,all(support$sites[use]==length(ids)))
  }
}
print(support %>% group_by(group,rule) %>%
        summarise(min_sites=min(sites),max_sites=max(sites),.groups="drop"))

# 2. If mutant = a + b * control for every site and strand, subtracting
# two regions or subtracting the two strands removes a. Every difference
# should require the same b. Check the first male pair by hand.
first_pair <- support %>% filter(rule==rules[1],pair==pairs[1]) %>%
  group_by(group) %>%
  summarise(ctrl_mean=mean((ctrl_high+ctrl_low)/2),mut_mean=mean((mut_high+mut_low)/2),
            ctrl_gap=mean(ctrl_high-ctrl_low),mut_gap=mean(mut_high-mut_low),.groups="drop") %>%
  arrange(match(group,arms))
print(first_pair)
between <- (first_pair$mut_mean[1]-first_pair$mut_mean[2]) /
           (first_pair$ctrl_mean[1]-first_pair$ctrl_mean[2])
within_groups <- first_pair$mut_gap/first_pair$ctrl_gap
print(c(between=between,low_ac=within_groups[1],high_KR=within_groups[2]))

# 3. Apply the same subtraction to every chromosome omission. For
# the pooled value average the pairs first, before taking any ratios.
stopifnot(identical(dimnames(pair_array)[[2]],pairs),
          identical(dimnames(pair_array)[[3]],c("full",paste0("chr",1:19))),
          identical(sides$row,seq_len(nrow(sides))-1L),
          max(abs(pair_array[,,1]-as.matrix(sides[pairs])))<1e-12,
          max(abs(rowMeans(pair_array[,,1])-sides$estimate))<1e-12)
selected <- sides %>% filter(rule %in% rules,method==threshold,
    group %in% c(arms,"gain_KR_minus_gain_Aclow"),
    measure %in% c("ctrl_mean","mut_mean","ctrl_gap","mut_gap"))
pair_values <- function(depth,arm,variable) {
  j <- with(selected,which(rule==depth & group==arm & measure==variable))
  if (length(j)!=1) stop("Missing or duplicate measure ",paste(depth,arm,variable))
  v <- pair_array[selected$row[j]+1L,,]     # row number in 57i starts at zero
  rbind(v,pooled=colMeans(v))
}
# Each matrix has five rows (pairs then pooled) and 20 columns
# (full estimate then 19 chromosome omissions).
ratios <- function(depth) {
  value <- function(group,measure) pair_values(depth,group,measure)
  ctrl <- value(arms[1],"ctrl_mean")-value(arms[2],"ctrl_mean")
  mut <- value(arms[1],"mut_mean")-value(arms[2],"mut_mean")
  gap_ac <- value(arms[1],"ctrl_gap")
  gap_kr <- value(arms[2],"ctrl_gap")
  stopifnot(max(abs(ctrl+value("gain_KR_minus_gain_Aclow","ctrl_mean")))<1e-12,
            max(abs(mut+value("gain_KR_minus_gain_Aclow","mut_mean")))<1e-12,
            min(ctrl,gap_ac,gap_kr)>0)
  beta_between <- mut/ctrl
  beta_ac <- value(arms[1],"mut_gap")/gap_ac
  beta_kr <- value(arms[2],"mut_gap")/gap_kr
  list(ctrl_mean_Aclow_minus_KR=ctrl,mut_mean_Aclow_minus_KR=mut,
       beta_between=beta_between,beta_gain_Aclow=beta_ac,
       beta_between_minus_gain_Aclow=beta_between-beta_ac,
       beta_gain_KR=beta_kr,beta_between_minus_gain_KR=beta_between-beta_kr,
       beta_Aclow_minus_KR=beta_ac-beta_kr)
}
all_scales <- setNames(lapply(rules,ratios),rules)
print(all_scales[[1]]$beta_between[,1:4])
stopifnot(abs(all_scales[[1]]$beta_between[pairs[1],"full"]-between)<1e-12)

# 4. Each interval describes genomic variation conditional on the
# same four pairs. The omission variance below uses divisor 19.
# A difference of multipliers equal to zero would fit a common scale.
omitted <- results <- list()
for (depth in rules) for (metric in names(all_scales[[depth]])) {
  m <- all_scales[[depth]][[metric]]
  deleted <- m["pooled",-1]
  jackknife_se <- sqrt(18*mean((deleted-mean(deleted))^2))
  half <- qt(.975,18)*jackknife_se
  center <- m["pooled","full"]
  results[[length(results)+1L]] <- data.frame(rule=depth,measure=metric,
    pooled=center,chr_lo=center-half,chr_hi=center+half,as.list(m[pairs,"full"]))
  omitted[[length(omitted)+1L]] <- data.frame(rule=depth,measure=metric,
        pair=rep(rownames(m),ncol(m)),omission=rep(colnames(m),each=nrow(m)),value=c(m))
}
affine <- bind_rows(results)
print(filter(affine,rule==rules[1]))
write_precise(support,file.path(tables,"affine_support.tsv"))
write_precise(selected,file.path(tables,"affine_inputs.tsv"))
write_precise(affine,file.path(tables,"affine.tsv"))
write_precise(bind_rows(omitted),file.path(tables,"affine_omissions.tsv"))
cat("Saved",nrow(affine),"chromosome intervals in",tables,
    "\nA site-specific shift or a change of cell composition can evade this test.\n")
