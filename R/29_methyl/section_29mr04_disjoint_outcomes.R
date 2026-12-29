# 29_methyl/section_29mr04_disjoint_outcomes.R
# Do the two marks still separate the response when initial levels come from different animals?
# Unit    a four-arm comparison of 4,752 sites or 760 one-site-per-gene assignments
# Inputs  29l1–2 fitted rotations, 29l4 additional direct matching, 29l5 held assays and gene signal
# Outputs 29_methyl/tables/ methyl_disjoint effects, samples and the stability of nine weight sets per population
# From research/R in mariner_env run
# Rscript 29_methyl/section_29mr04_disjoint_outcomes.R

library(data.table)
setDTthreads(1L)
source("29_methyl/outcomes.R")
out <- methyl_root
populations <- c("main","genes","control_A","control_B","direct")
held_fields <- c(rna_25kb="held_rna_broad",rna_exact="held_rna_local",gene_RNA="held_gene_RNA")
columns <- c("choose_k","choose_m","baseline_k_ids","verify_k")

# 29mr04.1  Follow a summit across the 288 assignments ----
# A site may enter several groups *across* assignments. Inspect
# this before interpreting the pooled difference as a comparison
# of two distinct lists of genomic positions.
d <- four_panel("main")$d
labels <- readRDS(file.path(group_root,"methyl_disjoint_main_groups.rds"))
base <- fread(file.path(group_root,"methyl_disjoint_main_weights.tsv.gz"))
example <- d$landmark[which(apply(labels,1L,uniqueN)>1L)[1L]]
print(table(four_arms[1L+labels[example,]]))
print(base[landmark==example & split== -1L])

# 29mr04.2  Apply the fixed weights to independent assays ----
# Split −1 is the pooled fit. The other eight rows per site
# are stability checks on the choice of me1 libraries. In the
# direct extension we also match H2AK119ub and H3K27ac counts.
for (population in populations) {
  prefix <- paste0("methyl_disjoint_",population,"_")
  incoming <- file.path(group_root,prefix)
  failed <- fread(paste0(incoming,"unsupported.tsv"))
  if (nrow(failed)==288L) {
    cat(population,"unsupported at every assignment\n")
    next
  }
  d <- four_panel(population)$d
  choices <- fread(paste0(incoming,"assignments.tsv.gz"),dec=".",colClasses=list(character=columns))
  weights <- fread(paste0(incoming,"weights.tsv.gz"),dec=".")
  profiles <- available_profiles(d,population)
  draws <- chromosome_draws(d$chrom)
  pooled <- weights[split== -1L]
  w <- arm_weights(pooled,d$landmark)
  stamp <- data.table(split= -1L,assignments=pooled$used[1L])
  fit <- four_outcomes(d,w,profiles,draws,stamp)
  print(fit$effects[mode!="unique" & scale=="meanlog" & contrast %in% primary_comparisons[3:4],
                    .(contrast,outcome,estimate,low,high,chr_low,chr_high)])

  # 29mr04.3  Confirm the reduction independently for each split ----
  # Difference the genotypes within each arm first. For the
  # held mean-log RNA contrast the result must also agree with
  # averaging the fold-specific log responses from 29l2.
  rotations <- list()
  for (s in sort(unique(weights$split))) {
    current <- weights[split==s]
    w <- arm_weights(current,d$landmark)
    by_arm <- if (s<0L) choices else choices[split==s]
    n <- unique(current$used)
    stopifnot(length(n)==1L,n*4L==nrow(by_arm))
    for (p in profiles) {
      if (p$mode=="unique") next
      y <- crossprod(w,p$values)
      if (p$scale=="ratio") {
        stopifnot(min(y)>0)
        y <- log2(y)
      }
      estimates <- as.vector(four_comparisons%*%mean_shift(y))
      labels <- rownames(four_comparisons)
      if (p$outcome %in% names(held_fields) && p$scale=="meanlog") {
        expected <- tapply(by_arm[[held_fields[[p$outcome]]]],by_arm$group,mean)
        stopifnot(max(abs(estimates[1:4]-expected[four_arms]))<1e-8)
      }
      if (s== -1L) {
        known <- fit$effects[outcome==p$outcome & mode==p$mode & scale==p$scale]
        stopifnot(max(abs(known$estimate[match(labels,known$contrast)]-estimates))<1e-8)
      }
      rotations[[length(rotations)+1L]] <- data.table(split=s,n_folds=n,outcome=p$outcome,
                     scale=p$scale,contrast=labels,estimate=estimates)
    }
  }
  dest <- file.path(out,prefix)
  write_precise(fit$effects,paste0(dest,"effects.tsv"))
  write_precise(fit$samples,paste0(dest,"samples.tsv.gz"))
  write_precise(rbindlist(rotations),paste0(dest,"rotation.tsv.gz"))
  cat(population,nrow(fit$effects),"estimates in",out,"\n")
}
