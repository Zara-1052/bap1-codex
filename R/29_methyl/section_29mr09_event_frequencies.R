# 29_methyl/section_29mr09_event_frequencies.R
# Do the differences in average signal correspond to large numbers of individual sites or genes?
# Unit    a site or one selected gene, with explicit positive support and site-level event indicators
# Inputs  29l2 first disjoint assignment, 29m1 pooled weights, 29r18 site decisions and 29gt02 RNA effects
# Outputs 29_methyl/tables/ methyl_occurrence illustrations, raw counts, weighted probabilities, rate differences and ratios
# From research/R in mariner_env run
# Rscript 29_methyl/section_29mr09_event_frequencies.R

library(data.table)
setDTthreads(1L)
source("29_methyl/outcomes.R")
out <- methyl_root
plan <- four_plan()[1L]
calls <- fread("29_raw/tables/precision/raw_adult_site_map30.tsv.gz",dec=".")
whole <- readRDS("29_polycomb/tables/rebalance/d.rds")
genes <- fread("29_gene_timing/tables/timing_genes.tsv.gz",dec=".")
flags <- c("gain","loss","large_gain","large_loss","above","below","uncertain","untested","new_site")
pairs <- rbind(c(1,4),c(2,3),c(1,2),c(3,4),c(1,3),c(2,4))
print(plan)

# 29mr09.1  Show counts in a single, mutually exclusive assignment ----
# The illustration uses the first allowed M and K assignments.
# Its event counts have no weighting. The later pooled analysis
# uses overlapping positive supports and different denominators.
frequencies <- comparisons <- list()
for (population in c("main","genes")) {
  panel <- four_panel(population)
  key <- fread(file.path(fixed_root,paste0("methyl_keys_",population,".tsv")),dec=".")
  initial <- group_features(panel$d,panel$m,panel$k,plan)
  x <- initial$data
  registered <- fread(file.path(group_root,paste0("methyl_disjoint_",population,"_assignments.tsv.gz")),
                      dec=".")[split==0L & fold==0L][match(four_arms,group)]
  stopifnot(all(registered$n==tabulate(x$group+1L,4L)),identical(x$landmark,key$landmark),
     max(abs(registered$threshold_m-initial$keys$threshold_m))<1e-10,
     max(abs(registered$threshold_k-initial$keys$threshold_k))<1e-10)
  raw <- calls[match(x$landmark,landmark)]
  rel <- whole[match(x$landmark,landmark)]
  stopifnot(identical(raw$chrom,x$chrom),all(raw$center==x$center),all(raw$primary),
          identical(raw$new_site,rel$relative_new),!anyNA(raw[,..flags]))
  event <- raw[,..flags]
  event[,positive:=!is.na(raw$logFC) & raw$logFC>0]
  event[,negative:=!is.na(raw$logFC) & raw$logFC<0]
  event[,no_call:=!(gain | loss | untested)]
  stopifnot(all(event[,above+below+uncertain+untested==1L]),all(event[,gain+loss+no_call+untested==1L]))

  # 29mr09.2  Distinguish a directional RNA change from a supported call ----
  # The adjusted gene test includes every sample. An unavailable
  # adjusted P value cannot qualify for a call.
  if (population=="genes") {
    g <- genes[match(x$landmark,landmark)]
    stopifnot(identical(g$id10,key$id10),all(is.finite(g$log2_adult_genotype)))
    effect <- g$log2_adult_genotype
    called <- !is.na(g$padj_adult_genotype) & g$padj_adult_genotype<.05
    event[,RNA_gain:=effect>0 & called]
    event[,RNA_loss:=effect<0 & called]
    event[,RNA_no_call:=!(RNA_gain | RNA_loss)]
    event[,c("RNA_down_half","RNA_up_half","RNA_negative","RNA_positive"):=
                         list(effect< -.5,effect>.5,effect<0,effect>0)]
  }
  d <- cbind(x[,.(landmark,chrom,center,arm=four_arms[group+1L])],event,
      x[,.(me1_chosen=selected_m,me1_check=checked_m,k36_chosen=selected_k,k36_check=checked_k)],
      H3K27me3=raw$logFC)
  if (population=="genes") d[,c("gene","RNA_change"):=list(g$name,effect)]
  write_precise(d,file.path(out,paste0("methyl_occurrence_",population,"_illustration.tsv")))
  print(d[,.(n=.N,gains=sum(gain),losses=sum(loss),untested=sum(untested),new=sum(new_site)),by=arm])

  # 29mr09.3  Use chromosome resampling for event probabilities ----
  # Each arm retains its own denominator in each draw. A
  # resampled denominator of zero events leaves the rate-ratio
  # interval undefined, even if the point ratio is defined.
  y <- 1*as.matrix(event)
  draws <- chromosome_draws(d$chrom)
  sets <- list(illustration=1*outer(x$group,0:3,"=="),combined=arm_weights(key,d$landmark))
  for (choice in names(sets)) {
    w <- sweep(sets[[choice]],2L,colSums(sets[[choice]]),"/")
    levels <- arm_levels(y,w,d$chrom,draws,"frequency")
    for (j in 1:4) {
      use <- w[,j]>0
      n <- colSums(y[use,])
      ci <- apply(levels$boot[[j]],2L,probability_limits)
      if (choice=="illustration") stopifnot(max(abs(levels$level[j,]-n/sum(use)))<1e-10)
      frequencies[[length(frequencies)+1L]] <- data.table(population,choice,arm=four_arms[j],
         outcome=names(event),n_positions=sum(use),n_events=n,ess=1/sum(w[,j]^2),
         weight=levels$level[j,],ci_low=ci[1L,],ci_high=ci[2L,])
    }
    for (i in seq_len(nrow(pairs))) {
      a <- pairs[i,1L]
      b <- pairs[i,2L]
      first <- levels$level[a,]
      other <- levels$level[b,]
      ci <- apply(levels$boot[[a]]-levels$boot[[b]],2L,probability_limits)
      bad <- colSums(levels$boot[[b]]==0)
      ratio <- ifelse(other>0,first/other,NA_real_)
      interval <- matrix(NA_real_,2L,ncol(y))
      for (j in which(bad==0 & first>0 & other>0))
        interval[,j] <- probability_limits(levels$boot[[a]][,j]/levels$boot[[b]][,j])
      comparisons[[length(comparisons)+1L]] <- data.table(population,choice,first=four_arms[a],
         other=four_arms[b],outcome=names(event),rate_first=first,rate_other=other,
         difference=first-other,low=ci[1L,],high=ci[2L,],ratio,ratio_low=interval[1L,],
         ratio_high=interval[2L,],zero_denominators=bad)
    }
  }
}
write_precise(rbindlist(frequencies),file.path(out,"methyl_occurrence_frequencies.tsv"))
write_precise(rbindlist(comparisons),file.path(out,"methyl_occurrence_comparisons.tsv"))
cat("Saved",nrow(rbindlist(comparisons)),"pairwise frequency comparisons in",out,"\n")
