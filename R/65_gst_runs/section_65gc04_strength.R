# 65_gst_runs/section_65gc04_strength.R
# Could a preference for strong peaks explain the April replication?
# Unit    A region in the age contrast, grouped by an independent P90 measure.
# Inputs  Original normalized counts, 65gc01 age keys, 65gc03 matched contrasts.
# Outputs 65_gst_runs/tables/ age_slopes.tsv, age_deciles.tsv, age_matching.tsv,
#         strength_adjustment.tsv, pair_noise.tsv and age_models/*/strength.rds.
# From research/R on EC2 in mariner_env run
# Rscript 65_gst_runs/section_65gc04_strength.R

suppressPackageStartupMessages(library(dplyr))
source("65_gst_runs/input_tables.R")
source("65_gst_runs/age_ratios.R")
pseudocounts <- c(1,.5,5)
models <- trend <- agreement <- adjustment <- noise <- list()

# 1. Screen on the ten discovery samples alone, the two unused P90
# samples alone, all fifteen samples, or no lower bound. The slope is
# April's W on the contrast D between September adults and P13.
for (g in c("ctrl","mut")) {
  data <- age_counts(g)
  x <- data$x
  lib <- data$groups
  folder <- file.path(run_tables,"age_models",g)
  prior <- read_gst("age_ratios.rds",folder)
  p90 <- rowMeans(x[,lib$p90])
  all_signal <- rowMeans(x)
  screens <- list("mean all15 >=10 (auditor)"=all_signal>=10,
    "mean D-libs >=10"=rowMeans(x[,c(lib$sep,lib$p13)])>=10,
    "mean P90 >=10"=p90>=10,"all regions"=all_signal>=0)
  ratios <- list()
  for (pc in pseudocounts) {
    d <- log_ratio(x,lib$sep,lib$p13,pc)
    w <- log_ratio(x,lib$apr,lib$p12,pc)
    ratios[[as.character(pc)]] <- data.frame(d,w)
    for (name in names(screens)) {
      i <- screens[[name]]
      p1 <- i & d>1
      p2 <- i & d>2
      models[[paste(g,name,pc)]] <- data.frame(genotype=g,filter=name,pseudocount=pc,n=sum(i),
        slope=slope(d[i],w[i]),r=cor(d[i],w[i]),n_D_gt1=sum(p1),W_pos_at_D_gt1=sum(w[p1]>0),
        n_D_gt2=sum(p2),W_pos_at_D_gt2=sum(w[p2]>0),W_pos_baseline=mean(w[i]>0))
    }
  }

  # 2. Ask whether the D–W slope persists after removing mean D and
  # W in each strength decile. P90 contributes to neither contrast.
  # The alternative all-library measure shares their sampling noise.
  use <- screens[[1]]
  D <- ratios[["1"]]$d[use]
  W <- ratios[["1"]]$w[use]
  # The CSV row names are attached to rowMeans() but removed when
  # combined into a data frame. Check each value in source row order.
  print(all.equal(D,prior$null$D_obs,tolerance=0))
  print(all.equal(W,prior$null$W_obs,tolerance=0))
  stopifnot(identical(use,prior$keep),identical(unname(D),unname(prior$null$D_obs)),
            identical(unname(W),unname(prior$null$W_obs)))
  S <- log2(p90[use]+1)
  strata <- strength_deciles(S)
  strata_all <- strength_deciles(log2(all_signal[use]+1))
  memberships <- data.frame(row=which(use),D,W,S,strata,strata_all)
  stopifnot(length(unique(strata))==10L,length(unique(strata_all))==10L)
  trend[[g]] <- memberships %>% group_by(P90_strength_decile=strata) %>%
    summarise(genotype=g,n=n(),mean_S=mean(S),mean_D=mean(D),mean_W=mean(W),
    slope=slope(D,W),r=cor(D,W),n_D_gt1=sum(D>1),W_pos_at_D_gt1=mean(W[D>1]>0),
    W_pos_decile_baseline=mean(W>0),.groups="drop")
  print(trend[[g]],width=Inf)
  partial <- within_strength(D,W,strata)
  partial_all <- within_strength(D,W,strata_all)
  adjustment[[g]] <- data.frame(genotype=g,proxy=c("P90","all 15"),
                                r=c(partial["r"],partial_all["r"]),
                                slope=c(partial["slope"],partial_all["slope"]))

  # 3. A positive W is common in strong regions, particularly in
  # mutants. Compare the observed agreement to the mix of deciles
  # in each selected group, including the small young-higher tails.
  for (s in c(1,-1)) for (k in 1:2) {
    selected <- s*D>k
    same <- s*W>0
    agreement[[paste(g,s,k)]] <- data.frame(genotype=g,sign=s,minimum_abs_D=k,n=sum(selected),
       replicated=sum(same[selected]),rate=mean(same[selected]),matched=matched_rate(selected,same,strata),
       overall=mean(same))
  }
  models[[g]] <- data.frame(genotype=g,filter="mean all15>=10, partial P90-strength deciles",
    pseudocount=1,n=length(D),slope=partial["slope"],r=partial["r"],n_D_gt1=sum(D>1),
    W_pos_at_D_gt1=sum(W[D>1]>0),n_D_gt2=NA_integer_,W_pos_at_D_gt2=NA_integer_,
    W_pos_baseline=matched_rate(D>1,W>0,strata),row.names=NULL)

  # 4. Check pairs from each date on the same mean-count screen.
  # The P90 mutant pair includes the S48 file without the proper-pair
  # restriction. A large discrepancy need not imply a date effect.
  pairs <- with(lib,list(p90=p90,sep_12=sep[1:2],sep_34=sep[3:4],p13=p13[1:2],p12=p12))
  for (name in names(pairs)) {
    pair <- pairs[[name]]
    y <- log_ratio(x[use,],pair[1],pair[2])
    noise[[paste(g,name)]] <- data.frame(genotype=g,comparison=name,positive=pair[1],negative=pair[2],
              n=sum(use),median=median(y),sd=sd(y),r_with_D=cor(D,y))
  }
  C <- log_ratio(x[use,],lib$sep,lib$p90)
  noise[[g]] <- data.frame(genotype=g,comparison="C",positive=paste(lib$sep,collapse="+"),
       negative=paste(lib$p90,collapse="+"),n=sum(use),median=median(C),sd=sd(C),r_with_D=cor(C,D))
  saveRDS(list(screens=screens,ratios=ratios,membership=memberships),file.path(folder,"strength.rds"))
}
print(bind_rows(agreement))
print(bind_rows(adjustment))
print(bind_rows(noise))
write_precise(bind_rows(models),file.path(run_tables,"age_slopes.tsv"))
write_precise(bind_rows(trend),file.path(run_tables,"age_deciles.tsv"))
write_precise(bind_rows(agreement),file.path(run_tables,"age_matching.tsv"))
write_precise(bind_rows(adjustment),file.path(run_tables,"strength_adjustment.tsv"))
write_precise(bind_rows(noise),file.path(run_tables,"pair_noise.tsv"))
cat("Saved screening, sign, and strength comparisons in",run_tables,"\n")
