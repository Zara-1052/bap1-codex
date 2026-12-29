# 23_active_domains/section_23c_converse.R
# If H2AK119ub change is held similar instead, do sites losing acetylation
# still gain more H3K27me3 than sites with stable acetylation?
# Unit: control-defined active segments, weighted by territory.
# Inputs: the four pairs' measured profiles from 23a.
# Outputs: tables/converse_balance.tsv and decomposition.tsv, jackknife
# results, weights and corresponding historical controls.
# Working directory: research/R
# Rscript 23_active_domains/section_23c_converse.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("23_active_domains/segment_profiles.R")
source("23_active_domains/segment_balance.R")
out <- peak_result_dir("23_active_domains","tables")
pairs <- 1:4
adjust <- c("ub_change","ub_ctrl","ac_ctrl","log2_width","me3_ctrl_adult_other","me3_ctrl_p12",
            "k4_ctrl","frac_k4","frac_atac","frac_ac")
nonlinear <- c("ub_change","ub_ctrl","ac_ctrl","log2_width","me3_ctrl_adult_other","me3_ctrl_p12")

# 23c.1  Reverse the focus of the match ----
# A negative ac shift of at least 0.5 log2 units identifies the loss
# group. The stable group includes ±0.2. Balance both the level and
# the measured change of ub while leaving ac change out of the design.
profiles <- read_pair(1L)
loss <- which(profiles$ac_change <= -.5)
stable <- which(abs(profiles$ac_change)<=.2)
features <- moment_matrix(profiles,adjust,nonlinear)
target <- weighted_moments(features[loss,],profiles$n_bins[loss])
example <- balance_territory(features[stable,],profiles$n_bins[stable],target)
cat("Held-out ub differences before and after balancing\n")
print(c(loss=weighted.mean(profiles$ub_change[loss],profiles$n_bins[loss]),
        stable=weighted.mean(profiles$ub_change[stable],profiles$n_bins[stable]),
        adjusted=weighted.mean(profiles$ub_change[stable],example$mass)))

# 23c.2  Separate the explanatory contributions of individual covariate sets ----
# Width and activity travel together. Use one family at a time and then
# leave each family out of the complete model. Contrast the original
# moment set with a first-moment-only fit.
families <- list(acetylation=c("ac_ctrl","ac_change"),ac_level_only="ac_ctrl",ac_change_only="ac_change",
                 ub_level="ub_ctrl",me3_baseline=c("me3_ctrl_adult_other","me3_ctrl_p12"),
                 size="log2_width",composition=c("frac_k4","frac_atac","frac_ac","k4_ctrl"))
principal <- c("acetylation","ub_level","me3_baseline","size","composition")
definition <- function(names,quadratic=TRUE) {
  list(terms=unlist(families[names],use.names=FALSE),
       square=if(quadratic) unlist(families[setdiff(names,"composition")],use.names=FALSE) else character())
}
models <- list(unadjusted=definition(character()))
for (key in names(families)) models[[paste0("only:",key)]] <- definition(key)
for (key in principal) models[[paste0("all_but:",key)]] <- definition(setdiff(principal,key))
models$all_first_moments <- definition(principal,FALSE)
models$all_with_squares <- definition(principal)

for (historical in c(FALSE,TRUE)) {
  destination <- if (historical) file.path(out,"historical") else out
  weights_dir <- file.path(destination,"converse_weights")
  dir.create(weights_dir,showWarnings=FALSE)
  partitions <- omissions <- blocks <- list()
  for (p in pairs) {
    d <- read_pair(p,historical)
    q <- d$n_bins
    design <- moment_matrix(d,adjust,nonlinear)
    groups <- list(all_active=rep(TRUE,nrow(d)),up=d$ovl==1L,invariant=d$ovl==3L,none=d$ovl==0L)
    for (label in names(groups)) {
      cat(format(Sys.time()),p,"historical",historical,label,"\n")
      focal <- which(groups[[label]] & d$ac_change <= -.5)
      comparison <- which(groups[[label]] & abs(d$ac_change)<=.2)
      qt <- q[focal]
      qc <- q[comparison]
      target <- weighted_moments(design[focal,,drop=FALSE],qt)
      result <- balance_territory(design[comparison,,drop=FALSE],qc,target)
      w <- result$mass
      shifted <- pair_response(d,focal)
      base <- pair_response(d,comparison)
      matched <- pair_response(d,comparison,w/qc)
      jackknife <- leave_chromosome(d,focal,comparison,design)
      id <- paste(p,label,sep="_")
      partitions[[id]] <- data.table(pair=p,group=label,n_treated=length(focal),bp_treated=sum(qt)*50,
                         n_comp=length(comparison),excess_raw=shifted-base,excess_adj=shifted-matched,
                         ess_comp=effective_n(w),max_std_gap=result$max_std_gap,
                         ub_change_treated=weighted.mean(d$ub_change[focal],qt),
                         ub_change_comp_raw=weighted.mean(d$ub_change[comparison],qc),
                         ub_change_comp_adj=sum(w*d$ub_change[comparison]),
                         ac_change_treated=weighted.mean(d$ac_change[focal],qt),
                         ac_change_comp_adj=sum(w*d$ac_change[comparison]),
                         se_adj_jk=jackknife$se[2L])
      omissions[[id]] <- cbind(pair=p,group=label,jackknife$omissions)
      saveRDS(list(focal=d$seg[focal],comparison=d$seg[comparison],mass=w),
              file.path(weights_dir,paste0(id,".rds")))
    }

    # Return to ub-gained versus uncalled or invariant segments. Omit
    # one covariate family at a time from this original comparison.
    for (category in c("none","invariant")) {
      treated <- which(d$ovl==1L)
      others <- which(d$ovl==ifelse(category=="none",0L,3L))
      qt <- q[treated]
      qc <- q[others]
      gain <- pair_response(d,treated)
      for (key in names(models)) {
        spec <- models[[key]]
        if (!length(spec$terms)) {
          w <- qc/sum(qc)
          residual <- 0
        } else {
          design <- moment_matrix(d,spec$terms,spec$square)
          target <- weighted_moments(design[treated,,drop=FALSE],qt)
          estimated <- balance_territory(design[others,,drop=FALSE],qc,target)
          w <- estimated$mass
          residual <- estimated$max_std_gap
        }
        ratio <- pair_response(d,others,w/qc)
        blocks[[paste(p,category,key)]] <- data.table(pair=p,comparator=category,spec=key,
              excess=gain-ratio,E_comp=ratio,ess_comp=effective_n(w),max_std_gap=residual,
              ub_change_treated=weighted.mean(d$ub_change[treated],qt),ub_change_comp=sum(w*d$ub_change[others]),
              ac_change_treated=weighted.mean(d$ac_change[treated],qt),ac_change_comp=sum(w*d$ac_change[others]))
      }
    }
  }
  converse <- rbindlist(partitions)
  decomposition <- rbindlist(blocks)
  print(converse[,.(raw=mean(excess_raw),adjusted=mean(excess_adj),smallest=min(excess_adj),
                     largest=max(excess_adj)),by=group])
  print(decomposition[comparator=="none",.(mean=mean(excess),max_gap=max(max_std_gap)),by=spec])
  write_precise(converse,file.path(destination,"converse_balance.tsv"))
  write_precise(rbindlist(omissions),file.path(destination,"converse_omissions.tsv"))
  write_precise(decomposition,file.path(destination,"decomposition.tsv"))
}
cat("Saved converse and covariate comparisons in",out,"\n")
