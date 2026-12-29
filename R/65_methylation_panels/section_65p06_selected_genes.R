# 65_methylation_panels/section_65p06_selected_genes.R
# Does the direction of change persist outside significant gene bodies?
# Unit    One minimum-q representative per symbol for each DNA mark.
# Inputs  65p04 adult DMR calls and their genomic locations.
# Outputs 65_methylation_panels/tables/ gene_directions.tsv, effect_bins.tsv
#         and gene_bootstrap.rds with resampled signs and magnitudes.
# From research/R run   Rscript 65_methylation_panels/section_65p06_selected_genes.R

suppressPackageStartupMessages(library(dplyr))
source("65_methylation_panels/panel_inputs.R")
source("65_methylation_panels/autosome_resampling.R")
calls <- read_panel_file("dmr_states.rds")
edges <- c(0,.5,1,2,3,5,10,100)
draws <- chromosome_samples(mouse_autosomes)
cat("First resample\n")
print(draws$labels[draws$index[1,]])

# 1. The original direction bar used only significant genes. The
# subtitle on the histogram used the mean in this same subset.
mc <- calls$gene_mc
dmc <- 100*mc$mod_difference
print(table(significant=mc$significant,sign=sign(dmc)))
cat("5mC mean change in percentage points among all and selected genes",
    mean(dmc),mean(dmc[mc$significant]),"\n")

# 2. Separate testing, selection and direction. Include exact zeros in
# the denominator of positive shares and retain the negative tail.
describe_direction <- function(d,mark) {
  x <- 100*d$mod_difference
  selected <- d$significant
  called <- x[selected]
  other <- x[!selected]
  interval <- quantile(x,c(.25,.75),names=FALSE)
  auto <- d$chr %in% mouse_autosomes
  by_gene <- cbind(effect=x[auto],positive=100*(x[auto]>0))
  boot <- resampled_means(by_gene,d$chr[auto],draws)
  limits <- apply(boot,2,percentiles)
  summary <- data.frame(mark=mark_name[[mark]],n_tested=length(x),n_sig=sum(selected),
    "sig_pct_increased (03b)"=100*mean(called>0),sig_n_increased=sum(called>0),sig_n_decreased=sum(called<0),
    "sig_mean_pp (07 subtitle)"=mean(called),sig_median_pp=median(called),all_pct_positive=100*mean(x>0),
    all_n_positive=sum(x>0),all_n_negative=sum(x<0),all_n_zero=sum(x==0),
    all_mean_pp=mean(x),all_median_pp=median(x),all_q25_pp=interval[1],all_q75_pp=interval[2],
    nonsig_mean_pp=mean(other),nonsig_pct_positive=100*mean(other>0),sig_min_abs_pp=min(abs(called)),
    sig_pct_abs_lt_1pp=100*mean(abs(called)<1),all_pct_abs_lt_1pp=100*mean(abs(x)<1),
    "all_n_ge_+2pp"=sum(x>=2),"all_n_le_-2pp"=sum(x<=-2),
    "all_n_ge_+5pp"=sum(x>=5),"all_n_le_-5pp"=sum(x<=-5),
    "sig_hyper_mean_pp (07 subtitle)"=if(mark=="mc") mean(called[called>0]) else NA_real_,
    auto_mean_pp=mean(x[auto]),auto_mean_lo=limits[1,"effect"],auto_mean_hi=limits[2,"effect"],
    auto_pct_pos=100*mean(x[auto]>0),auto_pct_pos_lo=limits[1,"positive"],auto_pct_pos_hi=limits[2,"positive"],
    "sig_hypo_mean_pp (07 subtitle)"=if(mark=="hmc") mean(called[called<0]) else NA_real_,check.names=FALSE)

  # 3. The bins include the left edge and exclude the right edge.
  # A small but precisely estimated difference can still be called.
  bin <- cut(abs(x),breaks=edges,labels=FALSE,right=FALSE)
  stopifnot(!anyNA(bin))
  magnitudes <- bind_rows(lapply(seq_len(length(edges)-1L),function(i) {
    here <- bin==i
    data.frame(mark=mark_name[[mark]],abs_diff_bin_pp=sprintf("[%.1f, %.1f)",edges[i],edges[i+1L]),
      n_tested=sum(here),n_sig=sum(here & selected),pct_sig=100*mean(selected[here]),
      median_num_CpG=median(d$num_contexts[here]))
  }))
  list(summary=summary,magnitudes=magnitudes,bin=bin,boot=boot)
}
m <- describe_direction(mc,"mc")
h <- describe_direction(calls$gene_hmc,"hmc")
directions <- bind_rows(m$summary,h$summary)
magnitudes <- bind_rows(m$magnitudes,h$magnitudes)
print(directions)
print(magnitudes)
write_precise(directions,file.path(panel_dir,"gene_directions.tsv"))
write_precise(magnitudes,file.path(panel_dir,"effect_bins.tsv"))
saveRDS(list(draws=draws,mc=m,hmc=h),file.path(panel_dir,"gene_bootstrap.rds"))
cat("Saved all gene, selected gene and chromosome resampling summaries in",panel_dir,"\n")
