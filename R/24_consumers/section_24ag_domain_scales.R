# 24_consumers/section_24ag_domain_scales.R
# Does the apparent relation between domain shifts and chromatin depend on scale?
# Unit is one lab TAD interior or its two pooled boundary anchors.
# Inputs are Figure 1's July TAD export and factors derived in 24ac.
# Outputs include tables/q2_hic_tad.tsv, two sensitivity grids and domain_effects.rds.
# Working directory is research/R
# Rscript 24_consumers/section_24ag_domain_scales.R

library(data.table)
setDTthreads(1L)
source("24_consumers/interval_signals.R")
paper <- "/data2/rs_256/hic/cool/paper"
out <- "24_consumers/tables"
path <- file.path(paper,"Figure1_domain_remodeling/results/f1_tad_pc1.csv")
parser <- reticulate::import("pandas",convert=FALSE)
domains <- as.data.table(reticulate::py_to_r(parser$read_csv(path)))
offsets <- fread(file.path(out,"offsets_by_mark.tsv"))
independent <- fread(file.path(out,"v1_factors.tsv"))
files <- c(K119ub="H2AK119ub",K27ac="H3K27ac",K27me3="H3K27me3")
stopifnot(!anyDuplicated(domains$TAD_name))
print(domains[1:3,.(TAD_name,delta_PC1,dIR,K119ub_span_ctrl,K119ub_span_mut,K119ub_span_delta)])

# 24ag.1  Remove a multiplicative factor before taking the difference ----
# On this linear scale the shift is largest in strongly marked domains.
# A PC1 or insulation observation must be finite to enter a correlation.
# Both p values use the large-sample t transformation of the correlation.
association <- function(x,y) {
  keep <- is.finite(x) & is.finite(y)
  n <- sum(keep)
  r <- cor(x[keep],y[keep])
  rho <- cor(x[keep],y[keep],method="spearman")
  p <- function(a) 2*pt(-abs(a)*sqrt((n-2)/((1+a)*(1-a))),df=n-2)
  data.table(n=n,pearson_r=r,pearson_p=p(r),spearman_rho=rho,spearman_p=p(rho))
}
results <- changes <- list()
for (mark in names(files)) {
  track <- paste0("ref_bigwigs/",files[[mark]],"Mut.bw")
  o <- offsets[mark==track,offset_log2]
  stopifnot(length(o)==1L)
  for (scope in c("span","anchor")) {
    prefix <- paste(mark,scope,sep="_")
    ctrl <- domains[[paste0(prefix,"_ctrl")]]
    mut <- domains[[paste0(prefix,"_mut")]]
    stored <- domains[[paste0(prefix,"_delta")]]
    stopifnot(all(abs((mut-ctrl)-stored)<=.001*max(abs(ctrl))+1e-5*abs(stored)))
    for (scale in c("lab","depth")) {
      adjusted <- if (scale=="lab") mut else mut/2^o
      delta <- adjusted-ctrl
      ratio <- log2((adjusted+1)/(ctrl+1))
      changes[[paste(prefix,scale,sep="_")]] <- delta
      for (field in c("delta_PC1","dIR")) {
        result <- association(domains[[field]],delta)
        results[[paste(prefix,scale,field)]] <- cbind(data.table(mark=mark,scope=scope,
             scale=scale,offset=o,comparison=paste0(field," vs d",mark)),result,
             data.table(n_delta_pos=sum(delta>0,na.rm=TRUE),n_delta_neg=sum(delta<0,na.rm=TRUE),
                        median_log2_ratio=median(ratio,na.rm=TRUE)))
      }
    }
  }
}
comparison <- rbindlist(results)
print(comparison[mark=="K119ub"])
write_precise(comparison,file.path(out,"q2_hic_tad.tsv"))
saveRDS(cbind(domains[,.(TAD_name,delta_PC1,dIR)],as.data.table(changes)),
        file.path(out,"domain_effects.rds"))

# 24ag.2  Ask when the majority direction changes ----
# The single reference pair uses different dates. The six-versus-six
# comparison supplies a second plausible factor. Neither can give an
# absolute amount without an independent calibration.
own <- native_factor(independent,"ref_bigwigs/H2AK119ub","merged_pair")
six <- native_factor(independent,"ub","mean_of_date_pairs")
grid <- list(initial=c(0,-.05,-.152,-.25,-.276,-.35),
             independent=sort(unique(c(0,own,six,(0:16)*(-.025))),decreasing=TRUE))
sensitivity <- list()
for (kind in names(grid)) {
  rows <- list()
  for (o in grid[[kind]]) {
    for (scope in c("span","anchor")) {
      ctrl <- domains[[paste0("K119ub_",scope,"_ctrl")]]
      mut <- domains[[paste0("K119ub_",scope,"_mut")]]/2^o
      d <- mut-ctrl
      ok <- is.finite(d) & is.finite(domains$delta_PC1)
      estimates <- association(domains$delta_PC1,d)
      n_gain <- if (kind=="independent") sum(d[ok]>0) else sum(d>0,na.rm=TRUE)
      rows[[paste(o,scope)]] <- data.table(offset_removed=o,scope=scope,pearson=estimates$pearson_r,
                   spearman=estimates$spearman_rho,n_gain=n_gain,n=estimates$n,frac_gain=n_gain/estimates$n)
    }
  }
  sensitivity[[kind]] <- rbindlist(rows)
}
write_precise(sensitivity$initial[,!"frac_gain"],file.path(out,"q2_sensitivity.tsv"))
fine <- sensitivity$independent
setnames(fine,"offset_removed","factor_removed")
print(fine[scope=="span"])
write_precise(fine,file.path(out,"v3_q2_hic.tsv"))
cat("Saved domain correlations and gain counts in",out,"\n")

