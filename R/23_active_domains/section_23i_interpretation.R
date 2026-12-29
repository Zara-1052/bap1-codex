# 23_active_domains/section_23i_interpretation.R
# Which active-chromatin conclusions survive a change in the analysis
# unit, adjustment strategy and P12 input release?
# Unit: one fitted effect per numbered pair and analysis.
# Inputs: the 23a–h estimates from both P12 releases.
# Outputs: tables/summary.tsv, tables/historical/summary.tsv, independent
# contrasts, correction tables and figures/matching.pdf.
# Working directory: research/R
# Rscript 23_active_domains/section_23i_interpretation.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
library(ggplot2)
setDTthreads(1L)
source("shared/precision.R")
out <- peak_result_dir("23_active_domains","tables")
fig <- peak_result_dir("23_active_domains","figures")
dir.create(fig,showWarnings=FALSE)
pair_columns <- paste0("pair",1:4)

# 23i.1  Recreate the review's summary layout ----
# The matching table lists the raw contrast twice, once within each
# matching procedure. Keep those duplicate records distinguishable.
summarize_pairs <- function(label,vector,pair,note="") {
  stopifnot(length(vector)==4L,setequal(pair,1:4),!anyDuplicated(pair))
  values <- vector[order(pair)]
  cbind(data.table(spec=label),as.data.table(as.list(setNames(values,pair_columns))),
        note=note,mean=mean(values),n_positive=sum(values>0))
}
read_estimate <- function(directory,file,printed) {
  data <- fread(file.path(directory,paste0(file,".tsv")))
  if (printed) {
    for (name in names(data)[vapply(data,is.double,logical(1))]) {
      if (!inherits(data[[name]],"Date")) set(data,j=name,value=signif(data[[name]],5L))
    }
  }
  data
}
for (variant in c("all","previous","printed")) {
  before <- variant!="all"
  printed <- variant=="printed"
  location <- if(before) file.path(out,"historical") else out
  x <- read_estimate(location,"matched_excess",printed)
  beta <- read_estimate(location,"glm_coefficients",printed)
  blocks <- read_estimate(location,"decomposition",printed)
  mirror <- read_estimate(out,"mirror_ac_change",printed)
  classes <- read_estimate(location,"ubup_by_class",printed)
  estimates <- list()
  for (label in sort(unique(x$contrast))) {
    for (algorithm in c("cem3","ebal")) {
      rows <- x[contrast==label & method==algorithm]
      tag <- paste(label,algorithm)
      estimates[[paste(tag,"raw")]] <- summarize_pairs(paste(label,"raw"),rows$excess_raw,rows$pair)
      text <- sprintf("Effective comparator count %.0f, territory kept %.2f, jackknife SE %.3f–%.3f",
                      mean(rows$ess_comp),mean(rows$treated_territory_kept),min(rows$se_adj_jk),max(rows$se_adj_jk))
      estimates[[tag]] <- summarize_pairs(tag,rows$excess_adj,rows$pair,text)
    }
  }
  terms <- unique(beta[term %in% c("ov_up","ub_change","ac_change"),.(model,term)])
  for (i in seq_len(nrow(terms))) {
    z <- beta[model==terms$model[i] & term==terms$term[i]]
    label <- paste("GLM",terms$model[i],terms$term[i])
    estimates[[paste(label,"unit")]] <- summarize_pairs(paste(label,"(log2 per unit)"),z$coef_log2_per_unit,z$pair)
    estimates[[paste(label,"sd")]] <- summarize_pairs(paste(label,"(log2 per SD)"),z$coef_log2_per_sd,z$pair)
  }
  specifications <- unique(blocks[,.(comparator,spec)])
  for (i in seq_len(nrow(specifications))) {
    z <- blocks[comparator==specifications$comparator[i] & spec==specifications$spec[i]]
    label <- paste0("ebal active:up-vs-",z$comparator[1]," ",z$spec[1])
    text <- sprintf("Comparator ub change %.2f, focal %.2f, effective comparator count %.0f",
                    mean(z$ub_change_comp),mean(z$ub_change_treated),mean(z$ess_comp))
    estimates[[label]] <- summarize_pairs(label,z$excess,z$pair,text)
  }
  stable <- "-0.2<ac<=0.2"
  scenarios <- list("stable ac: up minus invariant"=c("up",stable,"invariant",stable),
                    "stable ac: up minus none"=c("up",stable,"none",stable),
                    "invariant: ac loss minus stable ac"=c("invariant","ac<=-0.5","invariant",stable),
                    "none: ac loss minus stable ac"=c("none","ac<=-0.5","none",stable))
  for (label in names(scenarios)) {
    s <- scenarios[[label]]
    first <- mirror[overlay==s[1] & ac_bin==s[2]][order(pair)]
    second <- mirror[overlay==s[3] & ac_bin==s[4]][order(pair)]
    estimates[[label]] <- summarize_pairs(label,first$me3_effect-second$me3_effect,first$pair)
  }
  for (k in c("quiet_inter","quiet_genic","ub_other","flank","active")) {
    first <- classes[cls==k & overlay=="up"][order(pair)]
    second <- classes[cls==k & overlay=="none"][order(pair)]
    estimates[[k]] <- summarize_pairs(paste0(k,": up minus none"),first$me3_effect-second$me3_effect,first$pair)
  }
  combined <- rbindlist(estimates)
  combined[, occurrence:=seq_len(.N),by=spec]
  filename <- if (printed) "summary_from_printed.tsv" else "summary.tsv"
  write_precise(combined,file.path(location,filename))
}

# 23i.2  Compare an identical specification across the two releases ----
# Isolate a change in the P12 baseline by holding the adult unit and all
# other terms fixed. The independent stratification and linear model are
# explicitly distinguished from entropy balancing.
old <- fread(file.path(out,"historical/summary.tsv"))
new <- fread(file.path(out,"summary.tsv"))
effect_change <- merge(old,new,by=c("spec","occurrence"),suffixes=c("_before","_after"))
effect_change[, shift:=mean_after-mean_before]
effect_change[, sign_count_changed:=n_positive_after!=n_positive_before]
print(head(effect_change[order(-abs(shift)),.(spec,mean_before,mean_after,shift,sign_count_changed)],8))
write_precise(effect_change,file.path(out,"summary_corrections.tsv"))

# 23i.3  Show every numbered pair across the major comparisons ----
points <- list()
for (version in c("Full pairs","Historical")) {
  prior <- version=="Historical"
  folder <- if (prior) file.path(out,"historical") else out
  units <- if (prior) file.path(out,"runs/historical") else file.path(out,"runs")
  shifts <- fread(file.path(folder,"matched_excess.tsv"))[contrast=="active:up-vs-none"]
  contrasts <- fread(file.path(folder,"converse_balance.tsv"))[group=="all_active"]
  independent <- fread(file.path(units,"v_strat.tsv"))[comparator=="none" & spec=="full5x3x3x3x3"]
  reverse <- fread(file.path(units,"v_converse.tsv"))[group=="all_active" & spec=="ub_chg5_ublvl3_aclvl3_width3_me3p12_3"]
  rows <- rbind(shifts[method=="ebal",.(pair,estimate=excess_raw,method="Unadjusted")],
                shifts[method=="ebal",.(pair,estimate=excess_adj,method="Entropy balancing")],
                shifts[method=="cem3",.(pair,estimate=excess_adj,method="Matched thirds")],
                independent[,.(pair,estimate=excess,method="Stratified runs")])
  rows[, question:="H2AK119ub gain versus no call"]
  other <- rbind(contrasts[,.(pair,estimate=excess_raw,method="Unadjusted")],
                 contrasts[,.(pair,estimate=excess_adj,method="Entropy balancing")],
                 reverse[,.(pair,estimate=excess,method="Stratified runs")])
  other[,question:="H3K27ac loss versus stable"]
  points[[version]] <- cbind(version=version,rbind(rows,other))
}
plot_table <- rbindlist(points)
write_precise(plot_table,file.path(out,"plot_comparisons.tsv"))
plot_table[, method:=factor(method,levels=c("Stratified runs","Matched thirds","Entropy balancing","Unadjusted"))]
print(plot_table[,.(mean=mean(estimate),min=min(estimate),max=max(estimate)),by=.(question,version,method)])
plot <- ggplot(plot_table,aes(estimate,method,colour=version)) +
  geom_vline(xintercept=0,linetype=3,colour="grey60") +
  geom_point(aes(shape=factor(pair),group=version),size=2.5,position=position_dodge(width=.52)) +
  facet_wrap(~question,ncol=1,scales="free_y") +
  scale_colour_manual(values=c("Full pairs"="#176e88",Historical="#ae6138"),name="P12 baseline") +
  labs(title="Active H3K27me3 share after matching other chromatin changes",
       subtitle="Each point is a numbered pair of adult preparations",
       x="Difference in log₂ mutant / control share",y=NULL,shape="Pair") +
  theme_minimal(base_size=11) +
  theme(legend.position="bottom",strip.text=element_text(face="bold"),panel.grid.minor=element_blank())
ggsave(file.path(fig,"matching.pdf"),plot,width=9.7,height=6.2,device=cairo_pdf)
cat("Saved summary, corrections and matching figure in",out,"and",fig,"\n")
