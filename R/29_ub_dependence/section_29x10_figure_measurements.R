# 29_ub_dependence/section_29x10_figure_measurements.R
# Do independent measurements recover the classification and the paired interaction in the displayed analysis?
# Unit    one held ub pair, K36 rotation, H3K27me3 pair or prespecified comparison
# Inputs  29x05 split checks, 29x09 measured effects and samples, 29x08 called-site estimates
# Outputs 29_ub_dependence/tables/ flat_figure axis inputs, measurements, intervals and sensitivity rows
# From research/R in mariner_env run
# Rscript 29_ub_dependence/section_29x10_figure_measurements.R

library(data.table)
setDTthreads(1L)
source("29_ub_dependence/site_definitions.R")
out <- exposure_root
read_plot <- function(suffix) fread(file.path(out,paste0("flat_split_counts_",suffix)),dec=".")
effects <- read_plot("effects.tsv")
direct <- effects[method=="split" & mode=="map30" & scale=="ratio"]
samples <- read_plot("samples.tsv.gz")[method=="split" & mode=="map30" & scale=="ratio"]
exposure <- read_plot("exposure.tsv")
held <- read_plot("held.tsv")
pooled <- fread(file.path(out,"flat_all_counts_effects.tsv"))
initial <- fread(file.path(out,"cross_direct.tsv"))
ticks <- c(0,1,2.6,3.6)

# 29x10.1  Recover the paired contrast from individual sample levels ----
# Verify the three age-specific t intervals from four paired
# differences each. The direct interval is fitted after
# subtracting the two signals within a library.
stopifnot(nrow(direct)==3L,all(direct$n_sites==18384L),
  max(abs(log2(samples$lowU_highK/samples$lowU_lowK)-samples$low))<1e-8,
  max(abs(log2(samples$highU_highK/samples$highU_lowK)-samples$high))<1e-8,
  max(abs(samples$difference-samples$high+samples$low))<1e-8)
contrasts <- c(low="lower_ub",high="higher_ub",difference="interaction")
pairs <- intervals <- list()
for (age in c("P12","adult")) {
  current <- samples[stage==age][order(condition,rep)]
  stopifnot(identical(current$condition,rep(c("ctrl","mut"),each=4L)),all(current$rep==rep(1:4,2L)))
  prefix <- if (age=="P12") "early" else "adult"
  for (name in names(contrasts)) {
    values <- current[[name]]
    label <- contrasts[[name]]
    delta <- values[5:8]-values[1:4]
    bound <- qt(.975,3)*sd(delta)/2
    summary <- c(mean(delta),mean(delta)-bound,mean(delta)+bound)
    cols <- paste0(prefix,c("","_low","_high"))
    expected <- as.numeric(direct[contrast==label,..cols])
    stopifnot(max(abs(summary-expected))<1e-8)
    pairs[[length(pairs)+1L]] <- data.table(age,contrast=label,rep=1:4,value=delta)
    intervals[[length(intervals)+1L]] <- data.table(age,contrast=label,estimate=summary[1L],low=summary[2L],high=summary[3L])
  }
}
write_precise(rbindlist(pairs),file.path(out,"flat_figure_age_pairs.tsv"))
write_precise(rbindlist(intervals),file.path(out,"flat_figure_intervals.tsv"))

# 29x10.2  Keep the six held ub pairs separate from 36 K36 rotations ----
# These 36 points reuse the six K36 sample pairs. They show
# sensitivity to the allocation and are not independent animals.
independent <- dcast(held,held_pair~group,value.var="meanlog")[order(held_pair)]
means <- support <- list()
for (fold in 0:7) {
  prefix <- file.path(out,paste0("flat_",fold,"_"))
  means[[fold+1L]] <- fread(paste0(prefix,"means.tsv.gz"),dec=".")[variable=="validation"]
  support[[fold+1L]] <- fread(paste0(prefix,"support.tsv"),dec=".")
}
z <- rbindlist(means)
checks <- rbindlist(support)
stopifnot(nrow(z)==nrow(checks),!anyDuplicated(checks,by=c("fold","partition")))
partitions <- z[,lapply(.SD,mean),by=partition,.SDcols=four][order(partition)]
byfold <- z[,lapply(.SD,mean),by=fold,.SDcols=four]
target <- function(label) as.numeric(exposure[variable==label,..four])
stopifnot(max(abs(colMeans(independent[,..four])-target("checked")))<1e-8,
          max(abs(colMeans(byfold[,..four])-target("validation")))<1e-8)
print(checks[,.(small_low=min(flat),small_high=max(flat),gain_low=min(gain),gain_high=max(gain),minimum=min(minimum_ess))])
write_precise(partitions,file.path(out,"flat_figure_k36_partitions.tsv"))
positions <- list()
for (assay in c("H2AK119ub","H3K36me2")) {
  x <- if (assay=="H2AK119ub") independent else partitions
  selection <- target(if (assay=="H2AK119ub") "ub_d" else "score")
  validation <- target(if (assay=="H2AK119ub") "checked" else "validation")
  for (j in 1:4)
    positions[[length(positions)+1L]] <- data.table(assay,arm=four[j],at=ticks[j],id=x[[1L]],
       x=ticks[j]+seq(-.15,.15,length.out=nrow(x)),y=x[[four[j]]],chosen=selection[j],held=validation[j])
}
write_precise(rbindlist(positions),file.path(out,"flat_figure_exposure_points.tsv"))

# 29x10.3  Compare interval definitions and the independently anchored cohort ----
methods <- data.table(description=c("Split H3K36me2","Unique endpoints","1,001 bp windows","All K36 pairs",
                          "Narrower small change","H2AK119ub summits"),
          rule=c("split","split","split","matched","narrow","split"),
          measurement=c("map30","unique","map30_near","map30","map30","map30"))
result <- list()
for (i in seq_len(nrow(methods))) {
  option <- methods[i]
  if (i==6L) table <- initial[panel=="primary" & fit=="matched" & definition=="split"] else {
    source <- if (i<=3L) effects else pooled
    table <- source[method==option$rule]
  }
  x <- table[mode==option$measurement & scale=="ratio" & contrast=="interaction"]
  stopifnot(nrow(x)==1L)
  result[[i]] <- x[,.(description=option$description,estimate=adult,low=adult_low,high=adult_high,
                 chromosome_low=adult_chr_low,chromosome_high=adult_chr_high)]
}
print(rbindlist(result))
write_precise(rbindlist(result),file.path(out,"flat_figure_checks.tsv"))
cat("Saved the paired and sensitivity measurements in",out,"\n")
