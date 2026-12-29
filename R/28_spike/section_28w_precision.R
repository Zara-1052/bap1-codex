# 28_spike/section_28w_precision.R
# Can this design distinguish a 10–15% difference in mouse yield?
# How much depends on the pairing, duplicate policy and one control?
# Unit: one post hoc pair, one date or one mark-specific adjusted fit.
# Inputs: 28v estimates and 28r library counts.
# Outputs: tables/precision/ replicate and pair sensitivities,
# detectable effects, power and the required six-pair spread.
# Working directory: research/R
# Rscript 28_spike/section_28w_precision.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("28_spike/calibrated_ratios.R")
base <- "28_spike/tables"
measure <- file.path(base,"expansion")
out <- file.path(base,"precision")
dir.create(out,showWarnings=FALSE)
data <- fread(file.path(measure,"per_library_log2.tsv"),colClasses=list(character="collection_date"))
data[,suffix:=as.integer(sub("^.*(Ctrl|Mut)","",library))]
data[,log2_unique:=log2(mouse_pairs_est/ecoli_unique_masked)]
dates <- fread(file.path(measure,"contrasts.tsv"))
fit <- fread(file.path(measure,"genotype_fit_date_adjusted.tsv"))
alpha <- .05
requested_power <- .8
changes <- c(1.10,1.15)

# 28w.1  Examine same-date duplicates before computing their spread ----
# The archived detail string lists the two libraries in ascending
# order. The numerical value subtracts the first from the second.
# Preserve the name order and make the directed difference explicit.
setorder(data,mark,collection_date,genotype,suffix)
replicate <- data[,if (.N==2L) .(first=library[1],second=library[2],first_y=log2_mouse_over_ecoli[1L],
                     second_y=log2_mouse_over_ecoli[2L]),by=.(mark,collection_date,genotype)]
replicate[,second_minus_first:=second_y-first_y]
differences <- replicate[,.(mark,quantity="same-date same-genotype replicate difference",
   detail=paste(collection_date,genotype,paste(sub("Late","",first),sub("Late","",second),sep="-")),
   value=second_minus_first)]
spread <- differences[,.(quantity="replicate SD from same-date duplicates",
     detail=sprintf("k=%d duplicate pairs",.N),value=sqrt(sum(value^2)/(2*.N))),by=mark]
print(spread)
write_precise(replicate,file.path(out,"directed_differences.tsv"))
write_precise(rbind(differences,spread),file.path(out,"replicate_duplicates.tsv"))

# 28w.2  Compare before and after omitting individual pairs ----
# The genotype of Ctrl3 is not resolved by a Cre read alone. Use
# omission sensitivities and keep the supplied identities unchanged.
sensitivity <- references <- list()
for (name in unique(data$mark)) {
  subset <- data[mark==name]
  pairs <- suffix_pairs(subset)
  alternatives <- copy(subset)
  alternatives[,log2_mouse_over_ecoli:=log2_unique]
  unique_pairs <- suffix_pairs(alternatives)
  effects <- list()
  effects[["suffix pairs, raw pairs (primary)"]] <- pairs$diff_log2_mut_minus_ctrl
  effects[["suffix pairs, unique fragments"]] <- unique_pairs$diff_log2_mut_minus_ctrl
  for (idx in pairs$pair) effects[[paste("leave out pair",idx)]] <- pairs[pair!=idx,diff_log2_mut_minus_ctrl]
  if (name=="H2AK119ub") {
    effects[["drop pair 3 (Ctrl3 carries Cre DNA)"]] <- pairs[ctrl!="H2AK119ubLateCtrl3",diff_log2_mut_minus_ctrl]
    without <- date_differences(subset[library!="H2AK119ubLateCtrl3"])
    effects[["date means, Ctrl3 excluded"]] <- without$diff_log2_mut_minus_ctrl
    effects[["suffix pairs, excluding low-E. coli date 2025-05-14"]] <-
          pairs[collection_date!="2025-05-14",diff_log2_mut_minus_ctrl]
    write_precise(without,file.path(out,"dates_no_control3.tsv"))
  }
  references[[name]] <- list(raw=pairs,distinct=unique_pairs,alternatives=effects)
  sensitivity[[name]] <- rbindlist(lapply(names(effects),function(label)
        cbind(mark=name,variant=label,mean_ratio(effects[[label]]))))
}
result <- rbindlist(sensitivity)
print(result[,.(mark,variant,mean,p)])
write_precise(result,file.path(out,"pair_sensitivity.tsv"))
saveRDS(references,file.path(out,"pair_contributions.rds"))

# 28w.3  Separate the approximation from exact noncentral-t power ----
# The original used the sum of two t quantiles times the SE. For
# comparison, solve for the noncentrality yielding the same requested
# power on both tails. Both calculations condition on a plug-in SD.
power_at <- function(effect,df,se) {
  critical <- qt(1-alpha/2,df)
  pt(-critical,df,ncp=effect/se)+pt(critical,df,ncp=effect/se,lower.tail=FALSE)
}
ncp_required <- function(df) uniroot(function(ncp) power_at(ncp,df,1)-requested_power,
                                     interval=c(0,24),tol=1e-12)$root
scales <- rbind(dates[,.(mark,unit,df=n-1L,se=sd/sqrt(n))],
               fit[,.(mark,unit="date_adjusted_model",df,se)])
scales[,approx_log2:=(qt(1-alpha/2,df)+qt(requested_power,df))*se]
scales[,exact_log2:=vapply(df,ncp_required,numeric(1L))*se]
scales[,c("approx_ratio","exact_ratio"):=list(2^approx_log2,2^exact_log2)]
power <- rbindlist(lapply(changes,function(ratio) {
  d <- copy(scales)
  d[,c("target_ratio","power"):=list(ratio,power_at(log2(ratio),df,se))]
  d
}))
n <- 6L
required <- data.table(n,ratio=changes,
    approximate_sd=log2(changes)*sqrt(n)/(qt(1-alpha/2,n-1L)+qt(requested_power,n-1L)),
    exact_sd=log2(changes)*sqrt(n)/ncp_required(n-1L))
print(scales)
print(required)
write_precise(scales,file.path(out,"detectable_change.tsv"))
write_precise(power,file.path(out,"power_at_10_15.tsv"))
write_precise(required,file.path(out,"required_pair_sd.tsv"))
cat("Saved influence and power calculations in",out,"\n")
