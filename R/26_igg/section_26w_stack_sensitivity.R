# 26_igg/section_26w_stack_sensitivity.R
# Is the inferred Bap1 core retention explained by one dense stack?
# How far apart could the two control profiles be on this scale?
# Unit: a contiguous positive run, then a conditional count comparison.
# Inputs: 26u core lengths and 26v intervals, tracks and P12 fragment counts.
# Outputs: tables/deletion/ per-control tests, mutation calibration,
# conditional intervals and the consequences of each fragment rule.
# Working directory: research/R
# Rscript 26_igg/section_26w_stack_sensitivity.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("26_igg/signal_integral.R")
out <- "26_igg/tables/deletion"
fasta <- Sys.getenv("BAP1_MASKED_FASTA","/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10.fa")
bins <- fread(file.path(out,"intervals.tsv"))
ratios <- fread(file.path(out,"marker_ratios.tsv"),na.strings="NA")
window <- fread("26_igg/tables/markers/intervals.tsv")[marker=="Bap1"]
stack <- c(31254100L,31254550L)
stack_bp <- readable_bases(fasta,"chr14",stack[1L],stack[2L])
flank_bp <- window$flank
R0 <- c(.35,.5,1)

# 26w.1  Count complete runs under each version of the left boundary ----
# Clip positive intervals to their windows. Adjacent positive values
# of different heights belong to the same run. Keep both the maximum
# height and the integral of that run.
positive_runs <- function(data,core_start) {
  d <- copy(data)
  d[region=="core",left:=core_start]
  d[,s:=pmax(start,left)]
  d[,e:=pmin(end,right)]
  d <- d[s<e][order(track,region,s)]
  d[,id:=cumsum(s!=shift(e,fill=-1L)),by=.(track,region)]
  d[,.(start=min(s),end=max(e),height=max(value),integral=sum(value*(e-s))),by=.(track,region,id)]
}
# Treat total core count as binomial conditional on core and flank
# counts. Transform its exact proportion interval back to a rate ratio.
ratio_interval <- function(a,b,exposure_a,exposure_b) {
  stopifnot(a>=0,b>=0,a+b>0)
  interval <- binom.test(a,a+b)$conf.int
  limit <- interval/(1-interval)*(exposure_b/exposure_a)
  data.table(ratio=(a/exposure_a)/(b/exposure_b),lo=limit[1L],hi=limit[2L])
}
starts <- c(verifier=window$start+1L,original=window$start)
tests <- members <- contrasts <- list()
for (method in names(starts)) {
  length_bp <- readable_bases(fasta,"chr14",starts[method],window$end)
  runs <- positive_runs(bins,starts[method])
  runs[,stack_hit:=track=="IgG2" & region=="core" & start==stack[1L] & end==stack[2L]]
  stopifnot(sum(runs$stack_hit)==1L)
  members[[method]] <- cbind(boundary=method,runs)
  # 26w.2  Remove one observed stack and its readable exposure ----
  # Compare dividing the signal by 300 with counting nonzero runs
  # and adding their maxima. A per-track test is not a proof of identity.
  for (setting in c("IgG1","IgG2","IgG2_no_stack")) {
    exclude <- setting=="IgG2_no_stack"
    name <- if(exclude)"IgG2" else setting
    x <- runs[track==name & !(stack_hit & exclude)]
    usable <- length_bp-as.integer(exclude)*stack_bp
    count <- function(x) c(runs=nrow(x),sum_max=sum(x$height),int300=round(sum(x$integral)/300))
    a <- count(x[region=="core"])
    b <- count(x[region!="core"])
    for (rule in names(a)) {
      kc <- a[rule]
      kf <- b[rule]
      interval <- ratio_interval(kc,kf,usable,flank_bp)
      prob <- R0*usable/(R0*usable+flank_bp)
      p <- pbinom(kc-1L,kc+kf,prob,lower.tail=FALSE)
      tests[[paste(method,setting,rule)]] <- data.table(boundary=method,setting,rule,kc,kf,
             core_bp=usable,flank_bp,ratio=interval$ratio,lo=interval$lo,hi=interval$hi,
             null_ratio=R0,probability=prob,p)
    }
  }
}
results <- rbindlist(tests)
print(results[boundary=="verifier" & null_ratio==.35,.(setting,rule,kc,kf,ratio,lo,hi,p)])
write_precise(rbindlist(members),file.path(out,"positive_runs.tsv"))
write_precise(results,file.path(out,"event_tests.tsv"))

# 26w.3  Compare the two rates with flank counts as fixed exposures ----
# The interval describes the conditional model only. Agreement between
# the two point estimates cannot rule out a difference in genotypes.
for (type in unique(results$rule)) for (side in names(starts)) {
  d <- results[rule==type & boundary==side & null_ratio==.35]
  a <- d[setting=="IgG1"]
  b <- d[setting=="IgG2"]
  ci <- ratio_interval(a$kc,b$kc,a$kf,b$kf)
  contrasts[[paste(type,side)]] <- cbind(boundary=side,rule=type,ci)
}
conditional <- rbindlist(contrasts)
print(conditional)
write_precise(conditional,file.path(out,"conditional_comparison.tsv"))

# 26w.4  Keep the verifier's historical P12 panel and the full release ----
# Per-assay pooling first sums all four animals' fragments on each
# side. Ratios of medians were used for the plotted adult calibration.
old <- ratios[startsWith(group,"P12_")]
old[,assay:=sub("_(ctrl|mut)$","",group)]
old[,genotype:=sub("^.*_","",group)]
pooled <- old[,.(n=.N,core=sum(core),flank=sum(flank)),by=.(assay,genotype,boundary,release)]
readable <- vapply(starts,function(s)readable_bases(fasta,"chr14",s,window$end),numeric(1L))
pooled[,core_bp:=readable[boundary]]
pooled[,ratio:=(core/core_bp)/(flank/flank_bp)]
paired <- pooled[,{
  c <- genotype=="ctrl"
  m <- genotype=="mut"
  data <- ratio_interval(core[m],core[c],flank[m],flank[c])
  list(ctrl=ratio[c],mut=ratio[m],relative=data$ratio,lower=data$lo,upper=data$hi)
},by=.(assay,boundary,release)]
adult <- ratios[startsWith(group,"adult_")]
adult[,c("assay","genotype"):=list(sub("_(ctrl|mut)$","",group),sub("^.*_","",group))]
medians <- adult[,.(ctrl=median(ratio[genotype=="ctrl"]),mut=median(ratio[genotype=="mut"])),by=.(assay,boundary)]
medians[,relative:=mut/ctrl]
effects <- dcast(paired,assay+boundary~release,value.var=c("relative","lower","upper"))
effects[,change:=relative_both_signs-relative_positive_tlen]
print(effects)
write_precise(pooled,file.path(out,"p12_grouped.tsv"))
write_precise(paired,file.path(out,"p12_relative.tsv"))
write_precise(effects,file.path(out,"p12_rule_effects.tsv"))
write_precise(medians,file.path(out,"adult_medians.tsv"))
cat("Saved deletion sensitivity tests in",out,"\n")
