# 87_activity_limits/section_87u05_amounts.R
# Does a higher ratio mean that the later group gained acetylation?
# Unit: log2 CPM in one weighted group and a high/low ratio in the same library.
# Inputs: 87t02 count matrix, original total unique fragments and 87t06 weights.
# Outputs: tables/amounts_library.tsv, amounts.tsv and context.tsv.
# Working directory: research/R
# Rscript 87_activity_limits/section_87u05_amounts.R

suppressPackageStartupMessages(library(dplyr))
source("87_activity_limits/profile_data.R")
panel <- read_profiles()
m <- panel$libraries
x <- panel$sites
groups <- panel$groups

# 1. Separate the numerator and denominator. Divide by all retained
# autosomal fragments in each library before estimating a group change.
# Shares are compositional, so an absolute nuclear amount is unknown.
adult <- filter(m,age=="adult",mark=="ac")
w <- history_pair(groups,"Zhao")
cpm <- profile_cpm(x,adult)
later <- log2(as.vector(w[,1]%*%cpm))
earlier <- log2(as.vector(w[,2]%*%cpm))
print(data.frame(adult[c("sample","genotype","date")],later,earlier))
print(rbind(later=contrast(later,adult),earlier=contrast(earlier,adult),
            relative=contrast(later-earlier,adult)))

# 2. Repeat for the same external positions and both assays. For
# primary panels report each class in log CPM and the geometric mean
# CPM in controls and mutants. A ratio itself needs no depth adjustment.
pairs <- which(groups$key$c== -1L)
values <- summaries <- effects <- list()
for (i in pairs) {
  weights <- groups$pairs[[i]]
  target <- groups$key$target[i]
  model <- groups$key$model[i]
  for (stage in ages) for (assay in c("ac","ub")) {
    cohort <- m[m$age==stage & m$mark==assay,]
    control <- cohort$genotype=="ctrl"
    core <- fragments(x,cohort)
    outer <- fragments(x,cohort,TRUE)
    if (target=="FrankPeaks" || model=="all_measured") {
      for (zone in c("center","outside")) {
        norm <- profile_cpm(x,cohort,outer=zone=="outside")
        for (group in c("high","low")) {
          tag <- data.frame(target,age=stage,mark=assay,zone,group)
          signal <- log2(as.vector(weights[,group]%*%norm))
          summaries[[length(summaries)+1L]] <- data.frame(tag,ctrl_cpm=2^mean(signal[control]),
                   mut_cpm=2^mean(signal[!control]),contrast(signal,cohort))
          values[[length(values)+1L]] <- data.frame(tag[rep(1,nrow(cohort)),],
                 cohort[c("sample","genotype","date")],log2_cpm=signal,row.names=NULL)
        }
      }
    }

    # 3. The broad H3K27ac flanks supply a local background estimate.
    # Subtract before averaging, leaving negative sites in the sum.
    # H2AK119ub has 1–3 kb shoulders instead of these flanks.
    windows <- list(center=core,outer=outer)
    if (assay=="ac") windows$center_minus_outer_density <- core-1001/16000*outer
    for (zone in names(windows)) {
      means <- crossprod(weights,windows[[zone]])
      tag <- data.frame(target,model,age=stage,mark=assay,zone)
      if (min(means)<=0) {
        row <- data.frame(tag,status="nonpositive after subtraction")
      } else {
        ratio <- log2(means[1,]/means[2,])
        row <- data.frame(tag,status="ok",ctrl=mean(ratio[control]),mut=mean(ratio[!control]),
                          contrast(ratio,cohort))
      }
      effects[[length(effects)+1L]] <- row
    }
  }
}
amounts <- bind_rows(summaries)
context <- bind_rows(effects)
print(filter(amounts,target=="Zhao",age=="adult",zone=="center"))
print(filter(context,status!="ok"))
write_precise(bind_rows(values),file.path(limit_tables,"amounts_library.tsv"))
write_precise(amounts,file.path(limit_tables,"amounts.tsv"))
write_precise(context,file.path(limit_tables,"context.tsv"))
cat("Saved",nrow(amounts),"class effects and",nrow(context),"ratios in",limit_tables,"\n")
