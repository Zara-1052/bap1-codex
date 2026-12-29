# 29_parmar_method/section_29pm08_effect_units.R
# Are the 3D and S5B axes measuring the same change?
# Unit    one peak shared by the two published panels, with the S5B-only rows kept apart
# Inputs  29pm06 raw intensities, 29pm07 fitted log2 coefficients and adjusted P values
# Outputs paired fold changes, threshold identities and exact sets of changed records
# From research/R in mariner_env run
# Rscript 29_parmar_method/section_29pm08_effect_units.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_parmar_method/tables"
source("29_parmar_method/moderated_effects.R")
dest <- file.path(out,"S3")
sheets <- readRDS(file.path(dest,"submitted.rds"))
figure <- sheets$figure
supplement <- sheets$supplement
candidate <- fread(file.path(dest,"candidate_decisions.tsv.gz"))[candidate=="log2(x), zeros NA"]
stopifnot(identical(figure$Coordinate,candidate$Coordinate))
matched <- supplement[match(figure$Coordinate,Coordinate)]
x <- as.matrix(sheets$late[,-1L])
is_late <- grepl("late",colnames(x))
stopifnot(identical(figure$Coordinate,matched$Coordinate),identical(figure$adj.P.Val,matched$adj.P.Val))

# 29pm08.1  Place the two reported effects next to both definitions ----
# An arithmetic mean includes zero values. The fitted difference of
# mean logs omits them. Neither choice changes the reported significance
# decision when these alternative scales are used for display alone.
effects <- data.table(Coordinate=figure$Coordinate,zeros=rowSums(x<=0),adj.P.Val=figure$adj.P.Val,
    figure=figure[["log2 FC"]],ratio=log_ratio_of_means(x,is_late),coefficient=candidate$logFC,
    supplement=matched$logFC)
effects[,converted:=supplement/log(2)]
effects[,unit_ratio:=supplement/coefficient]
effects[,reported_difference:=supplement-figure]
effects[,estimand_difference:=coefficient-ratio]
print(effects[order(-abs(estimand_difference))][1:5])
print(effects[,.(cor_log_p=cor(log10(adj.P.Val),log10(matched$adj.P.Val)),
   largest_3D=max(abs(figure-ratio)),largest_S5B_raw=max(abs(supplement-coefficient)),
   largest_S5B_converted=max(abs(converted-coefficient)),median_mixed=median(reported_difference),
   median_abs_mixed=median(abs(reported_difference)),maximum_mixed=max(abs(reported_difference)))])
print(quantile(effects$unit_ratio,c(.25,.5,.75),na.rm=TRUE))
print(quantile(abs(effects$estimand_difference),c(.5,.95,1)))
write_precise(effects,file.path(dest,"effect_definitions.tsv.gz"))

# 29pm08.2  Which 1.5-fold decisions would change? ----
# If natural logs had been treated as log2, the nominal 1.5-fold
# line would mean about 1.79-fold. The historical mixed-unit test
# is a diagnostic. The actual threshold drawn in S5B is unknown.
threshold <- log2(1.5)
cat("Threshold",threshold,"as a natural log equals fold",exp(threshold),"\n")
classify <- function(effect,adjusted) {
  decision <- rep("no call",length(effect))
  decision[adjusted<.05 & effect<=-threshold] <- "down"
  decision[adjusted<.05 & effect>=threshold] <- "up"
  decision
}
summarize <- function(values,p,definition,scope="shared") {
  flag <- classify(values,p)
  data.table(scope=scope,definition=definition,n=length(values),significant=sum(p<.05),
    down=sum(p<.05 & values<0),up=sum(p<.05 & values>0),
    down_1.5=sum(flag=="down"),up_1.5=sum(flag=="up"))
}
names_to_test <- c("figure","ratio","coefficient","supplement","converted")
totals <- rbindlist(lapply(names_to_test,function(name) {
  summarize(effects[[name]],effects$adj.P.Val,name)
}))
totals <- rbind(totals,
    summarize(supplement$logFC,supplement$adj.P.Val,"supplement","all S5B"),
    summarize(supplement$logFC/log(2),supplement$adj.P.Val,"converted","all S5B"))
print(totals)
effects[,historical:=classify(supplement,adj.P.Val)]
effects[,corrected:=classify(converted,adj.P.Val)]
effects[,displayed:=classify(figure,adj.P.Val)]
effects[,limma:=classify(coefficient,adj.P.Val)]
print(effects[historical!=corrected, .N,by=.(historical,corrected)])
print(effects[displayed!=limma,.N,by=.(displayed,limma)])
write_precise(effects[,.(Coordinate,historical,corrected,displayed,limma)],file.path(dest,"effect_calls.tsv.gz"))
write_precise(totals,file.path(dest,"threshold_counts.tsv"))
cat("Saved effect definitions and individual threshold decisions in",dest,"\n")
