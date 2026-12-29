# 29_k36/section_29k17_six_pair_thresholds.R
# Do acquired peaks remain concentrated in the predicted group with the corrected S8 identity?
# Unit    each active summit classified using all six H3K36me2 pairs or one sex
# Inputs  29j01 frozen thresholds and events, 29l0 full measured K36 panels and 29k02 sample registrations
# Outputs 29_k36/tables/six/ classifications, rate comparisons and alternate thresholds
# From research/R in mariner_env run
# Rscript 29_k36/section_29k17_six_pair_thresholds.R

library(data.table)
setDTthreads(1L)
source("29_joint/relative_acquisition.R")
source("29_polycomb/event_rates.R")
source("29_k36/replicate_panels.R")
source("shared/decimal_input.R")
out <- "29_k36/tables/six"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
d <- joint_sites()
panels <- k36_panels(d,six=TRUE)
roster <- fread("29_k36/tables/k36_metadata.tsv")[order(mark,condition,rep)]
cuts <- as.data.table(tsv_decimal(file.path(joint_root,"joint_thresholds.tsv")))
samples <- list(all6=1:6,males=1:3,females=4:6)
endpoints <- c("relative_new","cross","cross_both","GT1","ring_gain")

# 29k17.1  Check the four groups of six library labels ----
# Columns 1–3 are male. Columns 4–6 are female. A tag is shared
# across marks. Splitting each mark independently could therefore
# reuse the same animals in selection and baseline adjustment.
print(roster[,.(mark,dba_id,sex,condition,rep,tag)])
stopifnot(nrow(roster)==24L,uniqueN(roster$tag)==12L,all(roster$sex==rep(c("M","F"),each=3L,times=4L)),
      all(roster$rep==rep(1:6,4L)),identical(roster$tag[1:12],roster$tag[13:24]))
a <- panels$k36me2
difference <- a[,2,]-a[,1,]
early <- findInterval(d$e_me3_d,cuts$e_me3_d,left.open=TRUE)+1L
stopifnot(identical(early,d$early))
print(data.table(landmark=d$landmark[1:4],difference[1:4,],mean_change=ordered_mean(difference)[1:4]))

# 29k17.2  Freeze the old thresholds or train new ones ----
# Repeat the historical comparison using all six pairs and each sex
# separately. The early H3K27me3 boundaries stay fixed throughout.
# A new H3K36me2 threshold sees only the training chromosomes.
scopes <- list(training=!d$held,holdout=d$held,all=rep(TRUE,nrow(d)))
draws <- lapply(scopes,function(i) chromosome_draws(d$chrom[i],551944L,10000L))
members <- rates <- list()
for (selection in names(samples)) {
  score <- ordered_mean(difference[,samples[[selection]],drop=FALSE])
  boundaries <- list(initial=cuts$k36me2_d,
          reestimated=quantile(score[!d$held],c(1/3,2/3),names=FALSE))
  for (rule in names(boundaries)) {
    thresholds <- boundaries[[rule]]
    tertile <- findInterval(score,thresholds,left.open=TRUE)+1L
    high <- early==3L & tertile==1L
    low <- early==1L & tertile==3L
    members[[length(members)+1L]] <- data.table(selection,rule,landmark=d$landmark,early,
           k36=tertile,difference=score,upper=high,lower=low)
    # Here the comparison is selected sites versus every other site.
    # 29k18 instead compares the two opposite corners after matching.
    for (scope in names(scopes)) {
      i <- scopes[[scope]]
      events <- rbindlist(lapply(endpoints,function(field)
        event_comparison(d$chrom[i],high[i],d[[field]][i],field,scope,draws[[scope]])))
      rates[[length(rates)+1L]] <- cbind(data.table(selection,rule,left=thresholds[1],right=thresholds[2]),events)
    }
  }
}
candidates <- rbindlist(members)
comparisons <- rbindlist(rates)
print(comparisons[endpoint=="relative_new",.(selection,rule,subset,n_case,events_case,n_other,events_other,rr)])
write_precise(candidates,file.path(out,"six_joint_members.tsv.gz"))
write_precise(comparisons,file.path(out,"six_joint_rates.tsv"))
cat("Saved six-pair classifications and event rates under",out,"\n")
