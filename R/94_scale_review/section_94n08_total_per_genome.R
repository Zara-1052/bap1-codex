# 94_scale_review/section_94n08_total_per_genome.R
# At what total change per genome would each observed share stop falling?
# Unit    A mean of four within-date log2 changes or one of its date components.
# Inputs  94n06 date-specific scales and 94n07 class estimates.
# Outputs 94_scale_review/tables/{class_scenarios.tsv,by_date.tsv,totals.tsv,
#         scale_invariance.tsv,scale_corrections.tsv,track_comparison.tsv}.
# From research/R run
# Rscript 94_scale_review/section_94n08_total_per_genome.R

source("94_scale_review/scale_inputs.R")
offsets <- read_scale("scale_by_date.tsv")
d <- read_scale("share_changes.tsv")
means <- read_scale("reference_changes.tsv")
spike <- subset(read_scale("contrasts.tsv","28_spike/tables/expansion"),mark=="H2AK119ub" & unit=="date")
scales <- c("lab","depth","ecoli","rle","tmm","median","lab_printed")
alternative <- read_scale("zero_sensitivity.tsv")
offsets$per_library_positive <- alternative$hypothetical[match(offsets$date,alternative$date)]
scales <- c(scales,"per_library_positive")

# 1. An unknown log2 mutant/control total per genome, x, shifts
# all classes equally. Zero change occurs when x is the negative
# of the observed change in log2 read share. The track offsets and
# E. coli ratio refer to different physical quantities.
domain <- subset(means,version=="both" & field=="me3_only")
print(domain)
cat("At the observed track offset the domain estimate is",
    domain$mean_share+mean(offsets$lab),"log2\n")
cat("At the 15 kb RLE offset it is",domain$mean_share+mean(offsets$rle),"log2\n")

# 2. Retain the rounded assumptions used in the two historical texts
# beside the unrounded estimates. ESC values here are arithmetic scale
# examples. Their interpretation depends on background in 94n09.
x <- c("lab -0.276"=-.276,"depth 0"=0,"E. coli +0.225"=.225,
       "bg-bin RLE"=mean(offsets$rle),"bg-bin TMM"=mean(offsets$tmm),
       "ESC 1.5x, b=0"=log2(1.5),"ESC 1.5x, b=0.5"=log2(1.5*.5+.5),
       "review lab -0.28"=-.28,"review ESC +0.58"=.58,
       "dated track total"=mean(offsets$lab),"dated E. coli"=mean(offsets$ecoli),
       "E. coli lower"=spike$lo,"E. coli upper"=spike$hi,
       "rounded lower"=-.08,"rounded upper"=.53,"threefold total"=log2(3))
scenarios <- do.call(rbind,lapply(seq_len(nrow(means)),function(i) {
  z <- means[i,]
  data.frame(version=z$version,name=z$name,field=z$field,scenario=names(x),
             x=unname(x),share=z$mean_share,break_even=z$break_even,total=z$mean_share+x)
}))
print(subset(scenarios,version=="historical" & scenario %in% names(x)[1:7],
             select=c(field,scenario,share,total)),row.names=FALSE)
save_scale(scenarios,"class_scenarios.tsv")

# 3. Do the signs agree on every collection date? The first
# collection has the smallest active-site share change. A four-date
# average can hide a negative value there on the track scale.
i <- match(d$date,offsets$date)
stopifnot(!anyNA(i),!anyDuplicated(offsets$date))
measure <- do.call(rbind,lapply(scales,function(scale) {
   x <- offsets[[scale]][i]
   data.frame(d[c("version","field","date","share")],scale,x,total=d$share+x)
}))
print(subset(measure,version=="both" & scale=="lab" & field=="active"))
summary <- aggregate(cbind(share,x,total)~version+field+scale,measure,mean)
support <- aggregate(total~version+field+scale,measure,function(z) sum(z>0))
names(support)[4] <- "positive_dates"
summary <- merge(summary,support,by=c("version","field","scale"))
print(subset(summary,version=="both" & field %in% c("me3_only","quiet")))
save_scale(measure,"by_date.tsv")
save_scale(summary,"totals.tsv")

# 4. Subtract the same quiet effect on every scale. The remainder
# should equal the directly computed within-library contrast.
keys <- c("version","date","scale")
quiet <- subset(measure,field=="quiet",select=c(keys,"total"))
joined <- merge(subset(measure,field %in% c("me3_only","active")),quiet,
                by=keys,suffixes=c("","_quiet"))
joined$contrast <- joined$total-joined$total_quiet
direct <- subset(read_scale("within_library.tsv"),denominator=="quiet")
j <- match(paste(joined$version,joined$date,joined$field),paste(direct$version,direct$date,direct$numerator))
stopifnot(!anyNA(j))
joined$direct <- direct$delta[j]
joined$residual <- joined$contrast-joined$direct
print(aggregate(residual~scale,joined,range))
save_scale(joined,"scale_invariance.tsv")

# 5. Change one upstream decision at a time. Replacing the first
# base of each overlay and enforcing readable numerators leave the
# control classes alone. A gained or lost peak may contain both kinds
# of bins, so quantify the signed changes rather than assuming zero.
key <- function(x) paste(x$field,x$date,x$scale)
base <- subset(measure,version=="historical")
corrections <- subset(measure,version!="historical")
corrections$previous <- base$total[match(key(corrections),key(base))]
corrections$change <- corrections$total-corrections$previous
corrections$sign_changed <- sign(corrections$previous)!=sign(corrections$total)
print(aggregate(abs(change)~version+field,corrections,max))
save_scale(corrections,"scale_corrections.tsv")

# 6. A plotted track weights bases by signal, while the primary O1
# measurement assigns one midpoint to each selected fragment. Adding
# the same offset to the two kinds of share need not give equal effects.
trace <- c(historical="24_scale/tables/trace",both="23_peak_coordinates/tables/24_scale/trace")
lookup <- c(ov_up="ub_up",ov_down="ub_down",active="active",quiet="quiet",me3_only="me3_only")
comparison <- list()
for (v in names(trace)) {
  track <- subset(read_scale("date_effects.tsv",trace[[v]]),scale=="lab_rnorm" & date!="mean_over_dates")
  midpoint <- subset(measure,version==v & scale=="lab")
  for (f in names(lookup)) {
    z <- midpoint[midpoint$field==f,]
    z$plotted <- track[[lookup[[f]]]][match(z$date,track$date)]
    z$signal_minus_midpoint <- z$plotted-z$total
    comparison[[paste(v,f)]] <- z
  }
}
track_effects <- do.call(rbind,comparison)
print(aggregate(cbind(total,plotted)~field+version,track_effects,mean))
save_scale(track_effects,"track_comparison.tsv")
cat("Saved all scenario and date comparisons in",tables,"\n")
