# Rscript verification/rna/check_94n06_10.R from research/R in mariner_env.
source("verification/rna/scale_checks.R")
capture_math <- file.path(capture,Sys.getenv("SCALE_ARITHMETIC","arithmetic_final"))
u <- "../investigations/ub_composition"
previous <- file.path(u,"results")
trace <- file.path(u,"lab_trace/results")
spike <- file.path(u,"spike/results/expansion")
checks <- raw <- list()
# Check the shared p99 definition, heights and all reported tail compositions.
q <- read_scale("positive_bins.tsv")
y <- subset(read_target("quantiles.tsv",trace),type=="input")
factors <- data.frame(lib=q$lib,n_bins_kept=q$kept,frac_kept_zero=q$zeros/q$kept,z99=q$q99,nf_z99=q$factor_common)
checks$quantiles <- compare_sheet(factors,y[names(factors)],"shared p99 support","lib")
high <- subset(read_scale("upper_tail.tsv"),version=="original")
reference <- subset(read_target("threshold_fractions.tsv",trace),type=="rnorm")
cols <- setdiff(names(high),"version")
checks$tail <- compare_sheet(high[cols],reference[cols],"threshold class and overlay rates",c("selection","lib"))
data <- subset(read_target("threshold_location.tsv",trace),type=="input" & selection=="top1pct")
raw$high <- part4("all above input p99",q$original_top,data$n_bins[match(q$lib,data$lib)])

# Independently expand one height histogram at a time for the new
# individual-positivity sensitivity. Avoid interpolation in the inverse CDF.
freq <- lapply(c(chromosomes,"chrX"),function(chr) {
  d <- readRDS(file.path("24_scale/tables/trace/chromosomes",paste0(chr,".rds")))$frequency
  as.data.frame(d[d$type=="input" & d$height>0L,])[c("lib","height","bins")]
})
d <- do.call(rbind,freq)
for (i in seq_len(nrow(q))) {
  z <- d[d$lib==q$lib[i],]
  heights <- rep(z$height,z$bins)
  expected <- quantile(heights,.99,type=7,names=FALSE)
  id <- q$lib[i]
  raw[[id]] <- part4(paste(id,"positive support and ties"),c(q$kept[i]-q$zeros[i],q$q99_positive[i],q$positive_top[i]),
                    c(length(heights),expected,sum(heights>=expected)))
  rm(heights)
  invisible(gc())
}
scales <- read_scale("scale_by_date.tsv")
x <- subset(read_target("offset_summary.tsv",trace),date!="mean")
raw$lab <- part4("original lab shifts",scales$lab,x$lab_offset_log2_total_rnorm[match(scales$date,x$date)],
                 1e-10,sign_test=TRUE)
w <- subset(read_target("date_differences.tsv",spike),mark=="H2AK119ub")
raw$ecoli <- part4("E. coli date shifts",scales$ecoli,w$diff_log2_mut_minus_ctrl[match(scales$date,w$collection_date)],
                 1e-10,sign_test=TRUE)
initial <- subset(read_target("date_effects.tsv",previous),mark==assay)
shares <- read_scale("share_changes.tsv")
actual <- subset(shares,version=="historical")
values <- vapply(seq_len(nrow(actual)),function(i) initial[[actual$field[i]]][match(actual$date[i],initial$date)],numeric(1))
raw$shares <- part4("archived shares",actual$share,values,1e-10,sign_test=TRUE)
# For the other three versions test the independent 22e and 92o date summaries.
paths <- c(readable=ub,workbook_start=file.path(alternate,"historical"),both=alternate)
for (v in names(paths)) {
  date <- subset(read_scale("date_effects.tsv",paths[[v]]),mark==assay)
  d <- subset(shares,version==v)
  values <- vapply(seq_len(nrow(d)),function(i) date[[d$field[i]]][match(d$date[i],date$date)],numeric(1))
  raw[[v]] <- part4(paste(v,"dated shares"),d$share,values,1e-10,sign_test=TRUE)
}

# The archived independent script used two specific rounded offsets.
# Compare all its unrounded means and transformed values before display.
scenarios <- subset(read_scale("class_scenarios.tsv"),version=="historical")
expected <- read_target("class_effects.tsv",capture_math)
use <- subset(scenarios,scenario %in% expected$scenario)
checks$scenarios <- compare_sheet(use[names(expected)],expected,"35 scenario effects",c("field","scenario"),
                    atol=1e-10,rtol=1e-10,signed=c("share","total","break_even"))
display <- readLines(file.path(validation,"logs/recompute_numbers.log"))
raw$log <- part4("recovered source log",readLines(file.path(capture_math,"recompute.log")),display[2:(length(display)-1L)])
per_date <- subset(read_scale("by_date.tsv"),version=="historical")
digits <- function(s) as.numeric(regmatches(s,gregexpr("[-+]?[0-9]+([.][0-9]+)?",s))[[1]])
date_log <- grep("^   20[0-9][0-9]-",display,value=TRUE)
stopifnot(length(date_log)==4L)
for (s in date_log) {
  when <- substr(s,4,13)
  z <- subset(per_date,date==when)
  index <- c("active lab_printed","me3_only lab_printed","me3_only rle","quiet rle","ov_down rle")
  values <- z$total[match(index,paste(z$field,z$scale))]
  v <- append(values,scales$rle[match(when,scales$date)],after=2L)
  raw[[when]] <- part4(paste(when,"reported block"),round(v,3),digits(sub("^.*?: ","",s,perl=TRUE)))
}
invariant <- read_scale("scale_invariance.tsv")
raw$invariance <- part4("domain or active relative to quiet",invariant$contrast,invariant$direct,
                    1e-12,sign_test=TRUE)
effect <- subset(read_scale("track_comparison.tsv"),version=="historical")
y <- subset(read_target("date_effects.tsv",trace),scale=="lab_rnorm")
field <- c(ov_up="ub_up",ov_down="ub_down",active="active",quiet="quiet",me3_only="me3_only")
raw$track <- part4("all laboratory signal contrasts",effect$plotted,
     vapply(seq_len(nrow(effect)),function(i) y[[field[[effect$field[i]]]]][match(effect$date[i],y$date)],numeric(1)),
     1e-10,sign_test=TRUE)

# All conversions and assumptions in the secondary numerical log.
ratio <- read_scale("ratio_units.tsv")
r <- subset(ratio,source=="E. coli, rounded")
raw$interval <- part4("rounded E. coli limits and center",round(r$log2[c(1,3,2)],3),digits(display[11])[c(4,5,7)])
r <- subset(ratio,source=="hypothetical blot")
raw$blot <- part4("blot interval",round(r$log2,3),tail(digits(display[12]),2))
r <- subset(ratio,source=="reported lab offset")
raw$total <- part4("percentage and ratio",c(round(r$ratio,4),round(-r$percent_change,1)),tail(digits(display[13]),2))
r <- subset(ratio,source=="ESC example")
raw$esc <- part4("1.5, 2 and 3 fold examples",round(r$log2,3),digits(display[14])[c(3,4,6)])
mix <- read_scale("epitope_to_total.tsv")
for (i in 1:3) {
  printed <- digits(display[15+i])
  part <- subset(mix,F==printed[1])
  tag <- paste("background",printed[1])
  raw[[tag]] <- part4(tag,as.vector(t(as.matrix(transform(part,x=round(x,3))[c("b","x")]))),printed[-1])
}
limits <- subset(read_scale("background_boundary.tsv"),version=="historical")
for (i in 1:2) raw[[paste("boundary",i)]] <- part4(paste("background boundary",i),
      round(as.numeric(limits[i,c("F","share","x_needed","largest_b")]),3),digits(display[18+i]))
# At every boundary the affected class should lose exactly zero on this scale.
all_limits <- read_scale("background_boundary.tsv")
zero <- with(all_limits,share+log2(F*(1-largest_b)+largest_b))
raw$zero <- part4("class boundary residual",zero,rep(0,nrow(all_limits)),1e-12)
model <- read_scale("model_terms.tsv")
raw$control <- part4("signal plus background at baseline",model$observed_control,model$target_control+model$b*model$background_shape,1e-12)
raw$expected <- part4("per genome decomposition",model$per_genome,model$F*model$e*model$target_control+model$b*model$background_shape,1e-12)
raw$depth <- part4("library totals cancel",model$depth_scale,
               model$per_genome/(model$e*model$F*(1-model$b)+model$b),1e-12)

# Compare the reported solution with its documented brentq_expanding
# default stopping criterion and a tightly converged scipy solution.
power <- read_scale("paired_precision.tsv")
historical <- read_target("paired.tsv",capture_math)
raw$converged <- part4("converged effect size",power$d[1],historical$converged,1e-8)
raw$original <- part4("original solver stopping tolerance",power$d[1],historical$effect,1e-5)
raw$target <- part4("power at solution",power$implied_power,power$requested,1e-8)
z <- read_scale("required_pair_sd.tsv","28_spike/tables/precision")
raw$unit <- part4("28w and 94n pair precision",power$difference_sd,z$exact_sd,1e-10)
raw$per_reaction <- part4("per-reaction requirement",power$reaction_sd,z$exact_sd/sqrt(2),1e-10)
y <- subset(read_target("replicate_duplicates.tsv",spike),mark=="H2AK119ub" & grepl("SD",quantity))
raw$observed <- part4("observed duplicate SD",unique(power$observed_sd),y$value,1e-10)
for (i in 1:2) raw[[paste("power",i)]] <- part4(paste("power display",i),
    c(round(power$effect[i],4),round(power$difference_sd[i],3),round(power$reaction_sd[i],3)),
    tail(digits(display[26+i]),3))
raw$standard <- part4("standardized display",round(power$d[1],3),tail(digits(display[29]),1))
scale_summary(checks,"06_10")
scale_summary(raw,"06_10_details")
