source("verification/chromatin/discussion/check_display.R")

src <- "../reviews/opus_audit/chromhmm/results/state_genotype_scale.tsv"
x <- fresh("states")
y <- read_source(src)[mark=="H2AK119ub" & state %in% x$state]
# Original state results were written at four decimal places.
r <- x[,.(state,region,n_ctrl,n_mut,lab_pooled=percentile,depth_pooled=equal_total,
          n_dates=dates,depth_dated=date_mean,depth_dated_min=minimum,
          depth_dated_max=maximum,depth_dates_negative=negative)]
compare_printed("97c05_states",r,y[,names(r),with=FALSE],c("state","region"),"%.4f",
       quantities=c("lab_pooled","depth_pooled","depth_dated","depth_dated_min","depth_dated_max"))
s <- x[id=="S3" & region=="segments"]
w <- x[id=="S3" & region=="deeptools_windows"]
a <- x[id=="S12" & region=="segments"]
p <- "states.tsv"
width <- fresh("state_support")[id=="S3",upstream/1000]
stopifnot(s$n_ctrl==s$n_mut)
records <- list(
  claim("N136","segments lab","−0.222",s$percentile,3,p),
  claim("N136","percent loss","14%",-s$percentile_percent,0,p,"percent"),
  claim("N137","segments equal total","+0.021",s$equal_total,3,p),
  claim("N139","heatmap radius","5",width,-1,"state_support.tsv","kb"),
  claim("N139","heatmap negative dates","zero",w$negative,-1,p,"dates",target=0),
  claim("N139","heatmap dates","four",w$dates,-1,p,"dates",target=4),
  claim("A27","state 3 depth","+0.02",s$equal_total,2,p),
  claim("A27","state 3 lab","−0.22",s$percentile,2,p),
  claim("S20","bivalent segment libraries per genotype","six",s$n_ctrl,-1,p,"libraries",target=6),
  claim("S20","bivalent segment lab","−0.22",s$percentile,2,p),
  claim("S20","bivalent segment depth","+0.02",s$equal_total,2,p),
  claim("S20","enhancer segments lab","+0.17",a$percentile,2,p),
  claim("S20","enhancer segments depth","+0.42",a$equal_total,2,p),
  claim("S20n3","bivalent segment lab","−0.222",s$percentile,3,p),
  claim("S20n3","bivalent segment depth","+0.021",s$equal_total,3,p),
  claim("S20n3","declining segment dates","one",s$negative,-1,p,"dates",target=1),
  claim("S20n3","all segment dates","four",s$dates,-1,p,"dates",target=4),
  claim("S20n3","heatmap radius","5",width,-1,"state_support.tsv","kb"),
  claim("S20n3","bivalent heatmap lab","−0.22",w$percentile,2,p),
  claim("S20n3","bivalent heatmap depth","+0.03",w$equal_total,2,p))
save_checks("97c05",do.call(rbind,records))
