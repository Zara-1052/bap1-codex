# 29_specificity/normal_profiles.R
# Combine IPs, inputs and laboratory CUT&RUN profiles using the
# same window order. Input sharing is specific to each experiment.
source("29_specificity/reference_panels.R")
source("29_coding/block_measurements.R")
assays <- c(me3="H3K27me3",k36me3="H3K36me3",k36me2="H3K36me2",ac="H3K27ac",ub="H2AK119ub",ring="Ring1B")
releases <- c("P21","both","all")
profile_name <- function(stage,mark,mode) paste(stage,mark,mode,sep="_")
normal_groups <- function(d,signals,active) {
  quiet <- d$quiet
  lab <- rowMeans(signals$ctrl_H3K27me3_CUT[,1:2])
  public <- rowMeans(signals$P21_H3K27me3_IP[,1:2])
  high <- function(y,p) quantile(y[quiet],p,names=FALSE)
  matched <- quiet & lab>high(lab,.75) & public>high(public,.75)
  sets <- data.table(quiet,wt_high=quiet & lab>=high(lab,.9),wt_low=quiet & lab<=high(lab,.1),
               p21_high=quiet & public>=high(public,.9),p21_low=quiet & public<=high(public,.1),
               both_upper_quartile=matched,expressed_5=d$active5prime,expressed_3=d$active3prime)
  for (label in c("both","new_only","ring_only","other")) {
    include <- active[tag==label,landmark]
    sets[,(label):=d$landmark %in% include & d$clean]
  }
  sets
}
# Identify the public and laboratory profiles present in each
# historical release. Older releases use the same base catalog.
release_ids <- function(metadata,release) {
  if (release=="all") return(metadata)
  metadata[study!="laas" | (mark=="H3K36me3" & (release=="both" | cohort=="P21"))]
}
