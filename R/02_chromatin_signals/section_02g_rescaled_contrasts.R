# 02_chromatin_signals/section_02g_rescaled_contrasts.R
# Which changes come from antibody grouping and which from recalibrating signal?
# Unit: a within-library contrast at the original 41g or 42e/g reference sites.
# Inputs: 02e scores and fixed-scale effects, 02f window measurements, 41–42 group IDs.
# Outputs: 02_chromatin_signals/identity/rescaled/{scores.rds,development.tsv.gz,
# consequences.tsv.gz,summary.tsv}. Working directory: research/R
# Rscript 02_chromatin_signals/section_02g_rescaled_contrasts.R

suppressPackageStartupMessages(library(dplyr))
source("shared/identity_effects.R")
source("shared/precision.R")
folder <- "02_chromatin_signals/identity"
out <- file.path(folder,"rescaled")
atlas <- "42_lineage/tables"
data.table::setDTthreads(1L)
sets <- lapply(c("frank","zic"),function(panel)
           readRDS(file.path("41_development/tables",panel,"sets.rds")))
names(sets) <- c("frank","zic")
sites <- readRDS(file.path(atlas,"anchors.rds"))
distance <- data.table::fread(file.path(atlas,"distance_check.tsv.gz"),data.table=FALSE)
states <- readRDS(file.path(atlas,"state_sets.rds"))
windows <- readRDS(file.path(out,"windows.rds"))
baseline <- readRDS(file.path(folder,"scores.rds"))
prior <- read.delim(file.path(folder,"development.tsv.gz"))
files <- read.delim(file.path(out,"window_changes.tsv"))
keys <- c("panel","subset","first","second","window","n1","n0","method","mark","age")
tracks <- list(recorded=primary_tracks(),exchange=read.delim(file.path(folder,"exchange.tsv")),
               exclude=read.delim(file.path(folder,"exclude.tsv")))

# 1. Hold all genomic groups fixed. Some scores are differences of
# ranks or logged values, so scaling cannot always cancel in a ratio.
score_activity <- function(panel,measure) {
  data <- baseline[[panel]]$key
  y <- lapply(split(which(windows$panel==panel),windows$window[windows$panel==panel]),
              function(at) measure[at])
  rank <- rank(y$near)/length(y$near)
  logged <- log2(y$near+.25)
  vapply(seq_len(nrow(data)),function(j) {
    pair <- sets[[panel]][[data$subset[j]]]
    a <- pair$late
    b <- pair$early
    z <- y[[data$window[j]]]
    stopifnot(length(a)==data$n1[j],length(b)==data$n0[j])
    switch(data$method[j],log2_ratio=log2(mean(z[a])/mean(z[b])),
             rank_pp=100*(mean(rank[a])-mean(rank[b])),mean_log=mean(logged[a])-mean(logged[b]))
  },0)
}
# 2. Compute the lineage state, distal background and annular background
# summaries once per physical track. Keep the distance definition visible.
score_lineage <- function(measure) {
  window <- function(name) measure[windows$panel=="lineage" & windows$window==name]
  signal <- window("near")
  rank <- rank(signal)*100/length(signal)
  flank <- (20001*window("regional")-4001*window("local"))/16000
  summarize <- function(i) c(mean=mean(signal[i]),background=mean(flank[i]),rank=mean(rank[i]))
  means <- lapply(states,function(set) lapply(c(set,list(all_distal=which(sites$primary))),summarize))
  data <- baseline$lineage$key
  profiles <- vapply(seq_len(nrow(data)),function(j) {
    summary <- means[[data$subset[j]]]
    a <- summary[[data$first[j]]]
    b <- summary[[data$second[j]]]
    switch(data$method[j],ratio=log2(a[1]/b[1]),rank=a[3]-b[3],
         local_enrichment=log2((a[1]/a[2])/(b[1]/b[2])))
  },0)
  mask <- baseline$distance$key
  alternatives <- vapply(seq_len(nrow(mask)),function(j) {
    keep <- distance[[mask$subset[j]]]
    a <- which(keep & sites$ref_type==mask$first[j])
    b <- which(keep & sites$ref_type==mask$second[j])
    log2(mean(signal[a])/mean(signal[b]))
  },0)
  list(lineage=profiles,distance=alternatives)
}

# 3. Replace only heights that changed under that assignment. The
# recorded version is recomputed to test the complete measurement path.
results <- inputs <- list()
for (version in names(tracks)) {
  ids <- files$track[files$version==version]
  values <- lapply(baseline,"[[","values")
  for (id in ids) {
    m <- readRDS(file.path(out,paste0(id,".rds")))[,version]
    for (panel in names(sets)) values[[panel]][id, ] <- score_activity(panel,m)
    grouped <- score_lineage(m)
    for (panel in names(grouped)) values[[panel]][id, ] <- grouped[[panel]]
    cat(version,id,"remeasured\n")
  }
  design <- filter(tracks[[version]],role=="primary",mark %in% c("zac","zub"),stage %in% c("early","adult"))
  inputs[[version]] <- lapply(values,function(y) y[design$track, ,drop=FALSE])
  results[[version]] <- bind_rows(lapply(names(baseline),function(panel) {
    fit <- identity_track_effects(inputs[[version]][[panel]],design)
    header <- baseline[[panel]]$key
    bind_cols(header[rep(seq_len(nrow(header)),length.out=nrow(fit)), ],fit)
  }))
}
measured <- bind_rows(results,.id="version")
saveRDS(inputs,file.path(out,"scores.rds"))
write_precise(measured,file.path(out,"development.tsv.gz"))

# 4. Separate the effect of a label change at fixed heights from the
# additional effect of repeating the percentile calculation and rounding.
recorded <- filter(prior,version=="recorded") %>% select(all_of(keys),recorded=delta)
fixed <- select(prior,version,all_of(keys),fixed=delta,lo_fixed=lo,hi_fixed=hi,p_fixed=p_perm)
changes <- measured %>% inner_join(fixed,by=c("version",keys),relationship="one-to-one") %>%
       inner_join(recorded,by=keys,relationship="many-to-one") %>%
       mutate(label_shift=fixed-recorded,scale_shift=delta-fixed,total_shift=delta-recorded,
              sign_change=sign(delta)!=sign(fixed),
              interval_change=(lo>0)!=(lo_fixed>0) | (hi<0)!=(hi_fixed<0),
              permutation_change=(p_perm<.05)!=(p_fixed<.05))
stopifnot(nrow(changes)==nrow(prior),max(abs(changes$scale_shift[changes$version=="recorded"]))<1e-11)
summary <- changes %>% group_by(version,panel,mark,age) %>%
         summarise(comparisons=n(),sign_changes=sum(sign_change),interval_changes=sum(interval_change),
              permutation_changes=sum(permutation_change,na.rm=TRUE),.groups="drop")
print(filter(summary,age=="early",version!="recorded"))
print(changes %>% filter(age=="early",panel=="lineage",subset=="primary",method=="ratio",
       first=="GC_mature_P63",second=="GC_mature_P14") %>% select(version,mark,recorded,fixed,delta,lo,hi))
write_precise(changes,file.path(out,"consequences.tsv.gz"))
write_precise(summary,file.path(out,"summary.tsv"))
cat("Saved repeated-scaling sensitivities in",out,"\n")
