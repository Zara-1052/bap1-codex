# Validate 02d assignments against the three actual manifests. Recheck
# fixed and recalibrated estimates directly from the track memberships
# using count-based cross-checks of quantiles and an analytical mean ratio.
# Only sums over positive signal permit relative 2e-12 differences.
library(data.table)
source("verification/chromatin/compare_tables.R")
out <- "24_offsets/tables"
origin <- "../reviews/opus_audit/offset_marks"
ref <- file.path(origin,"results")
check <- file.path(origin,"verify/results")
logs <- file.path(origin,"logs")
audit <- file.path(origin,"verify/logs")
read_results <- function(path,...,chars=character()) {
  x <- fread(file.path(path,...),na.strings=c("","NA"),colClasses=if(length(chars)) list(character=chars) else NULL,
             check.names=FALSE,integer64="double")
  for (k in names(x)[vapply(x,is.character,TRUE)]) {
    set(x,i=which(x[[k]]==""),j=k,value=NA_character_)
  }
  x
}

d <- file.path(out,"identity")
assignments <- read_results(d,"assignments.tsv")
tracks <- read_results(d,"repeat_tracks.tsv")
effects <- read_results(d,"repeat_offsets.tsv")
sensitivity <- read_results(d,"fixed_scale.tsv")
targets <- c("early_zac","early_zub")
full <- rbindlist(lapply(targets,function(id)read_results(file.path(ref,"sets"),paste0(id,".tsv"))))
summary <- read_results(ref,"summary_by_set.tsv")
recorded <- tracks[version=="recorded"]
stopifnot(all(recorded$different==0),all(recorded$max_delta==0),all(tracks$changed_zero==0))
cat("Every original height in",sum(recorded$checked),"bins matched exactly\n")
for (version_id in c("recorded","exchange","exclude")) {
  file <- if (version_id=="recorded") "02_chromatin_signals/tables/chromatin_tracks.tsv" else
      file.path("02_chromatin_signals/identity",paste0(version_id,".tsv"))
  manifest <- fread(file)[stage=="early" & mark %in% c("zac","zub")]
  member <- tracks[version==version_id]
  expected <- manifest[match(member$track,track)]
  stopifnot(!anyDuplicated(member$track),setequal(member$track,manifest$track),
            all(member$condition==expected$condition),all(member$mark==expected$mark))
  for (k in c("zac","zub")) {
    y <- member[mark==k]
    masses <- lapply(c("base","plotted"),function(layer_id) {
      q <- full[which==layer_id]
      q[match(y$track,track)]
    })
    if (version_id=="recorded")
      stopifnot(all(y$input_p99==masses[[1L]]$p99_lab_rule),
                all(y$fixed_p99==masses[[2L]]$p99_lab_rule),
                all(y$n_bins==masses[[1L]]$n_bins_kept),all(y$plotted_bins==masses[[2L]]$n_bins_kept),
                all(abs(y$T_nonN/masses[[2L]]$T_nonN-1)<2e-12),
                all(abs(y$T_auto/masses[[2L]]$T_auto-1)<2e-12),
                all(abs(y$T_read_nomask/masses[[2L]]$T_read_nomask-1)<2e-12))
    stopifnot(all(abs(y$input_total/masses[[1L]]$T_read-1)<2e-12),
              all(abs(y$fixed_total/masses[[2L]]$T_read-1)<2e-12))
    for (index in 1:2) {
      level <- c("base","plotted")[index]
      z <- sensitivity[version==version_id & mark==k & layer==level]
      v <- masses[[index]]$T_read
      check_value <- log2(mean(v[y$condition=="mut"])/mean(v[y$condition=="ctrl"]))
      stopifnot(abs(z$readable-check_value)<1e-12,nrow(z)==1L)
    }
    check <- effects[version==version_id & mark==k]
    stopifnot(abs(check$fixed-check_value)<1e-12,nrow(check)==1L)
    if (version_id=="recorded")
      stopifnot(abs(check$fixed-summary[set_id==paste0("early_",k),offset_pooled])<1e-12,
                abs(check$fixed-check$repeated)<1e-12)
  }
}
# Verify quantile ranks directly from the compressed frequency table.
# A 99th percentile equal to an input height should bracket the type-7
# rank. The re-formed sets here all have this property.
files <- list.files(file.path(d,"bins"),full.names=TRUE)
bins <- rbindlist(lapply(files,function(f)readRDS(f)$heights))
for (i in seq_len(nrow(tracks))) {
  line <- tracks[i]
  h <- bins[track==line$track]
  right <- sum(h$unmasked[h$input>line$input_p99])
  equal <- sum(h$unmasked[h$input==line$input_p99])
  q <- .01*(line$n_bins-1)
  stopifnot(right<=floor(q),right+equal>ceiling(q))
  shown <- round(h$input/line$factor,2L)
  # A CDF check excludes any unexpected change of ranking at the target.
  stopifnot(sum(h$unmasked[shown>round(line$target,2L)])<=floor(q))
}
# The downstream review's only affected numerical rows concern the
# two early marks. No other age-specific label changed.
results <- read_results(d,"downstream_offsets.tsv")
expected <- read_results("24_consumers/tables","offsets_by_mark.tsv")
key <- c("stage","mark","role","pairkey")
for (mode in c("recorded","exchange","exclude")) {
  y <- results[version==mode,!"version"]
  keep <- function(x) if (mode=="recorded") x else x[!(stage=="early" & mark %in% c("zac","zub"))]
  compare_tables(paste0("24za_consumers_",mode),keep(y),keep(expected),key,"offset_log2",atol=1e-12)
  same <- y[stage=="early" & pairkey=="ALL_pooled" & mark %in% c("zac","zub")]
  direct <- sensitivity[version==mode & layer=="plotted"]
  stopifnot(all(abs(same$offset_log2-direct$auto[match(same$mark,direct$mark)])<1e-12))
}
print(effects)
cat("All fixed and re-estimated assignments, first-control reconstruction and quantile checks passed\n")

