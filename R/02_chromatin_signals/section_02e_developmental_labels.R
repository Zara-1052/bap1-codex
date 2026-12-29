# 02_chromatin_signals/section_02e_developmental_labels.R
# Which developmental comparisons depend on two early H2A.Z antibody labels?
# Unit: a physical library's preference for one reference group over another.
# Inputs: 02d assignment alternatives, 41g site scores, 42e state means, 42g masks.
# Outputs: 02_chromatin_signals/identity/{scores.rds,development.tsv.gz,changes.tsv.gz,summary.tsv}
# Working directory: research/R
# Rscript 02_chromatin_signals/section_02e_developmental_labels.R

suppressPackageStartupMessages(library(dplyr))
source("shared/identity_effects.R")
source("shared/precision.R")
source("42_lineage/states.R")
identity_dir <- "02_chromatin_signals/identity"
frank <- "41_development/tables"
lineage_dir <- "42_lineage/tables"
data.table::setDTthreads(1L)
versions <- list(recorded=primary_tracks(),
             exchange=read.delim(file.path(identity_dir,"exchange.tsv")),
             exclude=read.delim(file.path(identity_dir,"exclude.tsv")))
rosters <- lapply(versions,function(track_list)
    filter(track_list,role=="primary",mark %in% c("zac","zub"),stage %in% c("early","adult")))
ids <- rosters$recorded$track
read_table <- function(root,file) data.table::fread(file.path(root,file),data.table=FALSE,na.strings="NA")

# 1. No normalized intensity or donor ID changes here. Reuse the
# per-track measurements in the recorded units, including rank probes.
# Store all scores in the original physical order and change only the
# grouping. The category called early is distinct from the P12 series.
measurements <- list()
for (panel in c("frank","zic")) {
  d <- read_table(frank,paste0(panel,"_tracks.tsv.gz"))
  d <- filter(d,track %in% ids)
  labels <- filter(d,track==ids[1]) %>%
    transmute(panel,subset,first="late",second="early",window,n1=n_late,n0=n_early,method)
  stopifnot(all(d$track==rep(ids,nrow(labels))))
  y <- matrix(d$value,nrow=length(ids),dimnames=list(ids,NULL))
  measurements[[panel]] <- list(key=labels,values=y)
}
print(measurements$frank$key[1:3, ])
print(head(measurements$frank$values[,1:3]))

# 2. Recover the ratios and differences from 42e. Keep the same
# denominator for all distal sites across the masking comparisons.
means <- read_table(lineage_dir,"chromatin_libraries.tsv.gz") %>% filter(track %in% ids)
sets <- readRDS(file.path(lineage_dir,"state_sets.rds"))
scores <- labels <- list()
for (name in names(sets)) {
  states <- names(sets[[name]])
  hypotheses <- bind_rows(pairs,data.frame(first=states,second="all_distal")) %>%
    filter(first %in% states,second %in% c(states,"all_distal"))
  group <- filter(means,subset==name)
  for (j in seq_len(nrow(hypotheses))) {
    pair <- hypotheses[j, ]
    a <- group[group$ref_type==pair$first, ]
    b <- group[group$ref_type==pair$second, ]
    stopifnot(identical(a$track,ids),identical(b$track,ids))
    values <- list(ratio=log2(a$mean/b$mean))
    if (name %in% c("primary","apart_from_frank")) {
      values$rank <- a$rank-b$rank
      values$local_enrichment <- log2((a$mean/a$distal_background)/(b$mean/b$distal_background))
    }
    scores[[length(scores)+1L]] <- do.call(cbind,values)
    labels[[length(labels)+1L]] <- data.frame(panel="lineage",subset=name,pair,window="near",
                                      n1=a$n[1],n0=b$n[1],method=names(values),row.names=NULL)
  }
}
y <- do.call(cbind,scores)
rownames(y) <- ids
measurements$lineage <- list(key=bind_rows(labels),values=y)

# 3. Repeat with the coding-only and all-gene distance masks from 42g.
distance <- read_table(lineage_dir,"distance_check.tsv.gz")
sites <- readRDS(file.path(lineage_dir,"anchors.rds"))
signal <- as.matrix(readRDS(file.path(lineage_dir,"near.rds"))[ids])
stopifnot(all(sites$chrom==distance$chrom),all(sites$center==distance$center))
labels <- scores <- list()
for (mask in c("primary","strict")) for (i in seq_len(nrow(transitions))) {
  pair <- transitions[i, ]
  a <- which(distance[[mask]] & sites$ref_type==pair$first)
  b <- which(distance[[mask]] & sites$ref_type==pair$second)
  scores[[length(scores)+1L]] <- log2(colMeans(signal[a, ])/colMeans(signal[b, ]))
  labels[[length(labels)+1L]] <- data.frame(panel="distance",subset=mask,pair,window="near",
                                             n1=length(a),n0=length(b),method="ratio")
}
measurements$distance <- list(key=bind_rows(labels),values=do.call(cbind,scores))
saveRDS(measurements,file.path(identity_dir,"scores.rds"))

# 4. Use all 35 possible early allocations after dropping one mutant
# from a 4 + 4 set. Retain four controls. The exchange uses 70 allocations.
# Adult results are independent of this choice but enter both age contrasts.
fit_panel <- function(measurement,tracks) {
  y <- measurement$values[tracks$track, ,drop=FALSE]
  fit <- identity_track_effects(y,tracks)
  headers <- measurement$key[rep(seq_len(ncol(y)),length.out=nrow(fit)), ]
  bind_cols(headers,fit)
}
results <- bind_rows(lapply(rosters,function(tracks) {
  bind_rows(lapply(measurements,fit_panel,tracks=tracks))
}),.id="version")
keys <- c("panel","subset","first","second","window","n1","n0","method","mark","age")
baseline <- results %>% filter(version=="recorded") %>%
    select(all_of(keys),recorded=delta,lo_recorded=lo,hi_recorded=hi,p_recorded=p,perm_recorded=p_perm)
changes <- results %>% filter(version!="recorded") %>%
    left_join(baseline,by=keys,relationship="many-to-one") %>%
    mutate(difference=delta-recorded,sign_change=sign(delta)!=sign(recorded),
       interval_change=(lo>0)!=(lo_recorded>0) | (hi<0)!=(hi_recorded<0),
       permutation_change=(p_perm<.05)!=(perm_recorded<.05))
stopifnot(all(changes$difference[changes$age=="adult"]==0))
summary <- changes %>% group_by(version,panel,mark,age) %>%
  summarise(comparisons=n(),signs_changed=sum(sign_change),intervals_changed=sum(interval_change),
       permutation_changed=sum(permutation_change,na.rm=TRUE),.groups="drop")
print(filter(summary,age=="early"))
print(changes %>% filter(age=="early",panel=="lineage",subset=="primary",method=="ratio",
     first=="GC_mature_P63",second=="GC_mature_P14") %>%
     select(version,mark,recorded,delta,lo,hi,p_perm))
write_precise(results,file.path(identity_dir,"development.tsv.gz"))
write_precise(changes,file.path(identity_dir,"changes.tsv.gz"))
write_precise(summary,file.path(identity_dir,"summary.tsv"))
cat("Saved physical-library sensitivities in",identity_dir,"\n")
