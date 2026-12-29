# 61_state_mixture/section_61m_joint_markers.R
# Could a richer set of normal states fit all six target groups and the distant markers?
# Unit: one marker or target log2 response, under one common mixture per genotype.
# Inputs: 42a grouped peak counts, 61a,d elements and panels, 61i model inputs.
# Outputs: 61_state_mixture/tables/{postnatal_extra*,joint*,joint_mature_limits.tsv.gz}.
# Working directory: research/R
# Rscript 61_state_mixture/section_61m_joint_markers.R

source("shared/precision.R")
source("61_state_mixture/states.R")
source("61_state_mixture/site_panels.R")
source("61_state_mixture/library_effects.R")
source("61_state_mixture/state_model.R")
source("61_state_mixture/state_lp.R")
source("61_state_mixture/postnatal_states.R")
out <- "61_state_mixture/tables"
inputs <- readRDS(file.path(out,"model_inputs.rds"))
panels <- readRDS(file.path(out,"panels.rds"))
states <- read.delim(file.path(out,"states.tsv"))
samples <- as.data.frame(readRDS("42_lineage/tables/samples.rds"))
counts <- readRDS("42_lineage/tables/counts.rds")
elements <- readRDS(file.path(out,"elements.rds"))
data.table::setDTthreads(1L)

# 1. Inspect newly eligible cells and the remaining exclusions before
# forming alternate postnatal profiles. The mature and P14 quarters stay fixed.
extras <- additional_states(samples,states)
excluded <- subset(samples,Dev_stage %in% c("P0","P04","P07","P14") &
                     !key_id %in% c(states$key_id,extras$key_id))
print(with(extras,table(Dev_stage,earlier)))
print(head(excluded[c("key_id","Dev_stage","n")]))
selector <- panel_selector(panels,nrow(elements))
profiles <- setNames(lapply(series,extra_signal,extras=extras,counts=counts,elements=elements,
                            panels=panels,selector=selector),series)
write_precise(extras,file.path(out,"postnatal_extra_states.tsv"))
write_precise(do.call(rbind,profiles),file.path(out,"postnatal_extra_profiles.tsv.gz"))

# 2. First compare a fit on the six individual target groups to one
# that also has to explain every selected distant marker.
settings <- do.call(rbind,lapply(series,joint_settings))
summary <- witnesses <- limits <- list()
for (i in seq_len(nrow(settings))) {
  spec <- settings[i,]
  rownames(spec) <- NULL
  combination <- augment_profiles(inputs,profiles,spec,spec$classes)
  d <- combination$d
  classes <- combination$classes
  groups <- joint_classes(classes)
  full <- spec$mode=="main" && spec$split=="11" && spec$assay=="end"
  target <- rownames(d) %in% primary_targets[1:6]
  marker <- d$kind!="target"
  choices <- list(six=target,joint=target | marker)
  if (full) choices$marker <- marker
  rules <- if (full) c("point","marginal","simultaneous") else "simultaneous"
  cat(i,"of",nrow(settings),spec$train,spec$classes,spec$origin,length(classes),"components\n")
  for (scope in names(choices)) for (rule in rules) {
    observed <- d[choices[[scope]],]
    model <- marker_model(observed,classes,rule=rule)
    model$restrictions <- joint_constraints(model,spec$origin,groups)
    solution <- minimum_slack(model)
    p <- separate_mixtures(solution$weights)
    c0 <- p$control
    m0 <- p$mutant/sum(p$mutant)
    meta <- data.frame(spec,scope=scope,rule=rule)
    k <- length(summary)+1L
    summary[[k]] <- data.frame(meta,n_states=length(classes),n_obs=nrow(observed),extra=solution$error,
      scale=sum(p$mutant),c_early=sum(groups$earlier*c0),m_early=sum(groups$earlier*m0),
      c_adult=sum(groups$mature*c0),m_adult=sum(groups$mature*m0),active_marker(model,solution))
    present <- c0!=0 | m0!=0
    witnesses[[k]] <- data.frame(meta,state=classes[present],ctrl=c0[present],mut=m0[present],
                                 scale=sum(p$mutant),row.names=NULL)

    # 3. Among the feasible sets, how much mature signal could remain?
    # Preserve failure rows explicitly when the minimum slack exceeds the pad.
    if (full && scope!="marker" && spec$origin=="free" && rule!="point") {
      for (pad in c(0,.05,.15)) {
        ok <- solution$error<=pad
        best <- if (ok) mature_maxima(model,groups$mature,pad) else c(ctrl=NA_real_,mut=NA_real_)
        limits[[length(limits)+1L]] <- data.frame(meta,slack=pad,ok=ok,t(best))
      }
    }
  }
}
summary <- do.call(rbind,summary)
print(subset(summary,mode=="main" & split=="11" & assay=="end" & train=="F" & rule=="simultaneous" &
             origin=="free",select=c(classes,scope,n_states,n_obs,extra)))
write_precise(summary,file.path(out,"joint.tsv.gz"))
write_precise(do.call(rbind,witnesses),file.path(out,"joint_weights.tsv.gz"))
write_precise(do.call(rbind,limits),file.path(out,"joint_mature_limits.tsv.gz"))
cat(nrow(summary),"joint and separate tests saved to",out,"\n")
