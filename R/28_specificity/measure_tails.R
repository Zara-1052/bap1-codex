# 28_specificity/measure_tails.R
# Carry one peak population and one quiet definition through all
# reported comparisons. Keep each alternative's ordered row IDs so
# a selected tail or band can be decoded without rerunning a draw.

tail_summary <- function(data,w,dates,ref,global,trace=FALSE) {
  raw <- holdout(data,w,dates,"raw",global=global,keep_sites=trace)
  adjusted <- holdout(data,w,dates,"z",global=global,keep_sites=trace)
  rows <- rbind(raw$rows,adjusted$rows)
  list(summary=rows,agreement=date_covariance(data,w,dates),
       positions=c(raw$members,adjusted$members))
}
supported_table <- function(data,dates,ref) {
  if (!startsWith(ref,"local")) return(rep(TRUE,nrow(data)))
  complete.cases(offset_matrix(data,dates,ref))
}
reference_table <- function(null_dir,universe,reference,kind) {
  field <- if (kind=="binomial") reference else if (reference=="q0") "q0" else "q01"
  readRDS(file.path(null_dir,paste(universe,field,paste0(kind,".rds"),sep="_")))
}

# Match mean total abundance T at the peak's deciles. The same-width
# alternative and within-peak binomial control use uniform weights.
measure_tails <- function(data,universe,tag,candidates,dates,ref,global,trace=FALSE) {
  selected <- data[candidates]
  p <- region_scores(selected,dates,ref)
  site <- tail_summary(p,rep(1,nrow(selected)),dates,ref,global,trace)
  label <- cbind(tag,ref=ref,null="peaks",weighting="none")
  if(global) label[,draw:="-"]
  summaries <- list(cbind(label,site$summary))
  agreement <- list(cbind(label,site$agreement))
  memberships <- list(peaks=list(rows=which(candidates),tail=site$positions))
  bands <- thresholds <- stats <- list()
  nulls <- list(peaks=selected)
  for (kind in names(universe)) {
    all <- universe[[kind]]
    use <- candidates[all$peak+1L] & all$T>=tag$tmin & supported_table(all,dates,ref)
    if (global && tag$cre=="cre_excluded") use <- use & !all$cre
    ix <- which(use)
    stats[[kind]] <- cbind(tag,ref=ref,null=kind,n=nrow(all),n_pass=length(ix),supported=length(ix)>=200L)
    if (length(ix)<200L) next
    if (kind!="binomial") nulls[[kind]] <- all[ix]
    locations <- list(pooled=ix)
    if (global && kind=="primary" && tag$universe=="me3" && tag$tmin==10 &&
         tag$cre=="cre_excluded") {
      draws <- sort(unique(all$draw[ix]))
      for (draw in draws) locations[[paste0("draw",draw)]] <- ix[all$draw[ix]==draw]
    }
    for (group in names(locations)) {
      rows <- locations[[group]]
      n <- region_scores(all[rows],dates,ref)
      description <- cbind(tag,ref=ref,null=kind)
      if (global) description[,draw:=group]
      weights <- list(unweighted=rep(1,length(rows)))
      if (kind=="primary") weights$Tmatched <- match_depth(p$abundance,n$abundance)$weights
      id <- paste(kind,group)
      members <- list(rows=rows)
      for (rule in names(weights)) {
        signal <- tail_summary(n,weights[[rule]],dates,ref,global,trace)
        key <- cbind(description,weighting=rule)
        summaries[[length(summaries)+1L]] <- cbind(key,signal$summary)
        agreement[[length(agreement)+1L]] <- cbind(key,signal$agreement)
        if(trace) members[[rule]] <- signal$positions
      }
      # The first release classified peaks only against the primary
      # quiet reference. The later one also compared the two controls.
      if (kind=="primary" || !global) {
        w <- if (kind=="primary") weights$Tmatched else weights$unweighted
        matched <- replicated_calls(p,n,w,dates,global)
        band_key <- cbind(tag,ref=ref)
        if(global) band_key[,draw:=group] else band_key[,band:=kind]
        bands[[id]] <- cbind(band_key,matched$rows)
        thresholds[[id]] <- cbind(band_key,matched$cutoffs)
        members$band <- matched$positions
      }
      memberships[[id]] <- members
    }
  }
  density <- NULL
  if (!global && tag$tmin==10 && tag$cre=="cre_excluded") {
    labels <- tag[,.(universe,subset,tmin)]
    estimated <- density_comparison(nulls,dates,ref)
    density <- cbind(labels,ref=ref,estimated$rows)
    memberships$density <- estimated$assignments
  }
  list(tails=rbindlist(summaries,use.names=TRUE),crosspair=rbindlist(agreement,use.names=TRUE),
       bands=rbindlist(bands,use.names=TRUE),thresholds=rbindlist(thresholds,use.names=TRUE),
       size=rbindlist(stats,use.names=TRUE),membership=memberships,density=density)
}
