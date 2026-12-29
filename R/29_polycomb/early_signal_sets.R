# 29_polycomb/early_signal_sets.R
# Preserve the original assignments and both unresolved interpretations.
# A fixed-height alternative allows the two labels to change without
# recalibration. The rescaled version repeats the laboratory p99 step.
identity_dir <- "29_polycomb/tables/identity"
assignments <- fread("02_chromatin_signals/identity/assignments.tsv")
changed_ids <- fread(file.path(identity_dir,"changed_windows.tsv"))[version!="recorded"]
fixed_versions <- c("exchange","exclude")
early_versions <- c(fixed_versions,paste0(fixed_versions,"_rescaled"))
early_keys <- assignments$track

# Keep the sixteen samples in recorded order throughout. When a library
# moves, its signal stays under the same immutable track key. Only the
# mark used to choose columns for the average changes.
assigned_means <- function(x,version) {
  values <- list()
  for (mark in c("zac","zub")) {
    group <- assignments[[version]]
    control <- early_keys[which(assignments$condition=="ctrl" & group==mark)]
    mutant <- early_keys[which(assignments$condition=="mut" & group==mark)]
    stopifnot(length(control)==4L,length(mutant)==if (version=="exclude") 3L else 4L)
    signal <- histone_summary(x,mark,control,mutant)
    setnames(signal,paste0("e_",mark,"_",names(signal)))
    values[[mark]] <- signal
  }
  cbind(values$zac,values$zub)
}

# Here x contains unmodified measurements for all libraries and
# recalibrated columns named 'exchange_ID' or 'exclude_ID'.
identity_comparison <- function(x,recorded,key) {
  baseline <- assigned_means(x,"recorded")
  stopifnot(all(c("e_zac_c","e_zac_d","e_zub_c","e_zub_d") %in% names(recorded)))
  for (field in intersect(names(baseline),names(recorded))) {
    a <- baseline[[field]]
    b <- recorded[[field]]
    bad <- which(xor(is.na(a),is.na(b)) | a!=b)
    if (length(bad)) stop(key," signal mismatch in ",field," at row ",bad[1])
  }
  options <- changes <- list()
  for (version in early_versions) {
    label <- sub("_rescaled$","",version)
    heights <- copy(x[,early_keys,with=FALSE])
    if (endsWith(version,"_rescaled")) {
      for (id in changed_ids[version==label,track]) heights[,(id):=x[[paste0(label,"_",id)]]]
    }
    alternative <- assigned_means(heights,label)
    options[[version]] <- alternative
    changes[[version]] <- rbindlist(lapply(names(baseline),function(field) {
      delta <- alternative[[field]]-baseline[[field]]
      data.table(panel=key,version=version,field=field,n=length(delta),missing=sum(is.na(delta)),
         changed=sum(delta!=0,na.rm=TRUE),mean_change=mean(delta,na.rm=TRUE),
         largest=max(abs(delta),na.rm=TRUE),
         sign_changes=sum(sign(alternative[[field]])!=sign(baseline[[field]]),na.rm=TRUE))
    }))
  }
  list(options=options,changes=rbindlist(changes))
}
