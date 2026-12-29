# 56_mixtures/class_differences.R
# Recover each outcome in a 20-row table under one control screen.
# The omission rows use the same omitted chromosome for every term.
source("56_mixtures/mature_classes.R")
profile_table <- function() data.table::fread(file.path(mixture_folder,"atlas_profiles.tsv.gz"),
                data.table=FALSE,na.strings="NA",nThread=1L,colClasses=c(population="character",split="character"))
one_reference <- function(data) {
  outcomes <- split(data,data$outcome)
  stopifnot(all(vapply(outcomes,function(x) setequal(x$omit,0:19),TRUE)))
  get <- function(name,field="mean_T") {
    d <- outcomes[[name]]
    z <- d[[field]][order(d$omit)]
    stopifnot(length(z)==20,all(is.finite(z)))
    z
  }
  delta <- (get("mut_F")+get("mut_M"))/2-(get("ctrl_F")+get("ctrl_M"))/2
  estimates <- list(delta_T=delta)
  for (name in names(outcomes)) {
    terms <- if (name %in% adult_levels) "mean_T" else profile_terms
    for (term in terms) estimates[[paste(name,term,sep="_")]] <- get(name,term)
  }
  category <- data$category[1]
  for (term in profile_terms) {
    if (category!="Granule" && all(c(category,"Granule") %in% names(outcomes)))
      estimates[[paste0("minus_granule_",term)]] <- get(category,term)-get("Granule",term)
    estimates[[paste0("age_change_",term)]] <- get("age79",term)-get("age7",term)
  }
  do.call(cbind,estimates)
}
profile_intervals <- function(data) {
  screens <- split(data,data$split)
  if (!setequal(names(screens),age_screens)) return(NULL)
  parts <- lapply(screens[age_screens],one_reference)
  stopifnot(all(vapply(parts,function(x) identical(colnames(x),colnames(parts[[1]])),TRUE)))
  bounds <- screen_interval(parts)
  tags <- data[1,profile_keys]
  rows <- data.frame(tags[rep(1,nrow(bounds)),],n_min=min(data$n),n_max=max(data$n),
              measurement=bounds$measure,bounds[,-1],row.names=NULL)
  average <- Reduce("+",parts)/4L
  keep <- grepl("(_A|_mean_T)$",colnames(average)) | colnames(average)=="delta_T"
  values <- t(average[,keep,drop=FALSE])
  colnames(values) <- paste0("omit",0:19)
  omitted <- data.frame(tags[rep(1,nrow(values)),],measurement=rownames(values),values,row.names=NULL)
  list(effects=rows,omissions=omitted)
}
