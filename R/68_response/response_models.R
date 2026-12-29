# 68_response/response_models.R
# Model terms, sample assignments and the conditioning check for
# regressions of local departures from the measured window mean.
source("68_response/local_response.R")
response_file <- function(prefix,suffix) file.path(response_tables,paste0(prefix,"_",suffix))
read_response <- function(name) data.table::fread(file.path(response_tables,name),
                                  data.table=FALSE,na.strings="NA")
response_controls <- function(version,model) {
  sequence <- switch(version,primary=sequence_terms,strict=setdiff(sequence_terms,"extra_cg"),
                     exact=character(),stop("Unknown version ",version))
  screen <- c(state_terms[1:4],quadratic_terms[state_pairs[,2]<=4L])
  chemistry <- c(state_terms,quadratic_terms)
  switch(model,none=character(),sequence=sequence,screen=c(sequence,screen),
       chemistry=c(sequence,chemistry),quality=c(sequence,chemistry,quality_terms),
       opposite=c(sequence,screen,quality_terms),include_H=c(sequence,chemistry,quality_terms,"TET_H"),
       stop("Unknown model ",model))
}
# The two per-mouse alternatives use either the pooled endpoint
# covariates or the *other* animal's actual T and H, retaining quality.
predictor_sets <- function(version,model) {
  controls <- response_controls(version,model)
  sets <- list(mean=list(controls=controls,exposure=alignment))
  if (model=="quality" && version!="exact") {
    sets$shift <- list(controls=controls,exposure=negative)
    for (id in 2:3) {
      exposure <- paste0(alignment,id)
      other <- c(response_controls(version,"opposite"),paste0(c("T","H"),5L-id))
      sets[[paste0("CBM",id)]] <- list(controls=controls,exposure=exposure)
      sets[[paste0("opposite_CBM",id)]] <- list(controls=other,exposure=exposure)
    }
  }
  sets
}
# Return per-screen matrices for one class. Exact-word moments are
# full-sample only. In the other cases there is one block per chromosome.
panel_products <- function(input,version,group) {
  m <- input$index
  use <- m$group==group
  if ("version" %in% names(m)) use <- use & m$version==version
  exact <- version=="exact"
  sizes <- matrix(0,4,2,dimnames=list(age_screens,c("dyads","tiles")))
  products <- list()
  for (key in age_screens) {
    rows <- which(use & m$split==key)
    if (exact) stopifnot(length(rows)==1L) else stopifnot(identical(m$chrom[rows],autosomes))
    products[[key]] <- input$matrices[rows]
    sizes[key,] <- colSums(m[rows,c("dyads","tiles")])
  }
  support <- data.frame(version,group,dyads_min=min(sizes[,1]),dyads_max=max(sizes[,1]),
                 tiles_min=min(sizes[,2]),tiles_max=max(sizes[,2]))
  list(products=products,support=support)
}
with_omissions <- function(per_chromosome) {
  lapply(per_chromosome,function(rows) {
    if (length(rows)==1L) return(rows)
    total <- Reduce("+",rows)
    c(list(total),lapply(rows,function(x) total-x))
  })
}
# Normalize each system by its diagonal for conditioning, then
# divide by the same scale to return coefficients to measured units.
scaled_solve <- function(xx,xy) {
  sd <- sqrt(diag(xx))
  if (any(!is.finite(sd) | sd<=0)) {
    print(sd)
    stop("A response design lacks predictor variation")
  }
  norm <- xx/outer(sd,sd)
  condition <- kappa(norm,exact=TRUE)
  if (condition>=1e6) stop("Ill-conditioned local response fit ",condition)
  list(coef=solve(norm,xy/sd)/sd,condition=condition)
}
# Align female and male columns only after fitting. Return both
# for the complete sample and keep their paired mean per omission.
fit_response <- function(blocks,controls,exposure) {
  terms <- c(controls,exposure)
  stopifnot(!anyDuplicated(terms),!any(terms %in% sex_responses))
  average <- separate <- list()
  largest <- 0
  for (key in names(blocks)) {
    rows <- list()
    for (i in seq_along(blocks[[key]])) {
      m <- blocks[[key]][[i]]
      fit <- scaled_solve(m[terms,terms,drop=FALSE],m[terms,sex_responses,drop=FALSE])
      b <- fit$coef[exposure,,drop=FALSE]
      largest <- max(largest,fit$condition)
      if (i==1L) separate[[key]] <- b
      rows[[i]] <- as.vector((b[,seq(1,42,2),drop=FALSE]+b[,seq(2,42,2),drop=FALSE])/2)
    }
    average[[key]] <- do.call(rbind,rows)
  }
  list(average=average,separate=separate,condition=largest)
}
# Estimate partial correlations between normal animals, not technical
# replicates. The first two entries refer to CBM2, the next two to CBM3.
residual_correlation <- function(m,controls) {
  terms <- c(paste0(alignment,"2"),paste0(alignment,"3"))
  residual <- m[terms,terms]
  if (length(controls)) {
    fit <- scaled_solve(m[controls,controls],m[controls,terms])
    residual <- residual-m[terms,controls]%*%fit$coef
  }
  sd <- sqrt(diag(residual))
  correlation <- residual/outer(sd,sd)
  stopifnot(max(abs(correlation))<=1+1e-8)
  c(correlation[1,3],correlation[2,4])
}
# Keep original split_min and split_max fields alongside their
# equivalent split_lo and split_hi labels in interval-bearing tables.
response_interval <- function(x) {
  first <- lapply(x,function(z) z[1,])
  result <- data.frame(value=Reduce("+",first)/length(x),split_min=Reduce(pmin,first),
                      split_max=Reduce(pmax,first),row.names=NULL)
  if (nrow(x[[1]])==1L) return(result)
  q <- summarize_screens(x)
  data.frame(result,q[c("lo","hi","split_lo","split_hi")])
}
paired_response <- function(values,variables=alignment) {
  labels <- expand.grid(variable=variables,outcome=responses,stringsAsFactors=FALSE)
  data.frame(labels,response_interval(values))
}
