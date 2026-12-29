# 65_methylation_context/extract_models.R
# An independent measurement route. One lab fraction per extract,
# rounded to three decimals, without the newer per-base quant release.
source("65_methylation_context/context_models.R")

# Align one set of tested rows and retain the first occurrence of each
# full key on each side before joining. Return both omissions and counts.
align_extract <- function(ctx,mark,bed,meta) {
  extract <- regional_extract(ctx,mark)
  key <- arm_key(extract$rows)
  keep <- !duplicated(key)
  i <- which(bed$Chromosome %in% autosomes & !duplicated(arm_key(bed)))
  j <- which(keep)[match(arm_key(bed)[i],key[keep])]
  y <- extract$fraction[j,,drop=FALSE]
  ok <- !is.na(j) & rowSums(is.na(y))==0L
  m <- meta[match(colnames(y),meta$sample_id),]
  stopifnot(!anyNA(m$sample_id),!anyDuplicated(i),!anyDuplicated(j[!is.na(j)]))
  rows <- data.frame(context=context_label(ctx),mark,bed[i,c("row",keys,"num_contexts","mean_coverage")],
                     extract_row=j-1L,complete=ok)
  list(rows=rows,y=y,meta=m,duplicate_extract=which(!keep),unique_tested=length(i))
}
# Retain model components in input order. A candidate that does not enter
# moderation is included with p=1 when testing the complete family.
fit_components <- function(m,sites) {
  i <- m$rows
  fit <- m$fit
  list(method="limma",design=m$design,beta=fit$coefficients,p=fit$p.value,
       df=fit$df.total,s2post=fit$s2.post,trend=log10(sites[i]),rows=i)
}
verification_angles <- function(y,meta,sites,screen) {
  terms <- pool_contrasts(meta)
  main <- cbind(Int=1,terms[,c("G","S","B")])
  model <- moderate_context(y,main,sites,screen)
  g <- moderated_term(model,"G")
  s <- moderated_term(model,"S")
  b <- moderated_term(model,"B")
  calls <- data.frame(G_calls=sum(g$q<.05),G_pct=100*mean(g$q<.05),
      G_up=sum(g$q<.05 & g$beta>0),n_fit=length(model$rows),
      S_calls_main=sum(s$q<.05),B_calls_main=sum(b$q<.05))
  fits <- list(main=fit_components(model,sites))
  nulls <- list()
  for (other in interactions) {
    design <- sex_design(terms,other)
    m <- moderate_context(y,design,sites,screen)
    sex <- moderated_term(m,"S")
    pseudo <- moderated_term(m,"X")
    fits[[other]] <- fit_components(m,sites)
    nulls[[other]] <- data.frame(pseudo=other,S_calls=sum(sex$q<.05),X_calls=sum(pseudo$q<.05),
      S_p001=sum(sex$p<.001),X_p001=sum(pseudo$p<.001))
  }
  list(fits=fits,genotype=calls,sex=dplyr::bind_rows(nulls),q_genotype=g$q)
}
extract_review <- function(inputs,screen) {
  calls <- calibration <- models <- q <- list()
  for (name in names(inputs)) {
    d <- inputs[[name]]
    rows <- d$rows
    ok <- rows$complete
    y <- asin(sqrt(pmin(pmax(d$y[ok,,drop=FALSE],0),1)))
    fit <- verification_angles(y,d$meta,rows$num_contexts[ok],screen)
    tag <- rows[1,c("context","mark")]
    calls[[name]] <- data.frame(tag,tested_unique=nrow(rows),used=sum(ok),fit$genotype)
    calibration[[name]] <- data.frame(tag,fit$sex,row.names=NULL)
    models[[name]] <- fit$fits
    q[[name]] <- data.frame(rows[ok,],q=fit$q_genotype)
    cat(name,nrow(rows),"unique tested,",sum(ok),"covered,",fit$genotype$n_fit,"modeled\n")
  }
  list(genotype=dplyr::bind_rows(calls),sex=dplyr::bind_rows(calibration),
       fits=unlist(models,recursive=FALSE),rows=dplyr::bind_rows(q))
}
