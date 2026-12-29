# 29_residue/rna_arms.R
# Estimate changes in log2(normalized counts + 0.5) at two
# ages. Keep the full adjusted gene-model effects as a separate
# readout even for fits restricted to reserved adult libraries.
source("29_residue/gene_arms.R")
rna_units <- list(higher=c(1,0),comparison=c(0,1),difference=c(1,-1))

# Fit an independent residual variance per age and a common
# genotype effect within age, sex, birth and collection strata.
age_by_library <- function(meta,y) {
  estimates <- lapply(c("p12","adult"),function(age) {
    use <- which(meta$stage==age)
    s <- meta[use]
    label <- paste(s$age_days,s$sex,s$birth_date,s$collection_date,sep="-")
    x <- cbind(1*outer(label,sort(unique(label),method="radix"),"=="),mutant=as.integer(s$condition=="mut"))
    fit <- lm.fit(x,y[use])
    df <- fit$df.residual
    stopifnot(fit$rank==ncol(x),df>=2)
    variance <- solve(crossprod(x))[ncol(x),ncol(x)]*sum(fit$residuals^2)/df
    data.table(estimate=unname(fit$coefficients["mutant"]),variance=variance,df=as.numeric(df))
  })
  s <- rbindlist(estimates)
  total <- sum(s$variance)
  df <- total^2/sum(s$variance^2/s$df)
  rbind(s,data.table(estimate=s$estimate[2L]-s$estimate[1L],variance=total,df=df))
}
# Compute the same coefficients per gene in one joint design.
# The last two terms are genotype at P11–P12 and the extra
# genotype effect in adults. The same gene mass applies to both.
gene_coefficients <- function(meta,raw) {
  x <- rna_design(meta)
  fit <- lm.fit(x,t(raw))$coefficients
  early <- fit[nrow(fit)-1L,]
  interaction <- fit[nrow(fit),]
  cbind(early,adult=early+interaction,age=interaction)
}
gene_rna <- function(d,meta,raw,prior,w,draws,stamp) {
  stopifnot(identical(rownames(raw),d$id10),identical(colnames(raw),meta$accession))
  samples <- libraries <- list()
  selections <- list(all=rep(TRUE,nrow(meta)),held=rna_reserved(meta))
  stopifnot(sum(selections$held)==18L)
  mass <- chromosome_totals(w,d$chrom,draws)
  stopifnot(min(mass)>0)
  for (name in names(selections)) {
    use <- selections[[name]]
    s <- meta[use]
    y <- raw[,use,drop=FALSE]
    coeff <- gene_coefficients(s,y)
    boot <- lapply(1:2,function(j)
       chromosome_totals(w[,j]*coeff,d$chrom,draws)/mass[,j])
    for (arm in names(rna_units)) {
      signs <- rna_units[[arm]]
      a <- as.vector(w%*%signs)
      z <- as.vector(crossprod(a,y))
      stats <- age_by_library(s,z)
      expected <- as.numeric(crossprod(a,coeff))
      full <- as.numeric(crossprod(a,prior))
      stopifnot(max(abs(expected-stats$estimate))<1e-8)
      margin <- qt(.975,stats$df)*sqrt(stats$variance)
      interval <- apply(signs[1L]*boot[[1L]]+signs[2L]*boot[[2L]],2L,probability_limits)
      tag <- cbind(stamp,library_set=name,arm=arm)
      records <- stats[,.(age=gene_ages,estimate,low=estimate-margin,high=estimate+margin,df,
                     chr_low=interval[1L,],chr_high=interval[2L,],full_gene_model=full)]
      samples[[length(samples)+1L]] <- cbind(tag,records)
      libraries[[length(libraries)+1L]] <- cbind(tag,
         s[,.(public_name,stage,age_days,sex,condition,birth_date,collection_date)],score=z)
    }
  }
  list(effects=rbindlist(samples),individual=rbindlist(libraries))
}
