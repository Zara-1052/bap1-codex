# 29_within_rna/position_estimates.R
# Compare weighted high and low positions within libraries, then
# estimate mutant minus control. Keep genomic uncertainty separate.
source("29_within_rna/position_weights.R")

# Verify the RNA roster independently against the 29-window metadata.
# Matching on four descriptors creates five joint strata. The 14 RNA
# libraries leave eight residual degrees of freedom for a genotype test.
rna_input <- function(d,folder="29_within_rna/tables") {
  q <- fread(file.path(folder,"within_rna_blocks.tsv.gz"))
  validation <- fread(file.path(folder,"within_rna_validation.tsv"))
  meta <- fread("10_rna/tables/public_rnaseq_biology.tsv",colClasses="character")
  windows <- fread("29_polycomb/tables/window_rna/window_rna_metadata.tsv")
  ids <- validation$sample
  s <- meta[match(ids,public_name)]
  other <- windows[match(ids,sample)]
  stopifnot(identical(s$public_name,ids),identical(other$sample,ids),all(s$stage=="adult"),
            identical(s$condition,rep(c("ctrl","mut"),each=7L)),
            identical(s$sex,other$sex),all(as.integer(s$age_days)==other$age_days),
            identical(q$id,d$id),identical(q$block,d$block))
  strata <- c("age_days","sex","birth_date","collection_date")
  for (field in strata) stopifnot(identical(s[[field]][1:7],s[[field]][8:14]))
  s[,collection:=paste(age_days,sex,birth_date,collection_date,sep="_")]
  s[,key:=public_name]
  counts <- list()
  for (label in rna_labels) {
    input <- fread(file.path(folder,paste0("within_rna_",label,".tsv.gz")))
    stopifnot(identical(input$id,q$id),identical(input$block,q$block),
              identical(input$intron_bp,q$intron_bp))
    y <- as.matrix(input[,..ids])
    storage.mode(y) <- "double"
    stopifnot(min(y)>=0,all(y[q$intron_bp==0L,,drop=FALSE]==0))
    counts[[label]] <- y
  }
  stopifnot(all(colSums(counts$sense)==validation$assigned_blocks),
            all(colSums(counts$opposite)==validation$opposite),
            all(counts$no_clip_or_insertion<=counts$sense))
  list(blocks=q,samples=s,measurements=counts,validation=validation)
}

# Use the historical elementary logarithm as in 29c15. The pseudo-count
# is a half fragment before dividing by length. Every zero-width block
# has zero weight. Give it denominator 1 here solely to avoid NaN.
rna_measurement <- function(y,bp,measure) {
  width <- pmax(bp,1L)
  if (measure=="meanlog") return(historical_log((y+.5)*1000/width))
  stopifnot(measure=="ratio")
  y*1000/width
}

# Sum the individual differences in library order before dividing
# by the number of observations. With sparse readouts, zero and a
# very small signed residual have distinct historical classifications.
ordered_change <- function(x) {
  half <- ncol(x)%/%2L
  stopifnot(half>0L,2L*half==ncol(x))
  difference <- x[,half+1L]-x[,1L]
  if (half>1L) for (j in 2:half) difference <- difference+(x[,half+j]-x[,j])
  difference/half
}

# The measured design retains every documented collection and adds
# sex only where it increases rank. Equal sample counts by stratum
# give the simple difference in means as the last fitted coefficient.
library_change <- function(s,values,draws) {
  stopifnot(length(values)==nrow(s),ncol(draws)==length(values),
            all(is.finite(values)),all(is.finite(draws)))
  X <- library_design(s)
  fitted <- lm.fit(X,values)
  df <- fitted$df.residual
  n <- length(values)%/%2L
  ctrl <- head(values,n)
  mut <- tail(values,n)
  estimate <- mean(mut-ctrl)
  stopifnot(abs(tail(fitted$coefficients,1L)-estimate)<1e-8)
  se <- sqrt(solve(crossprod(X))[ncol(X),ncol(X)]*sum(fitted$residuals^2)/df)
  half <- qt(.975,df)*se
  genome <- probability_limits(ordered_change(draws))
  independent <- welch_limits(list(ctrl,mut),c(-1,1))
  data.table(estimate=estimate,low=estimate-half,high=estimate+half,df=df,
    chr_low=genome[1L],chr_high=genome[2L],welch_low=independent[1L],welch_high=independent[2L],
    min_cross=min(mut)-max(ctrl),max_cross=max(mut)-min(ctrl))
}

# Each gene has a common mass on both sides. Resample its chromosome
# with all its blocks and both arms together. A pooled ratio cancels
# the total weight of the resample. A difference divides by this mass.
position_effect <- function(signal,measure,w,group,s,draws) {
  stopifnot(nrow(signal)==nrow(w),ncol(signal)==nrow(s),identical(colnames(signal),s$key))
  z <- group$genes
  higher <- as.numeric(crossprod(w[,1L],signal))
  lower <- as.numeric(crossprod(w[,2L],signal))
  high_gene <- group$sum_by(signal*w[,1L])
  low_gene <- group$sum_by(signal*w[,2L])
  if (measure=="ratio") {
    observed <- log2(higher/lower)
    boot <- log2(chromosome_totals(high_gene,z$chrom,draws)/chromosome_totals(low_gene,z$chrom,draws))
  } else {
    stopifnot(measure=="difference")
    observed <- higher-lower
    total <- chromosome_totals(z$mass,z$chrom,draws)
    boot <- chromosome_totals(high_gene-low_gene,z$chrom,draws)/as.vector(total)
  }
  change <- library_change(s,observed,boot)
  # Gene directions are computed from high minus low values on the
  # input scale, even for the pooled ratio of population means.
  per_gene <- ordered_change((high_gene-low_gene)/z$mass)
  if (measure=="difference") stopifnot(abs(sum(z$mass*per_gene)-change$estimate)<1e-9)
  support <- data.table(n_genes=nrow(z),n_blocks=sum(rowSums(w)>0),effective_genes=1/sum(z$mass^2))
  directions <- data.table(n_negative=sum(per_gene<0),n_positive=sum(per_gene>0),
          negative_mass=sum(z$mass[per_gene<0]),median_gene_difference=median(per_gene))
  libraries <- data.table(sample=s$key,collection=as.character(s$collection),
                          condition=s$condition,high=higher,low=lower,contrast=observed)
  genes <- cbind(z[,.(id,name,chrom,mass)],local_difference=per_gene)
  list(effects=cbind(support,change,directions),samples=libraries,genes=genes)
}

# The assignments are fixed before each assay is read. Skip the
# nominating signal itself. The log offset is in native signal units.
assay_panels <- function(profiles,rna,driver) {
  measurements <- list()
  for (tag in setdiff(c("early","adult","ac","me1","k36"),driver)) {
    x <- profiles$signal[[tag]]
    offset <- if (tag=="k36") 1 else .025
    measurements[[tag]] <- list(sample=profiles$samples[[tag]],
                              data=list(ratio=x,meanlog=historical_log(x+offset)))
  }
  for (tag in rna_labels) {
    x <- rna$measurements[[tag]]
    bp <- rna$blocks$intron_bp
    measurements[[tag]] <- list(sample=rna$samples,data=list(
      meanlog=rna_measurement(x,bp,"meanlog"),ratio=rna_measurement(x,bp,"ratio")))
  }
  measurements
}
