# 25_assays/section_25o_uncertainty.R
# How tightly do these data constrain a difference between domains and quiet?
# Unit: a library or a complete date, with genotypes contrasted within date.
# Inputs: 22n exact-coordinate counts, 25d counts and 25g shares.
# Outputs: tables/uncertainty/ date, OLS, within-cell variance and
# genotype-specific variance estimates, fitted matrices and diagnostics.
# Working directory: research/R
# Rscript 25_assays/section_25o_uncertainty.R

# BAP1_PEAK_START=workbook uses the reconstructed interval starts from 92o.
# Results then go to 92_provenance/tables/overlay and 92_provenance/figures.
source("92_provenance/overlay_paths.R")
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("25_assays/excess_share.R")
out <- file.path(assay_root,"uncertainty")
dir.create(out,showWarnings=FALSE)
counts <- readRDS(file.path(assay_root,"all_counts.rds"))[version=="full"]
exact <- fread(file.path(overlay_root,"geometry/variant_library_shares.tsv"),colClasses=list(character="date"))[
   variant=="exact"]
x <- readRDS(file.path(assay_root,"excess/shares_and_territory.rds"))$x
reference <- "H2AK119ub_adult_reference"
confidence <- .95
critical <- function(df) qt((1+confidence)/2,df)
# The verifier used the two displayed ESC effects to form this fixed
# reference. It is not an estimate of cerebellar sample variability.
esc_reference <- mean(c(-.427,-.452))

# 25o.1  Derive the library contrast without a shared denominator ----
# Within one library the readable denominator cancels. The two genomic
# definitions need not keep the same fragments. Show both inputs.
primary <- counts[assay==reference,
       .(name=library,date,genotype,domain=me3_only,quiet=quiet_inter+quiet_genic)]
geometry <- exact[,.(name=sample,date,genotype,domain=n_me3_only,quiet=n_quiet_inter+n_quiet_genic)]
data <- rbindlist(list(primary=primary,exact=geometry),idcol="geometry")
data[,L:=log2(domain/quiet)]
print(data[geometry=="primary"][order(date,genotype,name)])
write_precise(data,file.path(out,"library_inputs.tsv"))
primary <- data[geometry=="primary"]
small <- primary[,.(n_ctrl=sum(genotype=="ctrl"),n_mut=sum(genotype=="mut"),
        difference=mean(L[genotype=="mut"])-mean(L[genotype=="ctrl"])),by=date][order(date)]
print(small)
print(t.test(small$difference,conf.level=confidence))
model <- lm(L~factor(date)+factor(genotype,levels=c("ctrl","mut")),data=primary)
print(summary(model)$coefficients)

# 25o.2  Retain the design, contrast sign, exclusions and uncertainty ----
# A common residual variance model gives more influence to dates with
# more animals. The selection of nonmatching units below is explicit.
library_fit <- function(d,y) {
  design_data <- data.frame(date=factor(d$date),mut=as.integer(d$genotype=="mut"))
  X <- if (length(unique(d$date))==1L) model.matrix(~mut,design_data) else
    model.matrix(~date+mut,design_data)
  rownames(X) <- if ("sample" %in% names(d)) d$sample else d$name
  stopifnot(!anyDuplicated(rownames(X)),all(is.finite(y)))
  fit <- lm.fit(X,y)
  df <- length(y)-fit$rank
  estimate <- unname(fit$coefficients["mut"])
  sd <- if (df>0L) sqrt(sum(fit$residuals^2)/df) else NA_real_
  se <- sd*sqrt(solve(crossprod(X))["mut","mut"])
  half <- if (df>0L) critical(df)*se else NA_real_
  list(summary=data.table(estimate,se,df,lo=estimate-half,hi=estimate+half,resid_sd=sd),
       design=X,response=y,residuals=fit$residuals)
}
# Repeat the adult comparison with and without the Cre-positive control.
contrasts <- c("me3_only","active","flank","ub_other","bivalent","ov_down","ov_up","quiet_genic","quiet_inter")
adult <- x[assay==reference]
subsets <- list("all 12"=adult,"without H2AK119ubLateCtrl3"=adult[sample!="H2AK119ubLateCtrl3"])
estimates <- designs <- list()
for (k in names(subsets)) {
  d <- subsets[[k]]
  for (field in contrasts) {
    fit <- library_fit(d,log2(d[[field]]/d$quiet))
    key <- paste(k,field)
    estimates[[key]] <- cbind(subset=k,contrast=paste(field,"- quiet"),fit$summary)
    designs[[key]] <- fit
  }
}
write_precise(rbindlist(estimates),file.path(out,"library_level_contrast.tsv"))

# 25o.3  Repeat the recorded models across all five assay groups ----
# A former deletion-based RING1B subset is retained as a historical
# sensitivity. Report 260810 alone with the laboratory labels as well.
assays <- list()
for (assay_id in unique(x$assay)) {
  g <- x[assay==assay_id]
  choices <- list(all=g)
  if (assay_id=="RING1B_adult") {
    choices[["260810 only"]] <- g[primary==TRUE]
    choices[["deleted mutants only (mut3, mut4)"]] <- g[!sample %in% c("Ring1Bmut1","Ring1Bmut2")]
  }
  if(assay_id==reference) choices[["without Ctrl3"]] <- g[sample!="H2AK119ubLateCtrl3"]
  for (k in names(choices)) {
    d <- choices[[k]]
    raw <- c("me3_only","quiet","active","ov_up","ov_down","hox","active__up","active__none")
    responses <- setNames(lapply(raw,function(field)log2(d[[field]])),paste("share",raw))
    for (field in c("me3_only","ov_down","hox"))
      responses[[paste(field,"- quiet")]] <- log2(d[[field]]/d$quiet)
    responses[["active__up - active__none"]] <- log2(d$active__up/d$active__none)
    for (quantity in names(responses)) {
      fit <- library_fit(d,responses[[quantity]])
      key <- paste(assay_id,k,quantity)
      assays[[key]] <- cbind(assay=assay_id,subset=k,n_lib=nrow(d),n_dates=uniqueN(d$date),quantity=quantity,
                             fit$summary[,!c("resid_sd")])
      designs[[key]] <- fit
    }
  }
}
write_precise(rbindlist(assays),file.path(out,"library_level_all.tsv"))
saveRDS(designs,file.path(out,"models.rds"))

# 25o.4  Estimate variance from replicate animals without pooling dates ----
# A date × genotype cell with only one animal supplies its mean but no
# residual degrees of freedom. Show the consequences of pooling residual
# variance across genotypes or using Welch–Satterthwaite degrees of freedom.
model_comparison <- function(d,y) {
  d <- copy(d)
  d[,value:=y]
  a <- d[,.(nc=sum(genotype=="ctrl"),nm=sum(genotype=="mut"),
            change=mean(value[genotype=="mut"])-mean(value[genotype=="ctrl"])),by=date][order(date)]
  errors <- d[,.(ss=sum((value-mean(value))^2),df=.N-1L),by=.(date,genotype)]
  sums <- errors[,.(ss=sum(ss),df=sum(df)),by=genotype][order(genotype)]
  stopifnot(all(sums$df>0L))
  fit <- library_fit(d,y)$summary
  change <- a$change
  df <- nrow(a)-1L
  half <- critical(df)*sd(change)/sqrt(nrow(a))
  estimates <- list(date=data.table(model="date-level t",est=mean(change),lo=mean(change)-half,
        hi=mean(change)+half,df=df,values=paste(sprintf("%+.4f",change),collapse=",")),
      library=fit[,.(model="library OLS",est=estimate,lo,hi,df,resid_sd)])
  for (separate in c(FALSE,TRUE)) {
    s2 <- if(separate) sums$ss/sums$df else rep(sum(sums$ss)/sum(sums$df),2)
    variance <- s2[1]/a$nc+s2[2]/a$nm
    w <- (1/variance)/sum(1/variance)
    est <- sum(w*change)
    total <- 1/sum(1/variance)
    coeff <- c(sum(w^2/a$nc),sum(w^2/a$nm))
    df <- if(separate) total^2/sum((coeff*s2)^2/sums$df) else sum(sums$df)
    h <- critical(df)*sqrt(total)
    label <- if(separate)"pure-error GLS (genotype-specific var)" else "pure-error GLS"
    estimates[[label]] <- data.table(model=label,est,lo=est-h,hi=est+h,df,
      values=sprintf("sd_ctrl=%.4f;sd_mut=%.4f;pe_df=%d+%d",sqrt(s2[1]),sqrt(s2[2]),sums$df[1],sums$df[2]))
    if (!separate) {
      # A small lower tail means that dates agree surprisingly closely
      # relative to the scatter within their treatment cells.
      Q <- sum((change-est)^2/variance)
      F <- Q/(length(change)-1)
      dispersion <- data.table(pure_error_sd=sqrt(s2[1]),pure_error_df=df,
        date_contrasts=paste(sprintf("%+.4f",change),collapse=","),
        expected_sd_each=paste(sprintf("%.3f",sqrt(variance)),collapse=","),
        observed_sd_dates=sd(change),Q,F,F_df=paste(nrow(a)-1,df,sep=","),
        lower_tail_p=pf(F,nrow(a)-1,df))
    }
  }
  list(summary=rbindlist(estimates,fill=TRUE),errors=errors,dates=a,dispersion=dispersion)
}
fits <- list()
sources <- c(primary="primary library_shares (n_* counts)",exact="blind verify library_shares (n_* counts)")
for (k in names(sources)) for (tag in c("all 12","without Ctrl3")) {
  d <- data[geometry==k]
  if(tag!="all 12") d <- d[!endsWith(name,"Ctrl3")]
  fit <- model_comparison(d,d$L)
  if (k=="primary" && tag=="all 12") write_precise(fit$dispersion,file.path(out,"date_homogeneity.tsv"))
  fit$summary[,c("source","subset","quantity"):=list(sources[k],tag,
                                         "H2AK119ub adult domains - quiet (log2 n_me3_only/n_quiet)")]
  fit$summary[,fraction_of_ESC_at_lower_bound:=lo/esc_reference]
  fits[[paste(k,tag)]] <- fit
}

# The verifier read the printed six-digit shares for adult H3K27me3.
# Preserve that convention as a separate input to its uncertainty checks.
d <- x[assay=="H3K27me3_adult"][order(sample)]
d <- displayed(d,c("me3_only","quiet"),6)
d[,L:=log2(me3_only)]
for (name in c("share","contrast")) {
  y <- if(name=="share") d$L else log2(d$me3_only/d$quiet)
  fit <- model_comparison(d,y)
  fit$summary[,c("source","subset","quantity"):=list("other_assays library_shares","all 8",
       if(name=="share") "H3K27me3 adult domain share" else "H3K27me3 adult domains - quiet")]
  fits[[name]] <- fit
}
assignments <- rbindlist(lapply(within_date_pairs(d),function(p) {
  effect <- d$L[match(p$mut,d$sample)]-d$L[match(p$ctrl,d$sample)]
  changes <- duplicated(p$date) | duplicated(p$date,fromLast=TRUE)
  names <- ifelse(changes,paste(p$ctrl,p$mut,sep="-"),p$date)
  data.table(pairing=paste(p$ctrl[changes],p$mut[changes],sep=":",collapse=";"),
       effects=paste(sprintf("%s=%+.3f",names,effect),collapse=","),n_negative=sum(effect<0),mean=mean(effect))
}))
intervals <- rbindlist(lapply(fits,"[[","summary"),fill=TRUE)
print(intervals[subset=="all 12",.(source,model,est,lo,hi,df)])
write_precise(intervals,file.path(out,"intervals.tsv"))
write_precise(assignments,file.path(out,"domain_pairings.tsv"))
saveRDS(fits,file.path(out,"uncertainty_inputs.rds"))
cat("Saved model inputs, intervals and small-sample diagnostics in",out,"\n")
