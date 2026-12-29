# 29_normal_reference/section_29no18_age_figure_values.R
# How does conditioning on mature abundance change the normal-age relationship?
# Unit    a long gene, decile of normal age change, Bap1 library or population-level interval
# Inputs  29no06 density changes, 29no08 library slopes and 29c12 H3K27me1 metadata
# Outputs 29_normal_reference/tables/ long-gene coordinates, both sets of deciles, displayed sample positions and interval coordinates
# From research/R in mariner_env run
# Rscript 29_normal_reference/section_29no18_age_figure_values.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_normal_reference/tables"
levels <- fread(file.path(out,"normal_course_sites.tsv.gz"),dec=".")
effects <- fread(file.path(out,"normal_course_effects.tsv"),dec=".")
libraries <- fread(file.path(out,"normal_course_samples.tsv.gz"),dec=".")
samples <- fread("29_coding/tables/coding_me1_libraries.tsv")
terms <- c("age","age_at_fixed_adult")
groups <- c("all","short","long","interior","sites")
shown <- function(x) x[assignment=="ordered" & mode=="density" & method=="observed" & term %in% terms]
slopes <- shown(effects)[population %in% groups]
observed <- shown(libraries)[population=="long"]
d <- levels[population=="long",.(id,chrom,change_normal,initial_normal,change_me1)]
stopifnot(nrow(d)==1471L,!anyDuplicated(d$id),!anyNA(d),nrow(observed)==16L,
          nrow(slopes)==10L,!anyDuplicated(slopes,by=c("population","term")))

# 29no18.1  Remove normal P94 from both axes of the second panel ----
# Residualizing both changes against the same mature level
# recovers the conditional age coefficient from the joint fit.
d[,late:=initial_normal+change_normal]
design <- cbind(intercept=1,late=d$late)
d[,normal_residual:=lm.fit(design,change_normal)$residuals]
d[,bap1_residual:=lm.fit(design,change_me1)$residuals]
stopifnot(max(abs(crossprod(design,d$normal_residual)))<1e-8,
          max(abs(crossprod(design,d$bap1_residual)))<1e-8)
print(head(d))
write_precise(d,file.path(out,"normal_plot_genes.tsv"))

# 29no18.2  Form deciles anew after residualization ----
# Both plots show mean x and mean y in each group of genes.
# Include boundary ties in the lower bin, with the minimum
# in the first bin. The stored decile codes are zero-based.
summaries <- assignments <- labels <- list()
for (field in terms) {
  x <- if (field=="age") d$change_normal else d$normal_residual
  y <- if (field=="age") d$change_me1 else d$bap1_residual
  estimate <- slopes[population=="long" & term==field,estimate]
  fit <- lm.fit(cbind(1,x),y)
  stopifnot(length(estimate)==1L,abs(fit$coefficients[2L]-estimate)<1e-9)
  cuts <- quantile(x,seq(0,1,.1),names=FALSE)
  stopifnot(!anyDuplicated(cuts))
  decile <- cut(x,breaks=cuts,include.lowest=TRUE,labels=FALSE,right=TRUE)-1L
  rows <- data.table(id=d$id,decile,x,y,term=field)
  tab <- rows[,.(n=.N,median=median(x),x=mean(x),y=mean(y)),by=decile][order(decile)]
  stopifnot(identical(tab$decile,0:9),sum(tab$n)==nrow(d))
  summaries[[field]] <- cbind(tab,estimate=estimate,term=field)
  assignments[[field]] <- rows
  labels[[field]] <- data.table(term=field,intercept=unname(fit$coefficients[1L]),
                           slope=unname(fit$coefficients[2L]),r=cor(x,y))
}
print(rbindlist(labels))
write_precise(rbindlist(summaries),file.path(out,"normal_plot_deciles.tsv"))
write_precise(rbindlist(assignments),file.path(out,"age_decile_assignment.tsv.gz"))
write_precise(rbindlist(labels),file.path(out,"age_panel_labels.tsv"))

# 29no18.3  Center library slopes on the control mean for display ----
# This centering affects only the vertical origin. It has no
# role in the fitted model or its interval.
stopifnot(!anyDuplicated(samples$key),setequal(observed$sample,samples$key))
people <- merge(observed,samples[,.(key,age,rep)],by.x="sample",by.y="key",sort=FALSE)
people[,key:=sample]
people[,shown:=coefficient-mean(coefficient[condition=="ctrl"]),by=term]
people[,group_mean:=mean(shown),by=.(term,condition)]
people[,x_group:=2.8*(match(term,terms)-1L)+(condition=="mut")]
setorder(people,x_group,rep)
stopifnot(identical(people$age,rep(c("P63","P63","P78","P78"),4L)),
          all(people$rep==rep(1:4,4L)))
expected <- slopes[population=="long"][match(people$term,term),estimate]
stopifnot(max(abs(people$group_mean-ifelse(people$condition=="mut",expected,0)))<1e-9)
geometry <- people[,.(sample,term,condition,rep,age,x=x_group+c(-.23,-.08,.08,.23)[rep],
           shown,x_group,group_mean)]
print(people[,.(term,condition,age,rep,shown,group_mean)])
write_precise(people,file.path(out,"normal_plot_individuals.tsv"))
write_precise(geometry,file.path(out,"library_coordinates.tsv"))

# 29no18.4  Place both estimates side by side for each population ----
panel <- slopes[,.(population,term,n,estimate,low,high,
       y=5L-match(population,groups)+ifelse(term=="age",.13,-.13))]
write_precise(slopes,file.path(out,"normal_plot_slopes.tsv"))
write_precise(panel,file.path(out,"interval_coordinates.tsv"))
cat("Saved all four panel inputs in",out,"\n")
