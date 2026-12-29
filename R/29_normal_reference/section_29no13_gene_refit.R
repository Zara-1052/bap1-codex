# 29_normal_reference/section_29no13_gene_refit.R
# Can ordinary linear models recover the gene-level age projections directly from counts?
# Unit    one independent genotype estimate and two interval endpoints for each gene population and fit
# Inputs  29c12–14 count tables, 29no08 estimates and 29no10–12 matched weights and effects
# Outputs 29_normal_reference/tables/ normal_verify gene and matched checks, with every refitted interval
# From research/R in mariner_env run
# Rscript 29_normal_reference/section_29no13_gene_refit.R

library(data.table)
setDTthreads(1L)
source("29_normal_reference/independent_checks.R")
out <- "29_normal_reference/tables"
path <- "29_coding/tables"
genes <- fread(file.path(path,"coding_methyl_forms.tsv.gz"))
projected <- fread(file.path(out,"normal_course_effects.tsv"),dec=".")
weighted <- fread(file.path(out,"normal_matched_weights.tsv.gz"),dec=".")[population=="long"]
reported <- fread(file.path(out,"normal_matched_effects.tsv"),dec=".")[population=="long" & comparison=="original"]
stopifnot(nrow(genes)==17936L,all(genes$eligible),!anyDuplicated(genes$id))

# 29no13.1  Rebuild the count matrices directly by stable ID ----
raw <- meta <- list()
for (label in c("normal","me1","early","adult")) {
  prefix <- file.path(path,paste0("coding_",label,"_"))
  s <- fread(paste0(prefix,"libraries.tsv"))
  q <- fread(paste0(prefix,"counts.tsv.gz"))[scope=="coding" & mode=="map30"]
  z <- q[match(genes$id,id)]
  stopifnot(!anyDuplicated(q$id),identical(genes$id,z$id),all(z$bp==genes$retained_bp))
  raw[[label]] <- as.matrix(z[,s$key,with=FALSE])
  meta[[label]] <- s
}
stopifnot(all(meta$normal$sex=="male"),all(meta$normal$collection=="2023-08-07"),
    identical(meta$normal$condition,c("P12","P12","P94","P94")),
    identical(meta$me1$age,rep(c("P63","P63","P78","P78"),2L)))
length100 <- genes$gene_bp>=100000L
sets <- list(long=genes$expressed & length100,short=genes$expressed & !length100,
       expressed=genes$expressed,all_long=length100,all=rep(TRUE,nrow(genes)))
print(vapply(sets,sum,0))

# 29no13.2  Use one design per gene population and measurement scale ----
# Form a single denominator for length and depth on the two
# log scales. For ranks preserve the arithmetic order that
# determined equality of the original densities.
checks <- validation <- intervals <- list()
for (group in names(sets)) {
  take <- sets[[group]]
  x <- genes[take]
  for (metric in c("density","half","rank")) {
    measured <- list()
    for (mark in names(meta)) {
      count <- raw[[mark]][take,]
      depth <- meta[[mark]]$map30
      denominator <- outer(as.numeric(x$retained_bp),as.numeric(depth))/1e9
      rate <- sweep(count*1e9/x$retained_bp,2L,depth,"/")
      measured[[mark]] <- switch(metric,density=log2(count/denominator+.025),
             half=log2((count+.5)/denominator),rank=(apply(rate,2L,rank)-.5)/nrow(x))
    }
    normal <- measured$normal
    late <- rowMeans(normal[,3:4])
    age <- late-rowMeans(normal[,1:2])
    response <- measured$me1
    direct <- coef(lm(response~age))
    joint <- coef(lm(response~age+late))
    observed <- list(age=direct[2L,],age_at_fixed_adult=joint[2L,],adult_at_fixed_age=joint[3L,])

    # 29no13.3  Check both arrangements of the reference replicates ----
    # Exchange only the late library indices. In the cross
    # model use the covariance between the two independent
    # measurements to estimate the common component.
    for (pair in c("ordered","exchanged")) {
      ix <- if (pair=="ordered") 3:4 else 4:3
      a <- cbind(normal[,ix[1]]-normal[,1],normal[,ix[1]])
      b <- cbind(normal[,ix[2]]-normal[,2],normal[,ix[2]])
      cross <- cov(a,b)
      numerator <- cov((a+b)/2,response)
      combined <- solve((cross+t(cross))/2,numerator)
      alternative <- list(age=numerator[1L,]/cross[1L,1L],
                age_at_fixed_adult=combined[1L,],adult_at_fixed_age=combined[2L,])
      for (fit in c("observed","cross")) {
        terms <- if (fit=="observed") observed else alternative
        for (field in names(terms)) {
          id <- data.table(group,metric,pair,method=fit,term=field)
          earlier <- projected[population==group & mode==metric & assignment==pair & method==fit & term==field]
          if (!nrow(earlier)) next
          current <- sample_interval(terms[[field]],meta$me1)
          err <- interval_gap(current,earlier)
          checks[[length(checks)+1L]] <- cbind(id,n=nrow(x),estimate=current$estimate,maximum_error=err)
          intervals[[length(intervals)+1L]] <- cbind(id,current)
        }
      }
    }

    # 29no13.4  Refit the supported long-gene matches on each marker ----
    if (group!="long") next
    for (label in unique(weighted[scale==metric,rule])) {
      q <- weighted[scale==metric & rule==label]
      stopifnot(identical(q$id,x$id),uniqueN(q$held_me1)==1L,
          abs(sum(q$upper)-1)<1e-8,abs(sum(q$lower)-1)<1e-8)
      for (assay in c("me1","adult","early")) {
        s <- meta[[assay]]
        if (assay=="me1" && q$held_me1[1L]!="both") s <- s[age==q$held_me1[1L]]
        values <- crossprod(q$upper-q$lower,measured[[assay]][,s$key,drop=FALSE])
        current <- sample_interval(values,s)
        earlier <- reported[scale==metric & rule==label & outcome==assay]
        err <- interval_gap(current,earlier)
        id <- data.table(metric,rule=label,marker=assay,n_samples=nrow(s))
        validation[[length(validation)+1L]] <- cbind(id,estimate=current$estimate,maximum_error=err)
        intervals[[length(intervals)+1L]] <- cbind(id,current)
      }
    }
  }
  cat(group,nrow(x),"genes checked\n")
}
confirmed <- rbindlist(checks)
matched <- rbindlist(validation)
stopifnot(nrow(confirmed)==projected[!population %in% c("interior","sites"),.N],
          nrow(matched)==reported[outcome!="adult_minus_early",.N])
write_precise(confirmed,file.path(out,"normal_verify_confirmed.tsv"))
write_precise(matched,file.path(out,"normal_verify_validation.tsv"))
write_precise(rbindlist(intervals,fill=TRUE),file.path(out,"refitted_intervals.tsv"))
cat("Saved",nrow(confirmed),"projections and",nrow(matched),"matched fits in",out,
    "largest difference",max(confirmed$maximum_error,matched$maximum_error),"\n")
