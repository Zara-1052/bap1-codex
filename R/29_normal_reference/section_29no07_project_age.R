# 29_normal_reference/section_29no07_project_age.R
# Is the association with normal H3K27me1 change distinct from an association with its mature level?
# Unit    a projected slope per adult Bap1 library, population, measurement scale and chromosome omission
# Inputs  29no06 transformed normal and adult profiles
# Outputs 29_normal_reference/tables/ projection matrices, support checks, correlations and chromosome omissions
# From research/R in mariner_env run
# Rscript 29_normal_reference/section_29no07_project_age.R

library(data.table)
setDTthreads(1L)
source("29_normal_reference/age_projection.R")
out <- normal_root
panels <- readRDS(file.path(out,"population_profiles.rds"))
omissions <- c("none",chromosome_order)

# 29no07.1  Estimate an age slope separately for each Bap1 library ----
# D = P94 − P12 in the normal comparison. L = P94 there.
# First use D alone. Adding L changes the question to one
# about variation in P12 among observations with the same P94.
example <- panels$long
normal <- example$levels$density$normal
adult <- example$levels$density$me1
D <- group_change(normal)
L <- rowMeans(normal[,3:4])
print(cor(D,L))
print(head(cbind(example$records,D,L,control=adult[,1L],mutant=adult[,5L])))
direct <- direct_slopes(normal,adult,example$w)
print(data.table(sample=colnames(adult),age=direct$age,adjusted=direct$age_at_fixed_adult))

# 29no07.2  Measure sensitivity to reference error ----
# A and B each combine one P12 and one P94 library. The
# symmetric cross-covariance substitutes the common component
# for the observed predictor covariance. This assumes unrelated
# measurement errors. Keep the observed outcome covariance.
V <- weighted_covariance(cbind(normal,adult),example$w)
initial <- normal_projection(V,"ordered")
print(initial$diagnostics)
print(normal_projection(V,"exchanged")$diagnostics)
print(rbind(observed=initial$slopes$observed$age,cross=initial$slopes$cross$age))
stopifnot(max(abs(initial$slopes$observed$age-direct$age))<1e-9)

# 29no07.3  Refit after omitting each autosome ----
# Renormalize observation weights after the omission. Every
# block of a gene remains on the same chromosome. The initial
# percentile and within-gene transforms stay fixed.
models <- matrices <- checks <- labels <- correlations <- list()
for (group in names(panels)) {
  panel <- panels[[group]]
  d <- panel$records
  w <- panel$w
  units <- if (group=="sites") nrow(d) else uniqueN(d$id)
  for (scale in normal_scales) {
    x <- panel$levels[[scale]]
    scores <- cbind(x$normal,x$me1)
    normal_change <- group_change(x$normal)
    adult_change <- group_change(x$me1)
    h <- normal_change-sum(w*normal_change)
    z <- adult_change-sum(w*adult_change)
    rho <- sum(w*h*z)/sqrt(sum(w*h*h)*sum(w*z*z))
    if (group!="interior") stopifnot(abs(cor(normal_change,adult_change)-rho)<1e-10)
    direct <- direct_slopes(x$normal,x$me1,w)
    covariances <- setNames(lapply(omissions,function(chr)
        weighted_covariance(scores,w*(d$chrom!=chr))),omissions)
    matrices[[paste(group,scale,sep="_")]] <- covariances
    for (assignment in normal_order) {
      key <- data.table(population=group,mode=scale,assignment,n=nrow(d),n_units=units)
      correlations[[length(correlations)+1L]] <- cbind(key,corr=rho,
                             sd_normal=sqrt(sum(w*h*h)),sd_genotype=sqrt(sum(w*z*z)))
      fits <- lapply(covariances,normal_projection,assignment=assignment)
      for (name in names(fits$none$slopes$observed)) {
        gap <- max(abs(fits$none$slopes$observed[[name]]-direct[[name]]))
        if (gap>1e-9) stop(group," ",scale," ",name," direct slope differs by ",gap)
      }
      checks[[length(checks)+1L]] <- cbind(key,rbindlist(lapply(fits,"[[","diagnostics"),idcol="omit"))
      models[[length(models)+1L]] <- list(key=key,values=lapply(fits,"[[","slopes"))
    }
  }
  cat(group,"populations weighted over",units,"units\n")
}

# 29no07.4  Retain every supported omission and its denominator ----
# A D-only slope requires variance above 1e-10. Both adjusted
# slopes require a minimum eigenvalue above 1e-10 and a scaled
# condition number below 100.
for (model in models) {
  for (chr in names(model$values)) {
    result <- model$values[[chr]]
    for (procedure in names(result)) {
      slopes <- result[[procedure]]
      labels[[length(labels)+1L]] <- cbind(model$key,omit=chr,method=procedure,
                term=names(slopes),estimate=unname(vapply(slopes,genotype_shift,0)))
    }
  }
}
diagnostics <- rbindlist(checks)
print(diagnostics[mode=="density" & omit=="none" & assignment=="ordered",
       .(population,method,cross_repeat,age_endpoint_cor,condition_scaled,age_valid,adjusted_valid)])
write_precise(diagnostics,file.path(out,"normal_course_diagnostics.tsv"))
write_precise(rbindlist(correlations),file.path(out,"normal_course_correlation.tsv"))
write_precise(rbindlist(labels),file.path(out,"normal_course_omissions.tsv.gz"))
saveRDS(matrices,file.path(out,"projection_covariances.rds"))
saveRDS(models,file.path(out,"projected_slopes.rds"))
cat("Saved",nrow(diagnostics),"denominator checks in",out,"\n")
