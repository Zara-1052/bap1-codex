# 29_residue/section_29re06b_individual_arms.R
# Does a negative contrast imply a decrease in both arms?
# Unit    a separate model for each arm level and its contrast within a library
# Inputs  29re05 sample scores and effects, 29re04 weights, 29r11 active and raw sample counts
# Outputs 29_residue/tables/ residue_initial_verified.tsv and residue_ub_verified.tsv
# From research/R in mariner_env run
# Rscript 29_residue/section_29re06b_individual_arms.R

library(data.table)
setDTthreads(1L)
source("29_residue/three_mark_inputs.R")
out <- residue_root
samples <- fread(file.path(endpoint_root,"raw_adult_samples.tsv"))[order(condition,rep)]
counts <- fread(file.path(endpoint_root,"raw_adult_active_map30.tsv.gz"))
keys <- c("cut","method","outcome","scale")

# 29re06b.1  Estimate each of the two arm changes separately ----
# Set genotype first, then add date and sex factors if observed
# at more than one level. With balanced samples this checks the
# earlier collection-based contrast in a separate parameterization.
arm_change <- function(value,meta) {
  stopifnot(identical(meta$condition,rep(c("ctrl","mut"),each=4L)))
  design <- data.frame(value=value,mutant=as.integer(meta$condition=="mut"))
  if (uniqueN(meta$collection)>1L) design$collection <- factor(meta$collection)
  if (uniqueN(meta$sex)>1L) design$sex <- factor(meta$sex)
  fit <- lm(value~.,design)
  ci <- confint(fit,"mutant")
  data.table(estimate=unname(coef(fit)["mutant"]),low=ci[1L],high=ci[2L],
       control=mean(value[1:4]),mutant=mean(value[5:8]))
}
measured <- function(x,y) {
  stopifnot(length(x)==length(y),length(x)>0L,all(is.finite(x)),all(is.finite(y)))
  max(abs(x-y))
}

# 29re06b.2  Recover every adult estimate from untransformed counts ----
# The two nominal arms can both gain H3K27me3. Preserve the
# estimated change in each and the difference between them.
for (phase in periods) {
  prefix <- file.path(out,paste0("residue_",phase,"_"))
  sites <- fread(paste0(prefix,"sites.tsv.gz"))
  per_sample <- fread(paste0(prefix,"samples.tsv.gz"))
  weights <- fread(paste0(prefix,"weights.tsv.gz"))
  estimate <- fread(paste0(prefix,"effects.tsv"))
  rates <- fread(paste0(prefix,"rates.tsv"))
  rows <- counts[match(sites$landmark,landmark)]
  stopifnot(identical(rows$chrom,sites$chrom),all(rows$center==sites$center))
  direct <- as.matrix(rows[,samples$key,with=FALSE])
  stopifnot(all(rowSums(direct[,1:4])==sites$ctrl_total),all(rowSums(direct[,5:8])==sites$mut_total))
  cpm <- sweep(direct,2L,samples$map30,"/")*1e6
  refit <- list()
  for (x in split(per_sample,by=keys)) {
    tag <- x[1L,..keys]
    w <- weights[cut==tag$cut & method==tag$method]
    stopifnot(identical(w$landmark,sites$landmark))
    mass <- as.matrix(w[,..residue_arms])
    error <- measured(x$higher-x$lower,x$contrast)
    if (tag$outcome=="adult") {
      stopifnot(identical(x$sample,samples$key))
      meanlog <- tag$scale=="meanlog"
      calc <- if (meanlog) crossprod(mass,log2(cpm+.25)) else log2(crossprod(mass,cpm))
      error <- max(error,measured(calc[1L,],x$higher),measured(calc[2L,],x$lower))
      if (meanlog) for (event_name in outcomes) {
        record <- rates[cut==tag$cut & method==tag$method & event==event_name]
        value <- sites[[event_name]]
        stopifnot(nrow(record)==1L,measured(colSums(mass*value),c(record$high_fraction,record$low_fraction))<1e-8,
          all(colSums((mass>0)*value)==c(record$high_events,record$low_events)))
      }
    }
    original <- estimate[tag,on=keys]
    fit <- arm_change(x$contrast,x)
    fields <- c("estimate","low","high")
    error <- max(error,measured(as.numeric(fit[,..fields]),as.numeric(original[,..fields])))
    if (error>1e-8) {print(tag);stop("Arm reconstruction error ",error)}
    for (arm in c("higher","lower","contrast")) {
      refit[[length(refit)+1L]] <- cbind(tag,group=arm,arm_change(x[[arm]],x),validation=error)
    }
  }
  summary <- rbindlist(refit)
  print(summary[cut=="nominal" & method=="adjusted" & scale=="meanlog" & outcome=="adult"])
  write_precise(summary,paste0(prefix,"verified.tsv"))
  cat(phase,nrow(summary),"arm-level estimates and contrasts in",out,"\n")
}
