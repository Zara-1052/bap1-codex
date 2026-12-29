# 49_four_dna/section_49e_held_controls.R
# Does balanced control DNA in the fitted pools extend to the held-out pools?
# Unit: one region, age, control fold, chemical form and arm contrast.
# Inputs: 49b populations and 49c fitted weights and marked controls.
# Outputs: 49_four_dna/tables/{control_check,subset_control,markers}.tsv
# Working directory: research/R
# Rscript 49_four_dna/section_49e_held_controls.R

suppressPackageStartupMessages(library(dplyr))
source("49_four_dna/paired_profiles.R")
source("shared/precision.R")
tables <- Sys.getenv("BAP1_MATCHED_DIR","49_four_dna/tables")
focus <- c("discordant","concordant")
probes <- c("checked_m","checked_k","held_control_m","held_control_k","tri_c","tri_d","held_rna")
data.table::setDTthreads(1L)

# 1. Examine both a difference of means and a difference in empirical
# distributions. At a tied value accumulate the weights for every tied
# observation before computing the largest gap.
balance_of_controls <- function(header,cohort,weights) {
  rows <- list()
  for (train in 1:2) {
    w <- weights[[train]]
    normalized <- sweep(w,2,colSums(w),"/")
    coefficients <- normalized%*%t(contrasts49)
    for (band in names(cohort$dna)) for (stage in c("P12","adult")) for (role in c("fit","test")) {
      half <- if (role=="fit") train else 3L-train
      i <- c(half,half+2L)+if (stage=="adult") 8L else 0L
      for (form in four_labels) {
        x <- rowMeans(cohort$dna[[band]][[form]][,i])
        response <- as.vector(crossprod(coefficients,x))
        names(response) <- colnames(coefficients)
        if (header$method!="frozen" && role=="fit" && form %in% c("T","H"))
          stopifnot(diff(range(response[four_arms]))<1e-7)
        order <- order(x)
        last <- c(diff(x[order])>0,TRUE)
        scale <- sqrt(mean((x-mean(x))^2))
        for (which in focus) {
          cdf <- cumsum(coefficients[order,which])
          rows[[length(rows)+1L]] <- data.frame(header,train,band,stage,form,role,contrast=which,
              delta=response[which],smd=response[which]/scale,max_cdf_gap=max(abs(cdf[last])),row.names=NULL)
        }
      }
    }
  }
  bind_rows(rows)
}

# 2. The held histone and RNA checks average the 288 assignments with
# equal weight. For the gene panel, training and test RNA remain separate.
control <- markers <- list()
for (analysis in names(models_by_question)) {
  cohort <- read_population(analysis)
  # Even without a fresh original-model fit on a restricted subset,
  # evaluate the full-panel weights after restricting their support.
  models <- models_by_question[[analysis]]
  if (analysis %in% c("sides","remote","body")) models <- c("frozen",models)
  for (fit in models) {
    method <- if (fit=="original") "frozen" else fit
    weights <- test_weights(analysis,method,cohort$sites)
    tag <- data.frame(analysis,method,sites=nrow(cohort$sites),typed=sum(typed_support(cohort$dna)))
    control[[length(control)+1L]] <- balance_of_controls(tag,cohort,weights)
    if (analysis %in% c("solo","nearby") || fit=="frozen") next
    file <- paste0(analysis,"_",fit,"_checks.tsv.gz")
    checks <- data.table::fread(file.path(tables,"fits",file),data.table=FALSE)
    fields <- c(probes,if (population(analysis)=="genes") "training_rna")
    by_arm <- checks %>% group_by(arm) %>% summarise(across(all_of(fields),mean),n=n(),.groups="drop")
    stopifnot(all(by_arm$n==if (method=="frozen") 288L else 576L))
    means <- as.matrix(by_arm[match(four_arms,by_arm$arm),fields])
    differential <- contrasts49[focus, ]%*%means
    if (fit %in% c("tri","rna")) stopifnot(max(abs(differential[,c("tri_c","tri_d")]))<1e-8)
    if (fit=="rna") stopifnot(max(abs(differential[,"training_rna"]))<1e-8)
    markers[[length(markers)+1L]] <- data.frame(analysis,method,contrast=focus,differential,row.names=NULL)
  }
}
held <- bind_rows(control)
markers <- bind_rows(markers)
isolated <- held$analysis %in% c("solo","nearby")
print(filter(held,analysis=="remote",band=="distant_body",form=="T",method=="dna",
             stage=="adult",contrast=="discordant") %>% select(train,role,delta,smd,max_cdf_gap))
print(filter(markers,analysis=="remote",contrast=="discordant"))
write_precise(held[!isolated, ],file.path(tables,"control_check.tsv"))
write_precise(held[isolated, ],file.path(tables,"subset_control.tsv"))
write_precise(markers,file.path(tables,"markers.tsv"))
cat(nrow(held),"fitted and held-out diagnostics in",tables,"\n")
