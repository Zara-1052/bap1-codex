# 29_takei/historical/section_29t14d_separation.R
# Why did some attempts to match the other image channels fail?
# Unit    One attempted high-versus-low match at the selected summits.
# Inputs  29t14a site measurements and 29t14b unsupported regressions.
# Outputs 29_takei/historical/separation.tsv with both solver diagnoses.
# From research/R in mariner_env run
# Rscript 29_takei/historical/section_29t14d_separation.R

library(data.table)
setDTthreads(1L)
source("29_takei/site_profiles.R")
out <- "29_takei/historical"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
np <- reticulate::import("numpy",convert=FALSE)
sm <- reticulate::import("statsmodels.api",convert=FALSE)
qr_solver <- reticulate::import("scipy.linalg",convert=FALSE)$qr
failed <- rbindlist(lapply(c("median","fraction"),function(mode)
        fread(file.path(transfer,paste0("takei_sites_",mode,"_unsupported.tsv")))))

# 29t14d.1  Revisit only the unsupported comparisons ----
# As in 29e5, use the original numerical routine for the unpenalized
# logit. Keep the design, chromosome indicators and outcome visible in
# R. The first iteration predicting *all* assignments within 1e-8 is
# where the source raised its perfect prediction warning.
inspect_fit <- function(x,case) {
  total <- function(m) array_from_file(np$sum(np$asfortranarray(m),axis=0L))
  n <- nrow(x)
  centered <- sweep(x,2L,total(x)/n,"-")
  scale <- sqrt((total(centered^2)-total(centered)^2/n)/n)
  scale[scale==0] <- 1
  z <- sweep(centered,2L,scale,"/")
  qr <- qr_solver(np$asfortranarray(z),pivoting=TRUE,mode="economic")
  rank <- sum(abs(diag(array_from_file(qr[[1L]])))>1e-8)
  keep <- array_from_file(qr[[2L]])[seq_len(rank)]+1L
  design <- cbind(1,z[,keep,drop=FALSE])
  fit <- sm$GLM(np$array(as.numeric(case)),np$asfortranarray(design),
                family=sm$families$Binomial())$fit(maxiter=120L,tol=1e-10)
  history <- reticulate::py_to_r(fit$fit_history[["params"]])[-c(1L,2L)]
  errors <- vapply(history,function(beta)max(abs(plogis(as.vector(design%*%beta))-case)),0)
  crossing <- which(errors<=1e-8)[1L]
  data.table(n=n,rank=rank,first_warning=crossing,largest_error=errors[crossing],
     reason=if (is.na(crossing)) "No perfect prediction warning" else
            "Perfect separation or prediction detected, parameter may not be identified")
}

# 29t14d.2  Leave these models without an effect ----
# Native glm.fit can stop at its iteration limit for the same
# comparison. Neither diagnosis supports a weighted contrast.
records <- list()
for (i in seq_len(nrow(failed))) {
  item <- failed[i]
  d <- image_sites(item$profile,item$population,TRUE)
  selected <- outer_sites(d,item$predictor)
  x <- site_design(d[selected$keep],item$predictor,item$rule)
  audit <- inspect_fit(x,selected$case)
  setnames(item,"reason","native_reason")
  records[[i]] <- cbind(item,audit)
}
details <- rbindlist(records)
print(details[,.(profile,population,predictor,first_warning,largest_error)])
write_precise(details,file.path(out,"separation.tsv"))
cat("Saved the numerical histories for",nrow(details),"unsupported site matches in",out,"\n")
