# 55_regulatory/section_55a2_calibration_order.R
# Does the ridge arithmetic affect the eleventh significant digit of downstream weights?
# Unit: one normal-gain window in each of the eight calibration assignments.
# Inputs: 01a pools and 45ae full panel. The independent R fit is in 55a.
# Outputs: 55_regulatory/ordered/gain_quadratic_*.rds
# Working directory: research/R
# Rscript 55_regulatory/section_55a2_calibration_order.R

source("55_regulatory/normal_profiles.R")
ordered <- Sys.getenv("BAP1_ORDER_OUTPUT","55_regulatory/ordered")
dir.create(ordered,recursive=TRUE,showWarnings=FALSE)
assignments <- data.frame(sex_folds,direction="gain")
pools <- dna_pools()
windows <- regulatory_grid()
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
Sys.setenv(JOBLIB_MULTIPROCESSING="0")

# 1. Keep the control definition and the exact set of quadratic terms
# from 55a. The extra branch preserves the release's vector log2 and
# the source numerical solver's summation order on the training rows.
calibrate <- function(i) {
  np <- reticulate::import("numpy",convert=FALSE)
  preprocess <- reticulate::import("sklearn.preprocessing",convert=FALSE)
  linear <- reticulate::import("sklearn.linear_model",convert=FALSE)
  meta <- assignments[i, ]
  name <- screen_name(meta,"quadratic")
  selected <- windows[[paste0("gain",meta$early,meta$adult)]]
  t <- windows[selected, ]
  role <- age_roles(meta$early,meta$adult,pools)
  sex <- match(meta$test_sex,c("F","M"))
  training <- role$test[c(1,3),3L-sex]
  screen <- screen_profiles(t,role$screen)
  reads <- as.matrix(t[paste0("cov",role$screen-1L)])/t$n
  depth <- array_from_file(np$log2(np$asfortranarray(reads)))
  for (age in c("p12","adult")) {
    j <- if (age=="p12") 1L else 3L
    screen[[paste0("screen_",age,"n")]] <- (depth[,j]+depth[,j+1L])/2
    screen[[paste0("apart_",age,"n")]] <- abs(depth[,j]-depth[,j+1L])
  }
  terms <- as.matrix(cbind(screen,t[c("log_n","log_nref","gc","visible",exposures)]))
  x <- quadratic_terms(terms)
  y <- as.matrix(t[c(paste0("total",training-1L),paste0("hmc",training-1L))])
  group <- (match(t$chrom,autosomes)-1L)%%5L
  prediction <- matrix(NA_real_,nrow(t),4,dimnames=list(NULL,pred_levels))
  for (fold in 0:4) {
    test <- group==fold
    standard <- preprocess$StandardScaler()
    model <- linear$Ridge(alpha=5,solver="cholesky")
    train_x <- standard$fit_transform(np$ascontiguousarray(x[!test, ]))
    train_y <- np$ascontiguousarray(y[!test, ])
    model$fit(train_x,train_y)
    held <- standard$transform(np$ascontiguousarray(x[test, ]))
    prediction[test, ] <- array_from_file(model$predict(held))
  }
  stopifnot(all(is.finite(prediction)))
  saveRDS(cbind(t[c("site","chrom","start")],prediction),file.path(ordered,paste0(name,".rds")))
  cat(name,nrow(t),"predictions per control outcome\n")
  nrow(t)
}
# 2. Produce the same four columns for all screens without rounding.
size <- parallel::mclapply(seq_len(nrow(assignments)),calibrate,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(size,is.numeric,TRUE))
if (length(bad)) stop(size[[bad[1]]])
cat("Saved",sum(unlist(size)),"screened rows in",ordered,"\n")
