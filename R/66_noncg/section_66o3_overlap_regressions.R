# 66_noncg/section_66o3_overlap_regressions.R
# Can ATAC losses and other loci be compared at the same measured DNA densities?
# Unit  one locus in the common-support fit, followed by a GST library ratio
# Inputs  66o1 measured zone-by-genotype profiles, 66h3 library design
# Outputs  tables/calibration_{balance,matched,matched_libraries,
#          convergence}.tsv and calibration_weights.rds
# Working directory  research/R. Rscript 66_noncg/section_66o3_overlap_regressions.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
source("66_noncg/element_calibration.R")
source("66_noncg/library_ratios.R")
setDTthreads(1L)
out <- "66_noncg/tables"
all <- readRDS(file.path(out,"calibration_loci.rds"))
d <- all[direction %in% c("loss","other")]
positive <- d$direction == "loss"
gst <- fread(file.path(out,"calibration_tracks.tsv"),colClasses = c(batch = "character"))[mark == "gst"]
np <- reticulate::import("numpy",convert = FALSE)
scipy <- reticulate::import("scipy.optimize",convert = FALSE)
special <- reticulate::import("scipy.special",convert = FALSE)
stopifnot(all(gst$role == "primary"),nrow(gst) == 14L,all(d$direction %in% c("loss","other")))
print(d[,.N,by = direction])

# 66o3.1  Add midpoint and mutant-control changes separately for both zones
# Site support is identical in both groups. The baseline model adds
# control chromatin only. The last model also balances ATAC change.
chemical <- c(calibration_main,"dhCG","dCA","nref","ncg","nCAC","dCC","dCTC")
specifications <- list(all = character(),two = calibration_main,two_sq = calibration_main,
                       chemical = chemical,plus_baseline = chemical,plus_ATAC = c(chemical,"atac"))
balance_terms <- function(data,fields,baseline,quadratic) {
    terms <- list()
    for (zone in calibration_zones) {
        for (name in fields) {
            a <- data[[paste(zone,"ctrl",name,sep = "_")]]
            b <- data[[paste(zone,"mut",name,sep = "_")]]
            key <- paste(zone,name,sep = "_")
            if (name %in% calibration_depth) {
                stopifnot(identical(a,b))
                terms[[key]] <- a
            } else {
                terms[[paste0(key,"_mid")]] <- (a+b)/2
                terms[[paste0(key,"_diff")]] <- b-a
            }
        }
        if (baseline) for (name in c("atac","ub","ac","me3")) {
            key <- paste(zone,"ctrl",name,sep = "_")
            terms[[key]] <- array_from_file(np$log1p(np$array(data[[key]])))
        }
    }
    x <- do.call(cbind,terms)
    if (quadratic) {
        squared <- x*x
        colnames(squared) <- paste0(colnames(x),"_sq")
        x <- cbind(x,squared)
    }
    x
}

# 66o3.2  Model the probability of belonging to the loss set
# This is the source study's unpenalized average logistic loss. The
# input matrix is in the original contiguous order to reproduce the
# optimization path. Check the analytic gradient separately in R.
overlap_weights <- function(x,positive) {
    stopifnot(all(is.finite(x)),!anyDuplicated(colnames(x)))
    raw <- np$ascontiguousarray(x)
    center <- array_from_file(np$mean(raw,axis = 0L))
    scale <- array_from_file(np$std(raw,axis = 0L))
    stopifnot(all(scale > 0))
    z <- cbind(intercept = 1,sweep(sweep(x,2L,center),2L,scale,"/"))
    design <- np$ascontiguousarray(z)
    response <- np$array(as.numeric(positive))
    loss <- function(b) {
        eta <- np$matmul(design,b)
        terms <- np$subtract(np$logaddexp(0,eta),np$multiply(response,eta))
        value <- np$divide(np$sum(terms),nrow(z))
        slope <- np$divide(np$matmul(design$T,np$subtract(special$expit(eta),response)),nrow(z))
        reticulate::tuple(value,slope)
    }
    fit <- scipy$minimize(loss,np$zeros(ncol(z)),method = "BFGS",jac = TRUE,
                  options = reticulate::dict(gtol = 1e-9,maxiter = 1000L))
    probability <- array_from_file(special$expit(np$matmul(design,fit$x)))
    beta <- array_from_file(fit$x)
    gradient <- array_from_file(fit$jac)
    manual <- as.numeric(crossprod(z,plogis(z %*% beta) - positive))/nrow(z)
    status <- as.logical(reticulate::py_to_r(fit$success))
    stopifnot(max(abs(gradient-manual)) < 1e-10,status || max(abs(gradient)) <= 1e-6)
    # Weight each member by its probability of the other group.
    weight <- ifelse(positive,1-probability,probability)
    means <- function(mask) colSums(x[mask,,drop = FALSE] * weight[mask]) / sum(weight[mask])
    a <- means(positive)
    b <- means(!positive)
    diagnostics <- data.table(covariate = colnames(x),
        diff_before = colMeans(x[positive,,drop = FALSE])-colMeans(x[!positive,,drop = FALSE]),
        weighting_SD = scale,after_closing = a,after_other = b,SMD_after = abs(a-b)/scale)
    stopifnot(max(diagnostics$SMD_after) <= 1e-4)
    list(weight = weight,diagnostics = diagnostics,beta = setNames(beta,colnames(z)),
              status = data.table(terms = ncol(x),success = status,gradient = max(abs(gradient)),
                   iterations = reticulate::py_to_r(fit$nit),reason = reticulate::py_to_r(fit$message)))
}
weights <- d[,.(id,row,direction,chrom)]
weights[,all := 1]
balances <- coefficients <- convergence <- list()
for (model in names(specifications)[-1L]) {
    fields <- specifications[[model]]
    predictors <- balance_terms(d,fields,baseline = startsWith(model,"plus_"),quadratic = model != "two")
    fit <- overlap_weights(predictors,positive)
    weights[, (model) := fit$weight]
    balances[[model]] <- fit$diagnostics
    coefficients[[model]] <- fit$beta
    convergence[[model]] <- fit$status
    cat(model,ncol(predictors),"terms, maximum standardized difference",max(fit$diagnostics$SMD_after),"\n")
}
saveRDS(list(weights = weights,models = coefficients),file.path(out,"calibration_weights.rds"))
write_precise(rbindlist(convergence,idcol = "model"),file.path(out,"calibration_convergence.tsv"))
write_precise(rbindlist(balances,idcol = "model"),file.path(out,"calibration_balance.tsv"))

# 66o3.3  Take the ratio after averaging the raw signal with these weights
# This cancels one constant per-library multiplier. Compare changes in
# loss versus other sites within each library, then test by preparation.
raw <- lapply(calibration_zones,function(zone) as.matrix(d[,paste(zone,gst$track,sep = "_"),with = FALSE]))
outcomes <- tracks <- list()
for (model in names(specifications)) {
    ratios <- list()
    report <- list(model = model,n_loss = sum(positive),n_other = sum(!positive))
    for (group in c("loss","other")) {
        rows <- which(d$direction == group)
        a <- weights[[model]][rows]
        report[[paste0("eff_",group)]] <- sum(a)^2 / sum(a*a)
        report[[paste0("max_weight_",group)]] <- max(a)/sum(a)
        average <- function(x) colSums(x[rows,,drop = FALSE] * a) / sum(a)
        ratios[[group]] <- log2(average(raw[[1]]) / average(raw[[2]]))
        for (field in c("atac","mCG","CAC","dmCG","dCAC")) {
            values <- average(by_element(as_feature_matrix(d,field)[,1]))
            # Keep NA for a group-average rate if a contributing
            # locus had no CAC measurement. Density remains defined.
            report[[paste(group,field,"core_diff",sep = "_")]] <- values[2]-values[1]
            report[[paste(group,field,"flank_diff",sep = "_")]] <- values[4]-values[3]
        }
    }
    ratios$difference <- ratios$loss - ratios$other
    for (group in names(ratios)) {
        key <- paste(model,group)
        library <- cbind(data.table(model,subset = group),gst[,.(track,batch,replicate,condition)],
                         log2ratio = ratios[[group]])
        tracks[[key]] <- library
        outcomes[[key]] <- cbind(as.data.table(report),subset = group,test_library_ratio(library))
    }
}
result <- rbindlist(outcomes)
print(result[subset == "difference",.(model,eff_loss,eff_other,max_weight_loss,max_weight_other,
            diff_log2ratio,ci95_low,ci95_high)])
write_precise(result,file.path(out,"calibration_matched.tsv"))
write_precise(rbindlist(tracks),file.path(out,"calibration_matched_libraries.tsv"))
cat("Saved every weighting decision and GST comparison in",out,"\n")
