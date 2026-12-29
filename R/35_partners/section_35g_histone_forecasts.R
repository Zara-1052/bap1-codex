# 35_partners/section_35g_histone_forecasts.R
# Does early contact direction predict adult histone changes beyond the nearest flanks?
# Unit  one 25 kb center in a held chromosome, with alternate assay halves at its flanks
# Inputs  35a control P13 maps, 34v1 histone responses, 34r1 RNA predictors
# Outputs  35_partners/tables/mirror_histone_{features.rds,fit.tsv,gains.tsv,errors.tsv}
# Working directory  research/R. Rscript 35_partners/section_35g_histone_forecasts.R

suppressPackageStartupMessages(library(data.table))
source("35_partners/equal_distances.R")
source("34_regional/mark_context.R")
out <- "35_partners/tables"
d <- raw_context()
rna <- readRDS("34_regional/tables/rna_adjust_design.rds")$models$RNA_all
marks <- c("me3","ub","k36me2")
fields <- paste0("adult_",rep(marks,each = 2L),"_half",0:1)
np <- reticulate::import("numpy",convert = FALSE)

# 35g.1  Add the nearest flanks before looking farther away ---------------
# At 25, 50 and 75 kb give both sides equal weight. Retain a focal
# bin only if all six adjacent bins also have measurements. For the
# farther pairs keep the same four distance bands as in 35b.
flanking_histones <- function(x,ch) {
    track <- read_contact("P13","ice",ch)
    score <- mean_contact(track$oe,"ctrl")
    start <- x$start %/% 25000L + 1L
    n <- nrow(score)
    stopifnot(all(track$start[start] == x$start))
    observed <- logical(n)
    observed[start] <- TRUE
    signal <- matrix(0,n,length(fields),dimnames = list(NULL,fields))
    signal[start, ] <- as.matrix(x[, ..fields])
    valid <- rep(TRUE,nrow(x))
    terms <- list()
    for (gap in 1:3) {
        left <- pmax(1L,start - gap)
        right <- pmin(n,start + gap)
        valid <- valid & observed[left] & observed[right] & start > gap & start + gap <= n
        for (field in fields) {
            terms[[paste0(field,"_flank",gap)]] <- (signal[left,field] + signal[right,field])/2
        }
    }
    for (band in names(bands)) {
        geometry <- mirror_geometry(start,score,bands[[band]])
        valid <- valid & geometry$count >= length(bands[[band]])/2
        terms[[paste0("n_",band)]] <- geometry$count
        # This sensitivity used single precision in both contact summaries.
        squared <- float32(geometry$actual^2)
        terms[[paste0("contrast_",band)]] <- ordered_sum(squared,np,TRUE)/geometry$denominator
        terms[[paste0("level_",band)]] <- ordered_sum(geometry$level,np,TRUE)/geometry$denominator
        for (field in fields) {
            result <- direction_terms(signal[,field],geometry,np)
            terms[[paste(field,"equal",band,sep = "_")]] <- result$eq
            terms[[paste(field,"actual",band,sep = "_")]] <- result$contact
            terms[[paste(field,"near",band,sep = "_")]] <- result$shift
            terms[[paste(field,"null",band,sep = "_")]] <- result$null
        }
    }
    cat(ch,sum(valid),"eligible of",length(valid),"centers\n")
    cbind(x[, ..position_fields],as.data.table(terms),usable = valid)
}
regions <- rbindlist(lapply(unique(d$chrom),function(ch) flanking_histones(d[chrom == ch],ch)))
for (key in position_fields) stopifnot(all(regions[[key]] == d[[key]]))
saveRDS(regions,file.path(out,"mirror_histone_features.rds"))
extra <- setdiff(names(regions),position_fields)
x <- cbind(d,regions[, ..extra])[usable == TRUE]
cat(nrow(x),"centers for all models\n")

# 35g.2  Exclude the target mark from the adjustment ----------------------
# Predict one half of the histone replicates using the other half at
# partner bins. A pooled level at the center would mix the two halves.
geometry <- paste(rep(c("n","contrast","level"),each = length(bands)),names(bands),sep = "_")
estimates <- gains <- errors <- list()
for (mark in marks) {
    remove <- paste0("adult_",mark,c("_response","_meanrank"))
    covariates <- c(setdiff(history_fields,remove),context_fields,pc_change,rna,context_dna)
    stopifnot(!any(startsWith(covariates,paste0("adult_",mark,"_"))))
    for (half in 0:1) {
        target <- paste0("adult_",mark,"_half",half)
        partner <- paste0("adult_",mark,"_half",1L - half)
        equal <- paste0(partner,"_equal_",names(bands))
        nearby <- paste0(partner,"_flank",1:3)
        models <- tests <- list()
        baseline <- list(distance = c(geometry,equal),local = c(geometry,equal,nearby),
                         combined = c(geometry,equal,nearby,covariates))
        for (key in names(baseline)) {
            models[[key]] <- baseline[[key]]
            for (kind in c("actual","near","null")) {
                name <- paste(key,kind,sep = "_")
                models[[name]] <- c(models[[key]],paste(partner,kind,names(bands),sep = "_"))
                tests[[name]] <- model_pairs(key,name)
            }
        }
        fit <- regional_accuracy(x,setNames(target,mark),models,rbindlist(tests),numerical_order = "release")
        id <- paste(mark,half)
        estimates[[id]] <- cbind(fit$metrics,test_half = half)
        gains[[id]] <- cbind(fit$changes,test_half = half)
        errors[[id]] <- cbind(fit$errors,test_half = half)
    }
}
results <- rbindlist(gains)
print(results[model2 == "combined_actual", .(outcome,test_half,delta_q2,p025,p975,chrom_better)])
write_precise(rbindlist(estimates),file.path(out,"mirror_histone_fit.tsv"))
write_precise(results,file.path(out,"mirror_histone_gains.tsv"))
write_precise(rbindlist(errors),file.path(out,"mirror_histone_errors.tsv"))
cat("Saved histone partner terms and the separate half-sample tests in",out,"\n")
