# 66_noncg/section_66k3_tile_regressions.R
# Does the within-tile GST slope for CAC change more than the slope for CTC?
# Unit  a per-library motif coefficient, then a genotype difference within preparation
# Inputs  66k1 track identities and all chromosome crossproducts from 66k2
# Outputs  66_noncg/tables/intratile_{library,contrasts}.tsv.gz,
#          intratile_fit.rds and intratile_solve.tsv
# Working directory  research/R. Rscript 66_noncg/section_66k3_tile_regressions.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
source("20_fragments/library_contrasts.R")
setDTthreads(1L)
folder <- "66_noncg/motifs"
out <- "66_noncg/tables"
meta <- fread(file.path(out,"intratile_tracks.tsv"),colClasses = c(batch = "character"))
autosomes <- paste0("chr",1:19)
totals <- lapply(autosomes,function(ch) readRDS(file.path(folder,paste0(ch,".rds"))))
design <- c("tracks","width","score","subset","selector")
rows <- rbindlist(lapply(totals,"[[","records"))
models <- unique(rows[,..design])
counts <- c("n_low","n_candidate_low","segments_low","n_high","n_candidate_high","segments_high")

# 66k3.1  Fit a joint regression on the 13 motif counts
# An exact zero column is expected after excluding subsegments with CpGs.
# Use the symmetric pseudoinverse with the original relative cutoff.
fit_motifs <- function(key) {
    xx <- lapply(totals,function(ch) ch$matrices[[paste0(key,"_xx")]])
    xy <- lapply(totals,function(ch) ch$matrices[[paste0(key,"_xy")]])
    xtx <- Reduce("+",xx)
    xty <- Reduce("+",xy)
    solve_profile <- function(i) {
        a <- if (i == 0L) xtx else xtx - xx[[i]]
        b <- if (i == 0L) xty else xty - xy[[i]]
        s <- eigen(a,symmetric = TRUE)
        keep <- abs(s$values) > 1e-12 * max(abs(s$values))
        q <- s$vectors[,keep,drop = FALSE]
        beta <- q %*% (crossprod(q,b) / s$values[keep])
        dimnames(beta) <- dimnames(b)
        gap <- abs(a %*% beta - b)
        stopifnot(all(gap <= 1e-6 + 1e-6 * abs(b)))
        list(beta = beta,rank = sum(keep),error = max(gap))
    }
    fits <- lapply(0:19,solve_profile)
    detail <- data.table(omitted = c("none",autosomes),rank = vapply(fits,"[[",1L,"rank"),
                    max_error = vapply(fits,"[[",0,"error"))
    list(beta = lapply(fits,"[[","beta"),checks = detail)
}
motif_terms <- function(beta,no_cg) {
    other <- c("CAG","CAA","CTC","CAT","CCC")
    z <- matrix(beta["CAC",],nrow = length(other),ncol = ncol(beta),byrow = TRUE) - beta[other,]
    rownames(z) <- paste0("CAC_minus_",other)
    if (no_cg) beta <- beta[rownames(beta) != "CG",]
    rbind(beta,z)
}

# 66k3.2  Form a contrast of coefficients inside each library
# The high-minus-low estimate subtracts one fitted motif slope from
# another. Keep the same sample across the two independently chosen tails.
results <- diagnostics <- list()
for (i in seq_len(nrow(models))) {
    model <- models[i]
    group <- rows[model,on = design]
    assays <- if (model$tracks == "gst_only") meta[mark == "gst"] else meta
    fit <- list()
    for (sign in c(-1L,1L)) {
        id <- if (sign < 0) "low" else "high"
        records <- group[direction == sign]
        key <- unique(records$key)
        stopifnot(length(key) == 1L,nrow(records) == 19L,setequal(records$chr,autosomes))
        fields <- paste0(c("n_","n_candidate_","segments_"),id)
        model[, (fields) := .(sum(records$n_tile),sum(records$n_candidate),sum(records$n_segment))]
        analysis <- fit_motifs(key)
        diagnostics[[key]] <- analysis$checks
        fit[[id]] <- lapply(analysis$beta,motif_terms,no_cg = model$subset == "zero_CG")
    }
    fit$difference <- Map("-",fit$high,fit$low)
    for (level in names(fit)) {
        beta <- fit[[level]]
        terms <- rownames(beta[[1]])
        stopifnot(identical(colnames(beta[[1]]),assays$track))
        x <- assays[rep(seq_len(.N),each = length(terms)),.(stage,mark,track,condition,batch,replicate,role)]
        x[, motif := rep(terms,times = nrow(assays))]
        x[, level := level]
        x[, (c("estimate",autosomes)) := lapply(beta,as.vector)]
        results[[paste(i,level)]] <- cbind(x,model)
    }
}
checks <- rbindlist(diagnostics,idcol = "key")
write_precise(checks,file.path(out,"intratile_solve.tsv"))
data <- rbindlist(results)
write_precise(data[,setdiff(names(data),autosomes),with = FALSE],file.path(out,"intratile_library.tsv.gz"))
saveRDS(data,file.path(out,"intratile_fit.rds"))

# 66k3.3  Estimate mutant minus control and enumerate within-batch labels
# Chromosome deletions vary the measured genome. The ordinary t interval
# and permutation sensitivity instead vary assumptions about the libraries.
compare_assays <- function(x) {
    identity <- unique(x[,.(track,condition,batch)])
    keys <- c(design,counts,"level","motif")
    codes <- unique(x[,..keys])
    codes[, id := .I]
    x <- codes[x,on = keys]
    wide <- dcast(x,id ~ track,value.var = "estimate")
    y <- t(as.matrix(wide[,identity$track,with = FALSE]))
    stopifnot(!anyNA(y),identical(codes$id,wide$id))
    mutant <- identity$condition == "mut"
    n <- sum(mutant)
    X <- cbind(intercept = 1,mutant = as.integer(mutant))
    if (uniqueN(identity$batch) > 1L) X <- cbind(X,model.matrix(~factor(batch),identity)[,-1,drop = FALSE])
    iv <- solve(crossprod(X))
    beta <- iv %*% t(X) %*% y
    df <- nrow(X)-ncol(X)
    change <- beta[2,]
    stopifnot(max(abs(change - (colMeans(y[mutant,,drop = FALSE]) - colMeans(y[!mutant,,drop = FALSE])))) < 1e-8)
    half <- if (df > 0L) qt(.975,df)*sqrt(colSums((y-X %*% beta)^2)*iv[2,2]/df) else rep(NA_real_,length(change))
    allocations <- balanced_assignments(identity$batch,mutant)
    simulated <- crossprod((2*allocations - 1)/n,y)
    probability <- colMeans(sweep(abs(simulated),2L,abs(change)-1e-12,">="))
    values <- as.matrix(x[,..autosomes])
    omit <- rowsum(values * ifelse(x$condition == "mut",1/n,-1/n),x$id)
    stopifnot(identical(as.integer(rownames(omit)),codes$id))
    codes[, id := NULL]
    cbind(codes,data.table(n_per_genotype = n,df,estimate = change,lo = change-half,hi = change+half,
          perm_p = probability,perm_N = ncol(allocations),min_leave_chr = matrixStats::rowMins(omit),
          max_leave_chr = matrixStats::rowMaxs(omit),jack_se = sqrt(18*rowMeans((omit-rowMeans(omit))^2))))
}
stages <- unique(data[,.(stage,mark)])
effects <- list()
for (i in seq_len(nrow(stages))) {
    label <- stages[i]
    assays <- data[stage == label$stage & mark == label$mark]
    batches <- list(primary = assays[role == "primary"])
    if (label$stage == "adult" && label$mark == "gst") batches <- c(batches,split(assays,assays$batch))
    tests <- rbindlist(lapply(batches,compare_assays),idcol = "batch")
    effects[[i]] <- cbind(label,tests)
}
contrast <- rbindlist(effects)
print(contrast[width == 200 & tracks == "all_assays" & score == "ratio" & subset == "all" &
       level == "difference" & selector == "emseq_CAother" & motif == "CAC_minus_CTC",
       .(stage,mark,batch,n_high,n_low,estimate,lo,hi,perm_p)])
write_precise(contrast,file.path(out,"intratile_contrasts.tsv.gz"))
cat("Saved",nrow(data),"library slopes and",nrow(contrast),"genotype tests in",out,"\n")
