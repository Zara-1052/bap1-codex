# Rscript verification/contacts/trace_66i1.R
# Identify the first arithmetic differences in the two emseq tile
# predictions that round to adjacent float32 numbers in the R analysis.
source("verification/contacts/compare.R")
source("66_noncg/prediction_inputs.R")
source("66_noncg/chromosome_prediction.R")
folder <- "66_noncg/predictions"
np <- reticulate::import("numpy", convert = FALSE)
name <- "tile_emseq_primary.parquet"
original <- read_parquet(file.path("/data2/codex/work/retained/noncg/predictions",name))
current <- read_parquet(file.path(folder,name))
models <- prediction_models("emseq","primary")
original_fields <- names(models)
d <- predictor_panel("tile")
selected <- readRDS(file.path(folder,"tile_training.rds"))$fits[["emseq 2"]]
x <- d[selected$rows]
stopifnot(all(x$start == current$start), all(x$chr == current$chr), all(x$target == current$target))
# Apply the source library's vector logarithms only. The integer and
# single-precision inputs remain the R panel measurements throughout.
contrasts <- list(gene_overlaps = array_from_file(np$log1p(1 * x$overlap_gene)),
                  cg_saturation = array_from_file(np$log1p(x$cg_perkb)),
                  logwidth = array_from_file(np$log(1 * x$width)))
logarithm <- rbindlist(lapply(names(contrasts), function(field) {
    delta <- abs(x[[field]] - contrasts[[field]])
    i <- which.max(delta)
    data.table(field, changed = sum(delta > 0), max_abs = delta[i],
               chr = x$chr[i], start = x$start[i], R = x[[field]][i], archived_math = contrasts[[field]][i])
}))
print(logarithm)
write_precise(logarithm,"verification/contacts/66i1_logarithms.tsv")
differing <- rbindlist(lapply(original_fields,function(model) {
    index <- which(current[[model]] != original[[model]])
    if (!length(index)) return(NULL)
    data.table(model, index, chr = x$chr[index], start = x$start[index], end = x$end[index],
               R = current[[model]][index], original = original[[model]][index])
}))
print(differing)
predict_again <- function(d, model, y) {
    hold <- crossfit_genome(d, model,"target")
    full <- hold$predicted
    # Recreate the final multiplication in the original BLAS without
    # altering the fit, so the two operations can be examined separately.
    matrix_order <- full
    for (i in 1:5) {
        z <- hold$audit[[i]]
        index <- which(d$fold5 == i - 1L)
        for (name in names(model)) {
            fields <- model[[name]]
            j <- match(fields,z$columns)
            a <- as.matrix(d[index, ..fields])
            a <- sweep(sweep(a,2,z$mean[j]),2,z$sd[j],"/")
            b <- z$fits[[name]]$beta
            matrix_order[[name]][index] <- z$response_mean + array_from_file(np$matmul(a,np$atleast_1d(unname(b))))
        }
    }
    rbindlist(lapply(names(full), function(k) {
        i <- which(y[[k]] != current[[k]])
        if (!length(i)) return(NULL)
        data.table(model = k,index = i, value = full[[k]][i], original_BLAS = matrix_order[[k]][i],
                   changed_vs_archive = sum(float32(full[[k]]) != y[[k]]),
                   BLAS_changed_vs_archive = sum(float32(matrix_order[[k]]) != y[[k]]))
    }))
}
results <- list()
results$native <- predict_again(x,models,original)
for (field in logarithm[changed > 0,field]) {
    x[, (field) := contrasts[[field]]]
    results[[field]] <- predict_again(x,models,original)
}
tab <- merge(rbindlist(results,idcol = "through"),differing,by = c("model","index"),sort = FALSE)
tab[, midpoint := (R + original) / 2]
print(tab,digits = 17)
write_precise(tab,"verification/contacts/66i1_precision_trace.tsv")
stopifnot(all(float32(tab[through == "native",value]) == tab[through == "native",R]))
