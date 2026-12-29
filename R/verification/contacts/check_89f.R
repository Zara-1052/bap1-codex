# Rscript verification/contacts/check_89f.R from research/R
# Allow 1e-8 points for effects, rates and omission intervals, an order
# tighter than the original endpoint check. Also allow 5.1e-10 relative
# for 10 significant digits on export. Exact eligibility, signs, threshold
# crossings and the discrete grid maximum in all version-specific keys.
source("verification/contacts/compare.R")
tables <- "89_kinetics/tables"
native <- "verification/contacts/iterations/89/first"
original <- "../investigations/kinetics/results"
checks <- list()
base <- c("direction","selection")
keys <- list(comparison=c(base,"version"),omissions=c(base,"chrom"),
             by_group=c(base,"version","early","late","sex"))
for (stage in names(keys)) {
  filename <- paste0(stage,".tsv.gz")
  actual <- fread(file.path(tables,filename),na.strings="NA")
  for (folder in c(native,original)) {
    recorded <- fread(file.path(folder,filename),na.strings="NA")
    label <- paste(stage,basename(folder))
    stopifnot(setequal(names(actual),names(recorded)))
    checks[[label]] <- check_columns(actual,recorded,label,keys[[stage]],tolerance=1e-8,
      relative=if(folder==original)5.1e-10 else 0,exact=c("n_min","n_max","within","peak_time"))
    fields <- grep("error|err|resid|_lo$|_hi$|^adult_|^early_|^amount_h$|^composition_h$|_normal$|_mutant$",
                   names(actual),value=TRUE)
    signs <- function(x) cbind(x[,..key],x[,lapply(.SD,sign),.SDcols=fields])
    key <- keys[[stage]]
    checks[[paste(label,"direction")]] <- check_columns(signs(actual),signs(recorded),
                                      paste(label,"signs and interval endpoints"),key)
  }
}
write_comparisons(checks,"89f.tsv")
