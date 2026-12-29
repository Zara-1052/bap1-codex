# Rscript verification/rna/check_94c06_08.R in mariner_env from research/R.
source("verification/rna/chip_checks.R")
source("94_chipseeker/population.R")
checks <- list()
for (bins in c("fine","coarse")) {
  path <- paste0("fractions_",bins,".tsv.gz")
  checks[[bins]] <- check_chip(path,read_summary(path),read_ref(path),keys=c(comparison_fields,"cls","category"))
}
checks$widths <- check_chip("widths",read_summary("peak_widths.tsv"),read_ref("peak_widths.tsv"),
                         keys=c("label","cls"))
path <- "contrasts.tsv.gz"
x <- read_summary(path)
y <- read_ref(path)
keys <- c(comparison_fields,"category","bins")
checks$contrasts <- check_chip("direct contrasts",x,y,keys,tol=1e-10)
limits <- grep("_(hi|lo)$",names(y),value=TRUE)
# Sign flips of an interval endpoint change the resolution statement.
classify <- function(d) {
  selected <- d[keys]
  selected[limits] <- lapply(d[limits],sign)
  selected
}
checks$limits <- check_chip("interval exclusions",classify(x),classify(y),keys,tol=0)
path <- "fold_by_category.tsv"
checks$fold <- check_chip(path,read_summary(path),read_ref(path),c(comparison_fields,"category"),
                            tol=1e-10)
source <- file.path(earlier,"models_checked")
old <- read_ref("deleted.tsv.gz",source)
draws <- data.table::rbindlist(list(read_summary("contrast_omissions.tsv.gz"),
                                  read_summary("fold_deletions.tsv")),use.names=TRUE,fill=TRUE)
checks$omissions <- check_chip("all single chromosome omissions",draws,old,c(keys,"statistic"),tol=1e-10)
# The independently extracted workbooks expose the two concentrations.
reference <- list()
for (label in later) {
  x <- read_frame(file.path(verifier,"inputs",paste0(label,".parquet")))
  y <- x[x$seqnames %in% primary,]
  z <- sign(y$Fold)!=sign(y$Conc_mut-y$Conc_ctrl)
  reference[[label]] <- data.frame(label,n=nrow(y),different=sum(z),called=sum(z & y$FDR<.05))
}
x <- read_summary("concentration_comparison.tsv")
sums <- aggregate(cbind(n,sign_changes,called_sign_changes)~label,x,sum)
names(sums) <- c("label","n","different","called")
checks$concentrations <- check_chip("reported versus direct sign",sums,do.call(rbind,reference),"label")
finish_chip(checks,"06_08")
