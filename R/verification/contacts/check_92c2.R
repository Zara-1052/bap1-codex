# Rscript verification/contacts/check_92c2.R
source("verification/contacts/compare.R")
p <- "92_provenance/tables/time"
u <- "../reviews/opus_audit/upstream"
x <- fread(file.path(p,"element_comparison.tsv.gz"))
checks <- list()
paths <- c(half="22_ubiquitin/tables/historical/temporal/element_effects.tsv.gz",
           pair_min=file.path(u,"results/temporal_fullpairs/element_effects.tsv.gz"))
for (k in names(paths)) {
    b <- fread(paths[k])
    checks[[k]] <- check_columns(x[release==k],b,paste(k,"element levels"),
                               keys="id",tolerance=1e-11,exact="base_ok")
}
b <- fread(file.path(u,"results/temporal_fullpairs_compare.tsv"),skip=3L,header=FALSE)
a <- fread(file.path(p,"comparison_pair_min.tsv"))
terms <- c("n","adult_ub_heldout","adult_ac_heldout","p12_ub","p12_ac","ctrl_dev_ub","ctrl_dev_ac")
for (i in 1:3) {
    key <- c("half","pair_min","difference")[i]
    d <- b[,c(1L,2:8+7L*(i-1L)),with=FALSE]
    setnames(d,c("group",terms))
    d <- melt(d,id.vars="group",variable.name="quantity",value.name=key,variable.factor=FALSE)
    checks[[paste0("change_",key)]] <- check_columns(a,d,paste("temporal groups",key),
                      keys=c("group","quantity"),tolerance=1e-11)
}
lines <- readLines(file.path(u,"logs/temporal_compare.log"))
logged <- strsplit(grep("element-level Pearson",lines,value=TRUE)," ")
prior <- rbindlist(lapply(logged,function(x) data.table(quantity=x[1],r=as.numeric(x[8]),
                                                       difference=as.numeric(x[11]))))
stopifnot(!anyNA(prior))
levels <- fread(file.path(p,"element_agreement.tsv"))
levels[,`:=`(r=round(r,4),difference=round(difference,4))]
checks$elements <- check_columns(levels[sites=="all"],prior,"all element correlations",keys="quantity")
write_comparisons(checks,"92c2.tsv")
