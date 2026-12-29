# Rscript verification/external/check_47i.R
# Check band assignments with a separate qcut on the original inputs.
# The group summary uses ten significant digits. Permit one step in the
# last digit and 1e-12 absolute for interpolation near zero.
source("verification/core/compare.R")
source("shared/decimal_input.R")
path <- "47_progression/tables"
ref <- "../investigations/progression/results"
keys <- c("panel","metric","test_batch","group")
bands <- read_tsv(file.path(path,"split_bands.tsv"))
checks <- list(bands=compare_tables(bands,file.path(ref,"split_bands.tsv"),"split_bands",keys,
    numeric_fields=c("age","observed","q10","q90"),atol=1e-12,rtol=1e-9))
members <- read_tsv(file.path(path,"band_members.tsv.gz"))
pd <- reticulate::import("pandas",convert=FALSE)
for (p in c("grid","genes","long")) for (m in c("share","total")) for (k in 1:2) {
  x <- tsv_decimal(file.path(ref,paste0(p,"_",m,".tsv.gz")))
  age <- x$ac+c(.5,-.5)[k]*x$ctrl_batch-x$yc
  group <- as.integer(array_from_file(pd$qcut(as.array(age),20L,labels=FALSE)))+1L
  y <- data.frame(panel=p,metric=m,test_batch=k,id=x$id,chrom=x$chrom,group,age,delta=x[[paste0("B",k)]])
  z <- subset(members,panel==p & metric==m & test_batch==k)
  tag <- paste(p,m,k,sep="_")
  checks[[tag]] <- compare_tables(z,y,tag,numeric_fields=c("age","delta"),atol=1e-12)
}
stopifnot(all(abs(bands$observed[bands$panel=="grid"]+.0)<=5.35),
          all(bands$observed[bands$panel=="grid"]<=2.15))
plot <- read_tsv(file.path(path,"plotted_accuracy.tsv"))
models <- c("maturation","earlier","joint_independent","chemistry","chemistry_dev","chemistry_plus")
x <- subset(read_tsv(file.path(ref,"holdout_accuracy.tsv")),
            panel %in% c("genes","grid") & metric %in% c("share","total") & model %in% models)
x$row <- 7-match(x$model,models)+ifelse(x$metric=="share",.15,-.15)
x$region <- ifelse(x$panel=="genes","Coding gene bodies","25 kb windows")
keys <- c("panel","metric","model","test_batch")
checks$scores <- compare_tables(plot,x,"plotted_accuracy",keys,setdiff(names(x),c(keys,"row","n","region")),1e-8,1e-8)
save_comparison(do.call(rbind,checks),"verification/external/47i.tsv")
