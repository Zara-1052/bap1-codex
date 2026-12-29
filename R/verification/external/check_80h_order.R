# Rscript verification/external/check_80h_order.R
# Reconcile both arithmetic choices without moving either bound.
# The same regional table, fold memberships and penalties feed both.
source("verification/core/compare.R")
source("shared/precision.R")
source("80_discordance/regional_ridge.R")
path <- "80_discordance"
old <- file.path(path,"native_ridge")
by_model <- c("mode","cohort","outcome","comparison")
a <- read_tsv(file.path(old,"linear_blocks.tsv.gz"))
b <- read_tsv(file.path(discord_tables,"linear_blocks.tsv.gz"))
key <- c(by_model,"chrom")
stopifnot(identical(a[key],b[key]))
large <- which(abs(a$without_sse-b$without_sse)>2e-9+1e-11*abs(b$without_sse))
audit <- a[large,key]
audit$native <- a$without_sse[large]
audit$source <- b$without_sse[large]
audit$difference <- audit$native-audit$source
print(audit)
write_precise(audit,"verification/external/80h_sse_changes.tsv")
a <- read_tsv(file.path(old,"linear_results.tsv"))
b <- read_tsv(file.path(discord_tables,"linear_results.tsv"))
stopifnot(identical(a[by_model],b[by_model]),all(a$better==b$better),
   all(sign(a$delta)==sign(b$delta)),all((a$genome_lo>0)==(b$genome_lo>0)),
   all((a$genome_hi<0)==(b$genome_hi<0)))
print(max(abs(a$delta-b$delta)))
write_precise(data.frame(a[by_model],native=a$delta,source=b$delta,change=a$delta-b$delta),
           "verification/external/80h_gain_changes.tsv.gz")
# Localize the largest held prediction difference, then step from
# training means to centered moments and the solve on the same rows.
sets <- prediction_sets("rank","without_genes","linear")
d <- region_cohort(model_input(),"without_genes",sets$fields,sets$outcomes)
tr <- d$chrom!="chr17"
x <- as.matrix(d[sets$fields])
y <- as.matrix(d[sets$outcomes])
file <- "rank_without_genes_main.rds"
a <- readRDS(file.path(old,"ridge",file))$chr17
b <- readRDS(file.path(path,"ridge",file))$chr17
stats <- data.frame(term=names(a$xm),R_center=a$xm,old_center=b$xm,
               R_SS=a$squared_norm,old_SS=b$squared_norm)
print(head(stats[order(-abs(stats$R_center-stats$old_center)), ]))
write_precise(stats,"verification/external/80h_centers.tsv")
name <- "all_early_DNA_no_U"
observed <- y[!tr,"adult_share"]
at <- which(d$start[!tr]==16350000L)
X <- x[tr, ,drop=FALSE]
Y <- y[tr, ,drop=FALSE]
groups <- rownames(b$coefficients[[name]])
np <- reticulate::import("numpy",convert=FALSE)
steps <- lapply(1:4,function(j) {
  f <- if (j==1L) a else b
  if (j<4L) {
    xx <- sweep(X,2,f$xm,"-")
    yy <- sweep(Y,2,f$ym,"-")
    if (j<=2L) {
      gram <- crossprod(xx)
      rhs <- crossprod(xx,yy)
    } else {
      xx <- np$ascontiguousarray(xx)
      gram <- array_from_file(np$matmul(xx$T,xx))
      rhs <- array_from_file(np$matmul(xx$T,np$ascontiguousarray(yy)))
    }
    i <- match(groups,names(f$xm))
    mat <- gram+diag(.02*diag(gram))
    beta <- solve(mat[i,i],rhs[i, ])
    rownames(beta) <- groups
    colnames(beta) <- colnames(Y)
    f$coefficients[[name]] <- beta
    f$order <- "R"
  }
  yp <- predict_centers(x[!tr, ,drop=FALSE],f)[[name]][,"adult_share"]
  data.frame(step=c("native","source centers","source crossproducts","source solve and projection")[j],
       chr="chr17",start=16350000L,prediction=yp[at],observed=observed[at],sse=sum((yp-observed)^2))
})
print(do.call(rbind,steps))
write_precise(do.call(rbind,steps),"verification/external/80h_steps.tsv")
