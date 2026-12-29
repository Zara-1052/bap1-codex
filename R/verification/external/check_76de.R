# Rscript verification/external/check_76de.R
# Exact display order within each estimate, two decimal labels and
# genomic group counts. The technical comparison tolerance applies
# to raw points, endpoints and the corrected 2x2 solutions. Retention
# probabilities allow 2e-15 absolute error in means of dozens of bases.
source("verification/core/compare.R")
source("76_tet_controls/technical_effects.R")
data.table::setDTthreads(1L)
folder <- "../investigations/tet_reference/results"
tests <- list()
expected <- read_tsv(file.path(folder,"technical_plot.tsv"))
actual <- read.delim(file.path(control_tables,"technical_plot.tsv"),colClasses=c(annotation="character"))
labels <- c("delta_h_wt1","delta_h_wt2","delta_h","delta_clip","delta_pub")
window <- c("core","flank","spatial","body")
i <- match(actual$signal,labels)
j <- match(actual$window,window)
stopifnot(nrow(actual)==20L,!anyDuplicated(data.frame(i,j)),!anyNA(i),!anyNA(j),
          all(actual$y==j-1L+c(-.122,.122,-.244,0,.244)[i]),
          all(actual$panel==ifelse(i<=2L,"A","B")),
          all(actual$lo>= -4.5),all(actual$hi<ifelse(i<=2L,9,13)),
          all(actual$regions==ifelse(j==4L,764L,4744L)))
aligned <- actual[order(i,j), ]
stopifnot(all(aligned$annotation==sprintf("%+.2f",expected$estimate)))
tests$figure <- compare_tables(aligned[names(expected)],expected,"control plot",NULL,
                      c("estimate","lo","hi"),2e-11)
rates <- read_tsv(file.path(control_tables,"spike_rates.tsv"))
results <- read_tsv(file.path(control_tables,"spike_sensitivity.tsv.gz"))
model <- readRDS(file.path(control_tables,"response_matrices.rds"))
for (tag in c("WT1","WT2","both")) {
  measured <- if (tag=="both") rates else rates[rates$sample %in% c("TK",tag), ]
  tests[[paste(tag,"rates")]] <- compare_tables(measured,file.path(folder,paste0("spike_",tag,"_rates.tsv")),
                 paste(tag,"control rates"),c("sample","run","assay","key","state"),"rate",2e-15)
  tests[[tag]] <- compare_tables(results[results$control==tag, ],
              file.path(folder,paste0("spike_",tag,"_sensitivity.tsv.gz")),paste(tag,"sensitivity"),
              c("control","mode","layer","weight","group","window","correction"),
              c("delta_h","lo","hi"),2e-11)
}
# Use the closed-form inverse as an independent check on solve().
# A one-unit pure M or H state should map to its own axis.
matrices <- lapply(names(model),function(key) {
  fit <- model[[key]]
  a <- fit$coefficients
  inverse <- matrix(c(a[2,2],-a[2,1],-a[1,2],a[1,1]),2L)/
         (a[1,1]*a[2,2]-a[1,2]*a[2,1])
  data.frame(key,condition=fit$condition,error=max(abs(inverse-fit$inverse)),
            identity=max(abs(fit$inverse %*% a-diag(2))))
})
check <- do.call(rbind,matrices)
stopifnot(nrow(check)==18L,max(check$condition)<10,max(check$error)<2e-15,max(check$identity)<2e-15)
data.table::fwrite(check,"verification/external/76e_inverse.tsv",sep="\t")
save_comparison(do.call(rbind,tests),"verification/external/76de.tsv")
