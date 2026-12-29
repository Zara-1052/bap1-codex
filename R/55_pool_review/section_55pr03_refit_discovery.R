# 55_pool_review/section_55pr03_refit_discovery.R
# Which controls may calibrate an observed gain after exchanging adult labels?
# Unit: one screened site under a choice of the two early and two adult discovery pools.
# Inputs: complete 55pr01 grid.
# Outputs: calibrated/normal_*.rds, tables/calibration_designs.tsv and an illustrative coefficient matrix.
# Working directory: research/R
# Rscript 55_pool_review/section_55pr03_refit_discovery.R

source("55_pool_review/calibrated_labels.R")
folder <- "55_pool_review/calibrated"
dir.create(folder,showWarnings=FALSE)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
grid <- read_grid()
design <- expand.grid(male=0:1,female=0:1,adult=1:2,P12=1:2)

# 1. Keep P12 labels fixed. The adult discovery pair in each sex
# can exchange labels. Rebuild gain eligibility over the full grid
# including unmarked windows, and refit from those new observations.
train_assignment <- function(j) {
  e <- design$P12[j]
  a <- design$adult[j]
  f <- design$female[j]
  m <- design$male[j]
  discovery <- c(slots(e),8L+slots(a)+4L*c(f,m))
  young <- by_pair("P12",integer(4))[slots(3L-e),]
  adult <- by_pair("adult",integer(4))[slots(3L-a),]
  targets <- unname(c(young[,1],as.vector(t(adult))))
  stopifnot(length(targets)==6,!anyDuplicated(c(discovery,targets)))
  screen <- as.matrix(grid[paste0("total",discovery-1L)])
  change <- rowMeans(screen[,3:4])-rowMeans(screen[,1:2])
  rows <- which(change>=20)
  x <- grid[rows,]
  name <- paste0("normal_",e,a,"_",f,m)
  estimates <- crossfit_state(x,discovery,targets)
  # 2. Retain the actual eligible identities, fold models and
  # prediction matrix. No matching or test effects enter this step.
  if (j==1L) {
    first <- estimates$models[[1]]
    write_precise(data.frame(term=rownames(first$beta),center=first$center,scale=first$spread,
              first$beta,row.names=NULL),file.path(pool_tables,"example_fold.tsv"))
  }
  file <- file.path(folder,paste0(name,".rds"))
  saveRDS(c(list(rows=rows,discovery=discovery,targets=targets),estimates),file)
  cat(name,length(rows),"training and prediction sites,",sum(x$disjoint),"disjoint arm sites\n")
  data.frame(name,P12=e,adult=a,female=f,male=m,n=length(rows),eligible=sum(x$disjoint),
       training_columns=paste(discovery,collapse=","),target_columns=paste(targets,collapse=","))
}
records <- parallel::mclapply(seq_len(nrow(design)),train_assignment,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(records,is.data.frame,TRUE))
if (length(bad)) stop("Calibration ",bad[1]," ",records[[bad[1]]])
models <- dplyr::bind_rows(records)
print(models)
write_precise(models,file.path(pool_tables,"calibration_designs.tsv"))
cat("Saved 16 designs in",folder,"\n")
