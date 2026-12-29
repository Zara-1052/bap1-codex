# Rscript verification/external/check_56mx09.R
# Repeat the independent HDF5 lookup. The corresponding R route
# re-pools the nucleus records in 60e. This comparison uses the
# retained atlas grid and its own class and half attributes.
source("56_mixtures/marked_groups.R")
source("verification/external/direction_checks.R")
source_folder <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/atlas/dyads")
tiles <- tile_input()
regrouped <- readRDS(file.path(mixture_folder,"regrouped_sites.rds"))
original <- read_npz(file.path(source_folder,"coordinates.npz"))
key <- tiles$sites$chrom*2^28+tiles$sites$pos
slot <- match(key,original$all_cg[original$keep])
stopifnot(!anyNA(slot),all(slot==regrouped$slot))
h5 <- reticulate::import("h5py",convert=FALSE)
np <- reticulate::import("numpy",convert=FALSE)
hdf_class <- function(label,half) {
  filename <- file.path(source_folder,paste0(label,"_",half,".h5"))
  h <- h5$File(filename,"r")
  on.exit(h$close())
  stopifnot(reticulate::py_to_r(h$attrs$get("Category"))==label,
            reticulate::py_to_r(h$attrs$get("Half"))==half)
  x <- array_from_file(np$asarray(h[["reads"]]))[slot,]
  observed <- read_half(label,half)
  stopifnot(all(x==observed[,1,]+observed[,2,]))
  x
}
classes <- reference_twelve()
count_data <- lapply(classes,function(name) {
  both <- hdf_class(name,0L)+hdf_class(name,1L)
  cat(name,nrow(both),"merged positions identical\n")
  100*both[,1]/both[,2]
})
names(count_data) <- classes
level <- cbind(do.call(cbind,count_data),tiles$external)
checks <- list()
for (name in names(regrouped$sets)) {
  labels <- if (name=="all_lab") character() else
             if (startsWith(name,"shared7")) reference_seven else classes
  if (endsWith(name,"external")) labels <- c(labels,external_controls)
  test <- regroup_amounts(tiles,level,labels)
  expected <- regrouped$sets[[name]]
  stopifnot(identical(test$site,expected$site),identical(test$window,expected$window))
  table <- function(z) data.frame(measure=names(z$values),value=unname(z$values))
  checks[[name]] <- compare_tables(table(test),table(expected),name,"measure")
}
# Both discrepancies measure error against the printed 11-digit
# table. The values come from different reductions. Allow 1e-10 for
# regrouping a mean and independently require the source bound 1e-7.
checks$reported <- direction_file("mature_verified","check_gain","profile",
                    1e-10,exact="features",folder=mixture_folder)
direct <- read_tsv(file.path(mixture_folder,"independent_levels.tsv"))
stopifnot(max(abs(direct$difference))<1e-7,all(abs(direct$original_precision-direct$merged)<1e-7))
save_comparison(do.call(rbind,checks),"verification/external/56mx09.tsv")
