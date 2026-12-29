# Rscript verification/external/check_56mx0102.R
source("56_mixtures/mature_classes.R")
source("verification/external/direction_checks.R")
stage <- "atlas_linear"
rows <- lapply(c("both","0","1"),function(which) {
  data <- readRDS(file.path(mixture_folder,paste0("profile_sites_",which,".rds")))
  x <- data$sets[c(profile_keys,"split","n")]
  x$split <- as.integer(x$split)
  x$size <- lengths(data$site)
  x$sha <- vapply(data$site,function(i) direction_hash(i-1L),"")
  stopifnot(all(x$n==x$size),min(data$sets$minimum_omit)>=80L)
  x
})
checks <- list()
checks$sites <- compare_tables(do.call(rbind,rows),read_tsv(file.path(direction_checks,stage,"sites.tsv")),
                       "class support",c(profile_keys,"split"))
# Source unsupported export contains only a blank line. The R table
# adds column names so filtering can proceed on the empty set.
stopifnot(all(trimws(readLines(file.path(original_direction,"atlas_unsupported.tsv")))==""),
          nrow(read_tsv(file.path(mixture_folder,"atlas_unsupported.tsv")))==0L)
# Each R fit was tested by direct QR at 1e-7. Use a tighter 1e-8
# for fitted effects and bounds plus exact support and ordinals.
checks$profiles <- direction_file("atlas_profiles",stage,c(profile_keys,"split","omit","outcome"),
              1e-8,exact="n",folder=mixture_folder)
checks$effects <- direction_file("atlas_slopes",stage,c(profile_keys,"measurement"),
              1e-8,exact=c("n_min","n_max"),signed=c("value","lo","hi"),folder=mixture_folder)
checks$omissions <- direction_file("atlas_slopes_omitted",stage,c(profile_keys,"measurement"),
              1e-8,folder=mixture_folder)
save_comparison(do.call(rbind,checks),"verification/external/56mx0102.tsv")
