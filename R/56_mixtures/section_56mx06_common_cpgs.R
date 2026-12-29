# 56_mixtures/section_56mx06_common_cpgs.R
# How different are class profiles on shared windows or identical CpGs?
# Unit: a mean across the contributing CpGs in a 500 bp window.
# Inputs: 56mx05 tile_inputs.rds and class_amounts_<half>.rds.
# Outputs: 56_mixtures/windows/<half>_<profile>.rds and tables/window_support.tsv.
# Working directory: research/R
# Rscript 56_mixtures/section_56mx06_common_cpgs.R

suppressPackageStartupMessages(library(dplyr))
source("56_mixtures/common_positions.R")
dir.create(grid_folder,showWarnings=FALSE)
tiles <- tile_input()
classes <- reference_twelve()
row <- tiles$sites$window
n <- tiles$windows$n
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))

# 1. Follow a shared position through three classes. A dyad with
# no reads in one required class fails the common test even when
# the other two have many reads. The seven-class comparison requires
# every laboratory pool and all seven higher-coverage cell classes.
counts <- class_input("all")
fraction <- 100*counts$total/counts$depth
covered <- rowSums(counts$depth[,reference_seven]==0L)==0L
one <- row[which(covered & tiles$windows$flag_both[row])[1]]
i <- which(row==one)
print(data.frame(tiles$sites[i,],fraction[i,c("Granule","Bergmann","Purkinje")],shared=covered[i]))
first <- identical_dyads(cbind(tiles$lab,fraction[,reference_seven]),row)
print(first$level[one,])
stopifnot(first$count[one]==sum(covered[i]))

# 2. Pooling nuclei and then calculating one percentage per dyad
# preserves different coverage in each cell class. Record one grid
# per distinct level definition. Extra depth and weighting choices
# in the next section can reuse the same window measurements.
estimate_half <- function(half) {
  calls <- if (half=="all") counts else class_input(half)
  cell <- 100*calls$total/calls$depth
  all_levels <- cbind(tiles$lab,tiles$external,cell)
  means <- covered_means(all_levels,row)
  stopifnot(all(means$count[,mature_libraries]==n))
  save_grid <- function(label,data) {
    keep <- data$eligible
    stopifnot(nrow(data$level)==length(n),length(keep)==length(n))
    saveRDS(data,file.path(grid_folder,paste0(half,"_",label,".rds")),compress=FALSE)
    data.frame(half,profile=label,windows=sum(keep),dyads=sum(data$dyads[keep]),
       minimum_coverage=sum(data$count[keep]),at_least_three=sum(data$count>=3L),
       identical_sites=if (is.null(data$shared)) NA_integer_ else length(data$shared))
  }
  inventory <- list()
  for (size in c("12","7")) {
    required <- if (size=="12") classes else reference_seven
    columns <- c(mature_libraries,required)
    window <- window_profile(means$level[,columns],means$count[,columns],n)
    inventory[[paste0("window",size)]] <- save_grid(paste0("window",size),window)

    # 3. At sites shared with an external study, assess how much an
    # additive correction for different positions changes class means.
    if (half=="all") for (reference in external_controls) {
      name <- paste0("window",size,"_",reference)
      adjusted <- center_windows(all_levels[,columns],tiles$external[,reference],means$level[,reference],row)
      inventory[[name]] <- save_grid(name,adjusted)
    }
    # 4. Intersection across all classes is stricter than requiring
    # a single covered site per class anywhere in the same window.
    label <- paste0("shared",size)
    same <- identical_dyads(all_levels[,columns],row)
    stopifnot(all(!same$eligible | window$eligible))
    if (half=="all" && size=="7") stopifnot(identical(same$shared,first$shared))
    inventory[[label]] <- save_grid(label,same)
    if (half=="all") {
      name <- paste0(label,"_external")
      extra <- identical_dyads(all_levels[,c(columns,external_controls)],row)
      stopifnot(all(extra$dyads<=same$dyads))
      inventory[[name]] <- save_grid(name,extra)
    }
  }
  if (half=="all") {
    lab <- window_profile(means$level[,mature_libraries],means$count[,mature_libraries],n)
    inventory$all_lab <- save_grid("all_lab",lab)
  }
  bind_rows(inventory)
}
settings <- parallel::mclapply(class_halves,estimate_half,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(settings,is.data.frame,TRUE))
if (length(bad)) stop(class_halves[bad[1]]," ",settings[[bad[1]]])
support <- bind_rows(settings)
print(support)
write_precise(support,file.path(mixture_folder,"window_support.tsv"))
cat(nrow(support),"distinct grids in",grid_folder,"\n")
