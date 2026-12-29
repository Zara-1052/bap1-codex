# 56_mixtures/section_56mx09_merged_strands.R
# Does counting the atlas after merging its strands give the same constraint on mixtures?
# Unit: an identical CpG and then an equally weighted 500 bp window.
# Inputs: 60d common coordinates, 60e pooled calls, 56mx05 tiles, 56mx08 estimates.
# Outputs: 56_mixtures/tables/mature_verified.tsv, independent_levels.tsv
# and regrouped_sites.rds with the five actual site selections.
# Working directory: research/R
# Rscript 56_mixtures/section_56mx09_merged_strands.R

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
})
source("56_mixtures/marked_groups.R")
data.table::setDTthreads(1L)
tiles <- tile_input()
atlas <- readRDS("60_composition/tables/atlas_grid.rds")
count_folder <- "60_composition/counts"
reference <- read.delim(file.path(mixture_folder,"mature_contrasts.tsv.gz"))
limits <- read.delim(file.path(mixture_folder,"mature_limits.tsv.gz"))
profiles <- c("shared7","shared12","shared7_external","shared12_external","all_lab")

# 1. Independently locate the forward C in the whole-genome 60d grid.
# Keep both integer quantities until both source halves have been added.
keys <- tiles$sites$chrom*2^28+tiles$sites$pos
stopifnot(atlas$step==2^28)
location <- match(keys,atlas$reference)
slot <- atlas$slot[location]
stopifnot(!anyNA(slot),all(diff(slot)>0),all(atlas$reference[location]==keys))
combined_level <- function(name) {
  read <- function(half) {
    path <- file.path(count_folder,paste0(name,"_",half,".rds"))
    x <- readRDS(path)
    x[slot,,drop=FALSE]
  }
  z <- read(0)+read(1)
  stopifnot(all(z[,1]<=z[,2]))
  cat(name,sum(z[,2]>0),"positions with a measurement\n")
  100*z[,1]/z[,2]
}
classes <- reference_twelve()
cell <- vapply(classes,combined_level,numeric(length(slot)))
measured <- cbind(cell,tiles$external)
print(head(data.frame(tiles$sites,measured[,c("Granule","Purkinje","he7","nano")])))

# 2. Select complete positions across all required columns. Match
# only after the two estimates have been independently calculated.
# The earlier internal check used 11-digit files, retained here beside
# the comparison to the unrounded values.
regrouped <- rows <- discrepancies <- list()
for (profile_name in profiles) {
  labels <- if (profile_name=="all_lab") character() else
     if (startsWith(profile_name,"shared7")) reference_seven else classes
  if (endsWith(profile_name,"external")) labels <- c(labels,external_controls)
  direct <- regroup_amounts(tiles,measured,labels)
  regrouped[[profile_name]] <- direct
  core <- direct$values
  table <- filter(reference,unit=="windows",half=="all",profile==profile_name,
                  restriction=="all",design=="separate")
  target <- table$value[match(names(core),table$measure)]
  printed <- as.numeric(sprintf("%.11g",target))
  stopifnot(all(is.finite(target)),max(abs(target-core))<1e-7,max(abs(printed-core))<1e-7)
  if (length(labels)) {
    span <- diff(range(core[setdiff(labels,external_controls)]))
    comparison <- filter(limits,unit=="windows",half=="all",profile==profile_name,
          restriction=="all",design=="separate",evidence=="cells",quantity=="excess")
    stopifnot(nrow(comparison)==1,abs(comparison$value+core[1]+span)<1e-7)
  }
  rows[[profile_name]] <- data.frame(profile=profile_name,measure=names(core),merged=unname(core),
                    strands=target,original_precision=printed,difference=target-unname(core))
  discrepancies[[profile_name]] <- data.frame(profile=profile_name,features=length(core),
                                              absolute_error_max=max(abs(printed-core)))
}
check <- bind_rows(discrepancies)
print(check)
saveRDS(list(slot=slot,sets=regrouped),file.path(mixture_folder,"regrouped_sites.rds"))
write_precise(bind_rows(rows),file.path(mixture_folder,"independent_levels.tsv"))
write_precise(check,file.path(mixture_folder,"mature_verified.tsv"))
cat("Saved the five checks in",mixture_folder,"\n")
