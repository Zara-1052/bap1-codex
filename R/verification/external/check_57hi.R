# Rscript verification/external/check_57hi.R
source("verification/external/em_tests.R")
source("57_em/oriented_dyads.R")
tests <- list()
targets <- readRDS(file.path(em_tables,"side_targets.rds"))
key <- c("screen","group","method","rule")
ids <- dplyr::bind_rows(lapply(targets,function(group)
  dplyr::bind_rows(lapply(group,function(set) {
    data.frame(set$info,sha=em_hash(rbind(set$rows-1L,set$sign)))
  }))))
tests$members <- em_membership(ids,"sides",key)
tests$skipped <- em_test("sides_omitted","sides",key)

# Sums of up to 200k site contributions, then contrasts on percentage
# or ratio scales. Require exact integer counts, allow 1e-8 on sums plus
# 1e-12 relative rounding, and 1e-9 points after division and refitting.
fixed <- c("eligible","sites","lowest","n")
events <- c("ctrl_higher","ctrl_lower","ctrl_tied","mut_higher","mut_lower","mut_tied",
    "delta_high_down5","delta_high_up5","delta_low_down5","delta_low_up5","gap_up5","gap_down5",
    "mean_up5","mean_down5","same_sign","direction_exchange","high_is_plus")
tests$numerators <- em_test("sides_numerators","sides",c(key,"pair"),1e-8,1e-12,c(fixed,events))
tests$observed <- em_test("sides_observed","sides",c(key,"pair"),1e-9,1e-12,fixed,
    c("high_change","low_change","gap_change","mean_change","delta_orientation","delta_frequency"))
for (name in c("sides","side_slopes")) {
  k <- c("group","method","rule","measure")
  tests[[name]] <- em_test(name,"sides",k,1e-9,1e-12,"row")
  field <- paste0(name,"_omissions")
  prior <- read_npz(file.path(em_reference,paste0(field,".npz")))
  new <- readRDS(file.path(em_tables,paste0(field,".rds")))
  stopifnot(identical(dim(prior$estimates),dim(new)),all(prior$pairs==dimnames(new)[[2]]))
  tests[[field]] <- compare_tables(data.frame(x=c(new)),data.frame(x=c(prior$estimates)),
              field,numeric_fields="x",atol=1e-9)
  cat(name,length(new),"pair and omission values\n")
}
save_comparison(do.call(rbind,tests),"verification/external/57hi.tsv")
