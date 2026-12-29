# The historical release used the first floating parent. Follow the
# identical rows after the integer repair with and without the float32
# handoff. Only the conditional sign subsets can change membership.
source("shared/precision.R")
source("66_noncg/shared_non_cg.R")
spatial_root <- "66_noncg/spatial"
spatial_versions <- c("historical","packed","exact")
spatial_input <- function(version) {
    if (version == "historical") spatial_root else file.path(spatial_root,version)
}
spatial_output <- function(version) {
    if (version == "historical") "66_noncg/tables" else spatial_input(version)
}
spatial_sites <- function(version) readRDS(file.path(spatial_input(version),"intervals.rds"))
spatial_groups <- function(version) readRDS(file.path(spatial_input(version),"groups.rds"))
spatial_zones <- c("core","inner","flank","outer")
pilot_subsets <- list(CAC = 1L,CA = 1:4,CC = 5L,CTC = 6L)
spatial_context_fields <- c("core_mc","core_hmc","flank_mc","flank_hmc")
# Give each selected element one membership entry in each relevant set.
# Overlap between columns is intentional. The high and low chemistry
# measurements themselves are not used in creating this matrix.
group_membership <- function(groups,n) {
    ids <- lapply(groups,"[[","id")
    stopifnot(all(vapply(ids,function(x) !anyDuplicated(x),TRUE)))
    Matrix::sparseMatrix(i = rep(seq_along(ids),lengths(ids)),j = unlist(ids,use.names = FALSE)+1L,
                   x = 1,dims = c(length(groups),n))
}
