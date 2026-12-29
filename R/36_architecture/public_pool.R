# 36_architecture/public_pool.R
# If a full archive has been restored and 36b3 completed, set
# TAN_REBUILT_PAIRS=yes to use those counts everywhere. The complete
# retained pooled triangles are the normal entry point for this release.
tan_pool <- function(pool, work = Sys.getenv("WORKROOT", "/data2/codex/work")) {
    if (Sys.getenv("TAN_REBUILT_PAIRS") == "yes") {
        path <- file.path("36_architecture/tables/pairs_complete", paste0(pool, ".rds"))
        readRDS(path)
    } else {
        path <- file.path(work, "retained/architecture/pooled.npz")
        read_npz(path, pool)[[pool]]
    }
}
