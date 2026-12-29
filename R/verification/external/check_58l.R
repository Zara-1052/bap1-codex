# Rscript verification/external/check_58l.R
source("verification/external/strand_sensitivity.R")
source("58_evoc/age_geometry.R")
# Products are in points squared. Use 1e-8 as in the determinant expansion.
sites <- c("group","orientation","depth")
keys <- c(sites,"ordering","spec","x","y")
checks <- list()
checks$support <- sensitivity_test("line_support","timing",c(sites,"screen"),exact="minimum")
checks$screen <- sensitivity_test("line_screens","timing",c(keys,"screen","sex"),atol=1e-8)
checks$line <- sensitivity_test("line","timing",c(keys,"stat"),atol=1e-8)
panel <- paired_strands()
registry <- readRDS(file.path(em_tables,"reference_P39.rds"))
directions <- timing_directions(panel$design,registry)
selection <- lapply(1:2,function(a) lapply(1:2,function(b) screen_sites(panel$panel,paste0(a,b))))
x <- read_tsv(file.path(evoc_tables,"line_support.tsv.gz"))[c(sites,"screen")]
x$sha <- vapply(seq_len(nrow(x)),function(i) {
  d <- x[i,]
  group <- selection[[d$screen%/%10]][[d$screen%%10]][[d$group]]
  s <- oriented_sites(group,directions[[d$orientation]],panel$common,d$depth,panel$chrom,panel$panel$start)
  selection_hash(s$index,1L-2L*s$reverse)
},"")
checks$ids <- compare_tables(x,file.path(raw,"timing/line_sites.tsv"),"signed site hashes",c(sites,"screen"))
save_comparison(do.call(rbind,checks),"verification/external/58l.tsv")
