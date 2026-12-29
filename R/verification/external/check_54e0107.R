# Rscript verification/external/check_54e0107.R
# Test counts, sign and support exactly. Full-precision fits allow
# 1e-9 points for double summation, QR vs SVD and SD normalization.
source("verification/core/compare.R")
source("54_enzyme_controls/enzyme_inputs.R")
source("shared/formats.R")
data.table::setDTthreads(1L)
replay <- "verification/external/iterations/54enzyme/controls"
checks <- list()
check <- function(name,keys,exact=character(),measured=read_tsv(file.path(enzyme_tables,paste0(name,".tsv")))) {
  stamp <- paste0(name,".tsv")
  if (sha(file.path(study,stamp))!=sha(file.path(replay,stamp))) stop("Archived text changed at ",name)
  raw <- file.path(replay,paste0(name,".parquet"))
  reference <- if (file.exists(raw)) read_parquet(raw) else read_tsv(file.path(study,stamp))
  # Boundary rows are observations. Repeated calls at a base are retained.
  if (name!="boundary" && (anyDuplicated(measured[keys]) || anyDuplicated(reference[keys]))) stop(name," nonunique key")
  if (name=="boundary") measured$chrom <- as.character(measured$chrom)
  real <- setdiff(names(reference)[vapply(reference,is.numeric,TRUE)],c(keys,exact))
  compare_tables(measured,reference,name,keys,real,1e-9,1e-11)
}
checks$panel <- check("tet_panel","hexamer",c("mcgw","mcgw_minus_rc","loss_rank"))
checks$counts <- check("counts/counts",c("gsm","scope","strand","hexamer"),c("hour","calls","protected"))
checks$quality <- check("counts/qc",c("gsm","chrom"),names(read_control("counts/qc.tsv")))
checks$total <- check("counts/totals","gsm",c("hour","calls","protected"))
checks$boundary <- check("boundary",c("gsm","chrom","p","hexamer","class_Z"))
for (scope in c("all","expanded_nonCGI","base_nonCGI","dyad_nonCGI")) {
  file <- paste0("rates/",scope)
  fields <- names(read_control(paste0(file,".tsv")))
  checks[[scope]] <- check(file,"hexamer",c("mcgw","mcgw_minus_rc",grep("_n$",fields,value=TRUE)))
}
checks$assay <- check("rates/assay_concordance",c("scope","libraries"))
checks$disjoint <- check("rates/disjoint",c("scope","assay","pair1","pair2"))
checks$listing <- check("rates/fig6a_checks",c("scope","source"),"n_close")
checks$core <- check("rates/quartets",c("scope","assay","libraries","quartet"),c("n","positive"))
checks$adjusted <- check("residual",c("scope","signal","comparison"),"n_pairs")
checks$hm <- check("dnmt1","hexamer",measured=readRDS(file.path(enzyme_tables,"maintenance_full.rds")))
checks$h1 <- check("hairpin/quality",c("file","n_match"),names(read_control("hairpin/quality.tsv")))
checks$h2 <- check("hairpin/DNMT1",c("file","matched","case"),c("n","min_count"))
checks$h3 <- check("hairpin/DNMT3A",c("file","n_match","group"),c("n","first_only","other_only","both","neither"))
checks$h4 <- check("hairpin/fits",c("file","n_match"),"n")
checks$h5 <- check("hairpin/contexts",c("file","n_match","side","bases","context"),c("calls","protected"))
checks$h6 <- check("hairpin/transfer",c("file","n_match","side","bases"),c("words","min_depth"))
checks$b1 <- check("balanced/flank_qc",c("file","flank"),names(read_control("balanced/flank_qc.tsv")))
checks$b2 <- check("balanced/profiles",c("file","bases","word"),c("n","left","right","n_rc","right_rc"))
checks$b3 <- check("balanced/fits",c("file","scope"),c("rows","n_design_rows"))
checks$b4 <- check("balanced/dnmt3a","word",measured=readRDS(file.path(enzyme_tables,"balanced/full_scores.rds")))
checks$pure <- check("pure_specificity",c("file","D1_profile","nonlinear","auxiliary"),"n_words")
old <- "../investigations/nanopore/results"
x <- read_control("biochemical_scores.tsv.gz")
y <- read_tsv(file.path(old,"biochemical_scores.tsv.gz"))
stopifnot(all(sign(x$difference_A)==sign(y$difference_A)))
checks$terms <- compare_tables(x,y,"biochemical","index",grep("^dyad_|^plus_[A-Z]|^minus_[A-Z]|^difference_",names(x),value=TRUE),1e-10)
checks$scales <- compare_tables(read_control("oriented_scales.tsv"),file.path(old,"oriented_scales.tsv"),
                                  "oriented scales","score","rms_strand_difference",1e-10)
change <- read_control("hairpin/palindrome_changes.tsv")
print(change[change$removed>0,c("file","n_match","removed","gap_change_pp")])
stopifnot(!any(change$removed[change$group!="all"]>0),sum(x$palindrome & x$difference_A!=0)==37L)
save_comparison(do.call(rbind,checks),"verification/external/54e0107.tsv")
