# From research/R    Rscript verification/rna/check_65gs10.R
source("verification/rna/gst_checks.R")
source("65_gst_scale/signal_grid.R")
checks <- list()
checks$pairs <- check_gst(old_scale,"diffbind_provenance.tsv",read_scale("diffbind_provenance.tsv"),
                          c("candidate","column"),tol=1e-10)
checks$reads <- check_gst(old_scale,"v_provenance.tsv",read_scale("read_provenance.tsv"),
                          c("candidate","genotype"),TRUE,tol=1e-10)
old <- readLines(file.path(old_scale,"logs/diffbind_provenance.log"))
line <- grep("^file Conc_mut",old,value=TRUE)
actual <- read_scale("lab_fold_direction.tsv")
fields <- as.numeric(unlist(regmatches(line,gregexpr("[-+]?[0-9]+[.][0-9]+",line))))
stopifnot(length(fields)==2L)
checks$file <- compare_sheet(actual,data.frame(up=7571,down=1195,pearson=fields[1],median=fields[2]),
                              "File-level direction",atol=1e-10,rtol=1e-10)
finish_gst(checks,"s10")
