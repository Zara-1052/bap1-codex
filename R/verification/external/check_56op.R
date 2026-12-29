# Rscript verification/external/check_56op.R
source("56_direction/nuclear_pairs.R")
source("verification/external/direction_checks.R")
stage <- "atlas_orientation"
by_class <- readRDS(file.path(direction_tables,"paired_nuclei.rds"))
cells <- do.call(c,unname(by_class))
ids <- data.frame(acc=names(cells),n=vapply(cells,nrow,0L),
        sha=vapply(cells,function(z) direction_hash(z$site-1L,z$plus_m,z$plus_n,z$minus_m,z$minus_n),""))
expected <- read_tsv(file.path(direction_checks,stage,"sites.tsv"))
test <- list(compare_tables(ids,expected,"individual nuclei","acc"))
key <- c("mode","source","category","class_name")
# No tolerance on counts, ties or depths. Summed rates use 1e-7
# absolute for different orders of addition. Divided records allow
# 1e-9 points. Changes near zero are checked explicitly below.
exact <- c("count","higher","lower","equal","nhi","nlo","reference_plus","both_single","half")
test$support <- direction_file("atlas_support",stage,"category")
test$individual <- direction_file("same_nucleus",stage,c("acc","class_name","group","screen"),1e-7,0,exact)
test$chromosome <- direction_file("atlas_strand_chrom",stage,c(key,"group","screen","ch"),1e-7,0,exact)
test$small <- direction_file("atlas_scarce",stage,key)
test$counts <- direction_file("atlas_orientation_counts",stage,c(key,"arm","screen"),1e-9,0,exact[1:4])
test$estimates <- direction_file("atlas_orientation",stage,c(key,"arm","quantity"),1e-9,0,
                        c("n_min","n_max"),c("value","lo","hi"))
save_comparison(do.call(rbind,test),"verification/external/56op.tsv")
