# Rscript verification/external/check_53s.R
# Ten-digit reports, absolute 1e-8 plus 5.1e-10 relative. Decisions
# about support, zero denominator, biological direction and interval
# exclusion must agree. Compare against the independent previous fit too.
source("verification/core/compare.R")
source("53_sequence/composition_fits.R")
data.table::setDTthreads(1L)
old <- "../investigations/sequence/results"
tables <- "53_sequence/tables"
ev <- list()
for (stage in c("lab","He")) {
  tag <- paste0("decomposition_ineligible_",stage,".tsv")
  stopifnot(nrow(read_tsv(file.path(tables,tag)))==0L,file.size(file.path(old,tag))==1L)
  for (what in c("decomposed","decomposition_profiles","decomposition_contrasts")) {
    file <- paste0(what,"_",stage,".tsv.gz")
    x <- read_tsv(file.path(tables,file))
    y <- read_tsv(file.path(old,file))
    key <- intersect(c("series","group","other","model","feature","component","effect","sample","split"),names(y))
    fields <- intersect(c("value","lo","hi","split_low","split_high","T","H","T1","H1","T2","H2"),names(y))
    stopifnot(!anyDuplicated(x[key]),!anyDuplicated(y[key]))
    ev[[file]] <- compare_tables(x,y,file,key,fields,1e-8,5.1e-10)
    sign_x <- x
    sign_y <- y
    sign_x[fields] <- lapply(x[fields],sign)
    sign_y[fields] <- lapply(y[fields],sign)
    label <- paste0(file,"_sign")
    ev[[label]] <- compare_tables(sign_x,sign_y,label,key)
    if (what!="decomposed") next
    # The He cross-check can be made from the source result until
    # the combined external fit has been independently re-estimated.
    ids <- c("model","group","feature","effect","outcome")
    metrics <- c("value","lo","hi","split_low","split_high","tiles_min","tiles_max","dyads_min","dyads_max")
    compare <- data.frame(x[x$series==stage & x$group %in% profile_groups & x$component %in% c("T","H"), ])
    compare$outcome <- ifelse(compare$component=="T","total","H")
    if (stage=="lab") {
      prior <- read_tsv(file.path(tables,"lab_effects.tsv.gz"))
      prior <- prior[prior$spec=="all" & prior$source=="lab", ]
    } else {
      input <- Sys.getenv("BAP1_PRIOR_HE",file.path(old,"published_effects.tsv.gz"))
      prior <- read_tsv(input)
      prior <- prior[prior$spec=="d3" & prior$source=="he", ]
    }
    prior <- prior[prior$version=="primary" & prior$group %in% profile_groups &
             prior$model %in% models_composition & prior$outcome %in% c("total","H"), ]
    ev[[stage]] <- compare_tables(compare[c(ids,metrics)],prior[c(ids,metrics)],paste0(stage,"_earlier"),
                                     ids,metrics[1:5],1e-7)
  }
}
save_comparison(do.call(rbind,ev),Sys.getenv("BAP1_DECOMPOSITION_CHECK","verification/external/53s.tsv"))
