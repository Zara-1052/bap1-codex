# Rscript verification/external/check_78efg.R
# Exact agreement of complete masks, assignment order, all scores and
# all effective sample sizes. Compare sample means and effects within
# 2e-11 points. For the t bounds test the two implementations of the
# critical value separately from the standard error. Small-df ppf
# implementations can differ at the last 1e-10 relative to a half width.
# Require the same conclusion on exclusion of zero for every interval.
suppressPackageStartupMessages(library(dplyr))
source("verification/core/compare.R")
source("78_cortical_tet/comparing_assays.R")
source("shared/precision.R")
data.table::setDTthreads(1L)
old <- "../investigations/tet_reference/results"
replay <- "verification/external/iterations/78"
result <- diagnostics <- list()
keys <- list(cortex_groups=c("group","n","assay","mark"),
        cortex_transfer=c("test_fold","train_score","subset","match","assay","mark"),
        cortex_balance=c("test_fold","train_score","subset","match","selection"),
        array_heldout=c("test_fold","train_score","assay","match","mark"))
check_effects <- function(data,ref,label,stem) {
  if (is.character(data)) data <- read_tsv(data)
  if (is.character(ref)) ref <- read_tsv(ref)
  key <- keys[[stem]]
  remaining <- setdiff(names(data),c(key,"n_ctrl","n_mut","n_each"))
  endpoints <- intersect(c("lo","hi","lower","upper"),remaining)
  half <- NULL
  if (length(endpoints)) {
    cmp <- inner_join(data,ref,by=key,suffix=c("_R","_archive"),relationship="one-to-one")
    low <- endpoints[1]
    high <- endpoints[2]
    interval <- function(tag) {
      a <- cmp[[paste0(low,tag)]]
      b <- cmp[[paste0(high,tag)]]
      data.frame(half=(b-a)/2,lo_sign=sign(a),hi_sign=sign(b))
    }
    r <- interval("_R")
    y <- interval("_archive")
    stopifnot(identical(r$lo_sign,y$lo_sign),identical(r$hi_sign,y$hi_sign))
    half <- compare_tables(data.frame(cmp[key],r),data.frame(cmp[key],y),paste(label,"intervals"),
                          key,"half",2e-11,1e-10)
    diagnostics[[label]] <<- data.frame(label,n=nrow(cmp),max_abs_lo=max(abs(cmp[[paste0(low,"_R")]]-
                        cmp[[paste0(low,"_archive")]])),max_abs_hi=max(abs(cmp[[paste0(high,"_R")]]-
                        cmp[[paste0(high,"_archive")]])),sign_changes=sum(r$lo_sign!=y$lo_sign | r$hi_sign!=y$hi_sign))
  }
  features <- setdiff(names(data),endpoints)
  first <- compare_tables(data[features],ref[features],label,key,setdiff(remaining,endpoints),2e-11)
  rbind(first,half)
}
for (version in c("historical","documented")) {
  path <- array_path(version)
  source <- file.path(replay,version)
  groups <- readRDS(file.path(path,"region_masks.rds"))
  groupref <- read_parquet(file.path(source,"regions.parquet"))
  result[[paste(version,"regions")]] <- compare_tables(as.data.frame(groups),groupref,paste(version,"regions"))
  sets <- lapply(c("original","chip"),function(name) readRDS(file.path(path,paste0(name,"_selection.rds"))))
  for (element in c("assignments","signals","masks")) {
    y <- as.data.frame(c(sets[[1]][[element]],sets[[2]][[element]]),check.names=FALSE)
    ref <- read_parquet(file.path(source,paste0(element,".parquet")))
    label <- paste(version,element)
    result[[label]] <- compare_tables(y,ref,label)
    rm(y,ref)
  }
  for (stem in names(keys)) {
    file <- paste0(stem,if (stem %in% c("cortex_balance","array_heldout")) ".tsv" else ".tsv.gz")
    actual <- read_tsv(file.path(path,file))
    original <- if (version=="historical") read_tsv(file.path(old,file)) else
                      read_parquet(file.path(source,paste0(stem,".parquet")))
    label <- paste(version,stem)
    result[[label]] <- check_effects(actual,original,label,stem)
    if (version=="historical" && stem!="array_heldout") {
      for (revision in c("initial","labels")) {
        panel <- actual
        if (stem=="cortex_groups") {
          f <- if (revision=="initial") "initial_groups.tsv.gz" else "labels_only.tsv.gz"
          panel <- read_tsv(file.path(path,f))
        }
        label <- paste(revision,stem)
        result[[label]] <- check_effects(panel,read_parquet(file.path(replay,revision,paste0(stem,".parquet"))),
                                        label,stem)
      }
    }
  }
}
write_precise(bind_rows(diagnostics),"verification/external/78efg_intervals.tsv")
save_comparison(do.call(rbind,result),"verification/external/78efg.tsv")
