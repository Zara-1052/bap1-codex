# Rscript verification/external/check_78hi.R
# Exact assignments, changes of sign, nominal zero exclusions, panel
# labels, ink and cell order. For the independent difference of two
# archived estimates, allow 4e-11 points for propagated mean errors.
source("verification/core/compare.R")
source("78_cortical_tet/array_inputs.R")
source("shared/precision.R")
data.table::setDTthreads(1L)
base <- "verification/external"
dir <- file.path(base,"iterations/78")
native <- file.path(base,"iterations/78_native")
result <- list()
read_variant <- function(version,file) read_parquet(file.path(dir,version,paste0(file,".parquet")))
for (version in c("historical","documented")) {
  ref <- read_variant(version,"array_heldout")
  expected <- ref[ref$match=="controls" & ref$mark=="h", ]
  labels <- c("Hxd","KO","AK")
  expected$x <- match(expected$assay,labels)
  expected$y <- match(expected$train_score,labels)
  expected$label <- sprintf("%+.2f",expected$effect)
  expected$text <- ifelse(expected$effect< -1.65,"white","#162D41")
  actual <- read.delim(file.path(array_path(version),"transfer_plot.tsv"),colClasses=c(label="character"))
  result[[version]] <- compare_tables(actual,expected,paste(version,"figure"),
                 c("test_fold","train_score","assay"),grep("^effect$|^lower$|^upper$|^ctrl|^mut",names(expected),value=TRUE),2e-11)
  stopifnot(all(expected$effect>= -3 & expected$effect<=.1))
}
all <- read_tsv(file.path(array_tables,"estimate_changes.tsv.gz"))
keys <- list(regions=c("group","assay","mark"),original=c("test_fold","train_score","subset","match","assay","mark"),
            chip=c("test_fold","train_score","match","assay","mark"))
table_names <- c(regions="cortex_groups",original="cortex_transfer",chip="array_heldout")
for (kind in names(keys)) {
  a <- read_variant("historical",table_names[kind])
  b <- read_variant("documented",table_names[kind])
  if (kind=="chip") {
    a$lo <- a$lower; a$hi <- a$upper
    b$lo <- b$lower; b$hi <- b$upper
  }
  x <- merge(a,b,by=keys[[kind]],suffixes=c("_old","_new"))
  x$delta <- x$effect_new-x$effect_old
  x$delta_lo <- x$lo_new-x$lo_old
  x$delta_hi <- x$hi_new-x$hi_old
  x$direction <- sign(x$effect_old)!=sign(x$effect_new)
  x$decision <- (x$lo_old*x$hi_old>0)!=(x$lo_new*x$hi_new>0)
  fields <- c(keys[[kind]],"delta","delta_lo","delta_hi","direction","decision")
  result[[kind]] <- compare_tables(all[all$analysis==kind,fields],x[fields],paste(kind,"correction"),
                  keys[[kind]],c("delta","delta_lo","delta_hi"),4e-11)
}
# Track the original six stratum disagreements on the same ordered
# input. Distinguish an actual change of fifth from displacement
# of an existing member in the ordered output.
probe <- array_probes("historical")
old <- readRDS(file.path(native,"historical/chip_selection.rds"))
now <- readRDS(file.path(array_path("historical"),"chip_selection.rds"))
flags <- lapply(names(old$masks),function(key) {
  i <- which(old$masks[[key]]!=now$masks[[key]])
  if (length(i)) data.frame(key,index=i,probe[i,c("Probe_ID","chrom","start")],
                    native=old$masks[[key]][i],percentile=now$masks[[key]][i])
})
changed <- dplyr::bind_rows(flags)
print(changed)
stopifnot(nrow(changed)==6L)
write_precise(changed,file.path(base,"78_quantile_bins.tsv"))
impact <- lapply(names(old$assignments),function(key) {
  a <- old$assignments[[key]]
  b <- now$assignments[[key]]
  data.frame(key,moved=sum(a!=b),switched=sum(sign(a)!=sign(b)),n_old=sum(a>0),n_new=sum(b>0))
})
write_precise(dplyr::bind_rows(impact),file.path(base,"78_quantile_assignments.tsv"))
edges <- merge(read_tsv(file.path(native,"historical/chip_edges.tsv")),
             read_tsv(file.path(array_path("historical"),"chip_edges.tsv")),
             by=c("test_fold","match","measure","boundary"),suffixes=c("_native","_percentile"))
write_precise(edges[edges$value_native!=edges$value_percentile, ],file.path(base,"78_quantile_cuts.tsv"))
# Independent comparison of the occupancy changes by full probe ID.
current <- array_probes("documented")
indices <- match(probe$Probe_ID,current$Probe_ID)
original <- read_variant("historical","assignments")
correct <- read_variant("documented","assignments")
tail <- read_tsv(file.path(array_tables,"tail_changes.tsv.gz"))
unseen <- setdiff(seq_len(nrow(current)),indices)
stopifnot(length(unseen)==17L)
for (i in seq_len(nrow(tail))) {
  key <- tail$key[i]
  x <- original[[key]]
  y <- correct[[key]]
  stopifnot(tail$old_probe_switched[i]==sum(sign(x)!=sign(y[indices])),
            tail$new_probe_selected[i]==sum(y[unseen]!=0),tail$n_old[i]==sum(x>0),tail$n_new[i]==sum(y>0))
}
save_comparison(do.call(rbind,result),file.path(base,"78hi.tsv"))
