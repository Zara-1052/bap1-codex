source("verification/chromatin/compare_printed.R")
source("shared/formats.R")
source("shared/precision.R")
reference <- "../investigations/polycomb/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb")
record <- function(path,...,chars=character()) {
  t <- fread(file.path(path,...),sep="\t",dec=".",na.strings=c("NA",""),integer64="double",
             colClasses=if (length(chars)) list(character=chars) else NULL)
  for (q in names(t)[vapply(t,is.character,TRUE)]) set(t,i=which(t[[q]]==""),j=q,value=NA_character_)
  t
}
old <- function(name,...) record(reference,name,...)
new <- function(name,...) record(out,name,...)
out <- "29_coding/tables"
# All 240 and 24 arrangements, observed ranks, splits and support
# decisions are exact. Allow 2e-9 absolute on ellipsoid and ratio
# outputs, 5e-10 relative for effective counts and separation in bp.
# The signed near-zero balance diagnostics use no threshold at zero.
old_logs <- "../investigations/polycomb/logs"
first <- readLines(file.path(old_logs,"within_sex_labels.log"))
second <- readLines(file.path(old_logs,"within_label_support.log"))
failed <- new("single_internal_block.tsv")
stopifnot(nrow(failed)==18L,all(failed$n==1L),any(grepl("len(high)==1451",first,fixed=TRUE)),
          any(grepl("['first', 'last'] not in index",second,fixed=TRUE)))
cat("First 1469 versus 1451 paired, and the missing first/last inputs, confirmed\n")
compare_result <- function(prefix,key,columns,extension=".tsv",characters=character()) {
  source <- paste0(prefix,key,extension)
  read_one <- function(root) fread(file.path(root,source),sep="\t",dec=".",na.strings=c("NA",""),
         colClasses=if (length(characters)) list(character=characters) else NULL)
  x <- read_one(out)
  y <- read_one(reference)
  continuous <- setdiff(names(x)[vapply(x,is.numeric,TRUE)],
    c("n","n_nearer","split","control","high_index","tie_high","tie_low","retained_mutants",
      "lower_or_equal","upper_or_equal","abs_at_least","genes","any_zero","n_control","n_mutant",
      "n_per_condition","features","block","df",columns))
  if (key=="pairs") continuous <- setdiff(continuous,c("high","low"))
  if ("df" %in% names(x)) continuous <- c(continuous,"df")
  label <- paste0(if (prefix=="within_labels_") "29c26_" else "29c28_",key)
  compare_tables(label,x,y,columns,continuous,atol=2e-9,rtol=5e-10,
       thresholds=list(estimate=0,low=0,high=0,chr_low=0,chr_high=0,chr_lo=0,chr_hi=0))
}
prefix <- "within_labels_"
compare_result(prefix,"k36","code")
compare_result(prefix,"me3",c("code","stage","measure"))
compare_result(prefix,"ranks",c("assay","measure"))
compare_result(prefix,"support",c("type","split"))
tags <- c("nomination","baseline","measure","readout")
compare_result(prefix,"effects",tags)
compare_result(prefix,"libraries",c(tags,"key"),".tsv.gz","collection")
compare_result(prefix,"weights",c("nomination","block"),".tsv.gz")
prefix <- "within_adjusted_initial_"
groups <- c("balance","baseline")
tag <- c(groups,"split")
characters <- c("selected","control","checked")
compare_result(prefix,"support",tag,characters=characters)
compare_result(prefix,"failures",tag)
compare_result(prefix,"decomposition",c("baseline","outcome","metric"))
compare_result(prefix,"imbalance",c(tag,"variable"),".tsv.gz")
compare_result(prefix,"pairs",c(tag,"id"),".tsv.gz",characters)
compare_result(prefix,"weights",c(groups,"block"),".tsv.gz")
compare_result(prefix,"effects",c(groups,"readout","measure"))
compare_result(prefix,"samples",c(groups,"readout","measure","key"),".tsv.gz","collection")
for (stage in c("ub","all")) {
  prefix <- paste0("within_adjusted_",stage,"_")
  directory <- file.path(out,"extension")
  support <- record(directory,paste0(prefix,"support.tsv"),chars=characters)
  failures <- record(directory,paste0(prefix,"failures.tsv"))
  gaps <- record(directory,paste0(prefix,"imbalance.tsv.gz"))
  stopifnot(nrow(support)+nrow(failures)==144L,
            max(abs(gaps[balance=="library",difference]))<1e-7)
  print(support[,.(fits=.N,smallest=min(ess),largest=max(count_imbalance)),by=.(match,baseline,balance)])
  value <- record(directory,paste0(prefix,"effects.tsv"))
  direct <- record(directory,paste0(prefix,"decomposition.tsv"))[metric=="total"]
  for (i in seq_len(nrow(direct))) {
    a <- value[balance=="library" & measure=="ratio" & readout==direct$outcome[i] &
                      baseline==direct$baseline[i],estimate]
    stopifnot(length(a)==1L,abs(a-direct$estimate[i])<1e-9)
  }
}
