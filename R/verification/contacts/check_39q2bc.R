# Match both saved logs without inferring that an interrupted attempt
# completed. Only the P13 control logged a wider-bound estimate.
source("verification/contacts/trans_checks.R")
summary <- fread(file.path(out,"normalized/early_wide_summary.tsv"))
folder <- file.path(outside,"verify/logs")
text <- readLines(file.path(folder,"v2_P13_ctrl_attempt2_failed_del.log"))
line <- grep("normalized 0.1-10.0 K=0",text,value=TRUE)
expected <- as.integer(strsplit(sub(".*genome ","",line)," ")[[1L]][c(1L,3L,5L,8L)])
stopifnot(all(is.finite(expected)),grepl("NameError",tail(text,1L)))
trial <- fread(file.path(out,"adjustment_trials.tsv"))
prior <- readLines(file.path(folder,"test_bh_lean.log"))
stopifnot(grepl(sprintf("mismatching trials: %d of %d",sum(trial$changed>0),nrow(trial)),prior))
write_comparisons(list(check_columns(summary[id=="P13_ctrl"],
          data.table(genome=expected[1],anchor=expected[2],retained=expected[3],outside=expected[4]),
          "P13 interrupted wider bounds")),"39q2bc.tsv")
