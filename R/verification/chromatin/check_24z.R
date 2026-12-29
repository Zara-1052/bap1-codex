# Earlier dates and rounded summary classifications are compared only
# to their corresponding archived versions.
library(data.table)
source("verification/chromatin/compare_tables.R")
out <- "24_offsets/tables"
origin <- "../reviews/opus_audit/offset_marks"
ref <- file.path(origin,"results")
check <- file.path(origin,"verify/results")
logs <- file.path(origin,"logs")
audit <- file.path(origin,"verify/logs")
read_results <- function(path,...,chars=character()) {
  x <- fread(file.path(path,...),na.strings=c("","NA"),colClasses=if(length(chars)) list(character=chars) else NULL,
             check.names=FALSE,integer64="double")
  for (k in names(x)[vapply(x,is.character,TRUE)]) {
    set(x,i=which(x[[k]]==""),j=k,value=NA_character_)
  }
  x
}

prior <- file.path(out,"historical")
old <- file.path(ref,"superseded")
chars <- c("batch","batch_sensitivity","replicate")
compare_tables("24z_before",read_results(prior,"sets_before_me3_fix.tsv",chars=chars),
               read_results(old,"sets_before_me3_fix.tsv",chars=chars),c("set_id","track"))
compare_tables("24z_after",read_results(out,"sets.tsv",chars=chars),
               read_results(old,"sets_rebuild_check.tsv",chars=chars),c("set_id","track"))
name <- "adult_me3.before_numbering_fix.tsv"
compare_tables("24z_me3",read_results(prior,name,chars=chars[1:2]),read_results(old,name,chars=chars[1:2]),
               c("set_id","track","which"),c("T_read","T_nonN","T_auto","T_read_nomask"),rtol=2e-12)
# The superseded table was preserved as a 3-decimal console display.
lines <- readLines(file.path(logs,"superseded/summary_table.log"))
old_table <- fread(text=paste(trimws(lines),collapse="\n"),na.strings="NaN",header=TRUE)
x <- read_results(prior,"spread_summary.tsv")[,!c("per_batch","per_run")]
for (field in setdiff(names(old_table),c("set_id","membership","n_ctrl","n_mut","identical_p99"))) {
  x[,(field):=round(get(field),3L)]
}
compare_tables("24z_spread",x,old_table,c("set_id","membership"))
print(read_results(prior,"registration_effects.tsv"))

