# Rscript verification/external/check_68nb10.R
# The report panels were selected from 10-digit releases. Intervals
# are checked with the same tolerance as the parent estimates. Integer
# counts and sex, batch and model keys require complete agreement.
source("verification/external/nano_compare.R")
source("68_response/response_models.R")
checks <- list(
  compare_nano(response_tables,"response_key.tsv",c("group","variable","outcome","model"),interval_fields,2e-8,5.1e-10),
  compare_nano(response_tables,"response_adult_pools.tsv",c("group","variable","sex","adult_held"),"value",2e-8,5.1e-10),
  compare_nano(response_tables,"predictive_value.tsv",c("group","model"),interval_fields,2e-8,5.1e-10),
  compare_nano(response_tables,"direct_response.tsv",c("group","spec","metric"),interval_fields,2e-8,5.1e-10))
save_comparison(do.call(rbind,checks),"verification/external/68nb10.tsv")

# Revisit both manuscript tables directly from the newly assembled
# regional estimates, separate variable slopes and held-out predictions.
lines <- readLines("../investigations/nanopore/bap1.md")
levels <- read_response("regional_effects.tsv")
slopes <- subset(read_response("response_key.tsv"),outcome=="total_adult" & model=="quality")
cv <- subset(read_response("predictive_value.tsv"),model=="quality")
read_cells <- function(line) {
  parts <- trimws(strsplit(line,"|",fixed=TRUE)[[1]])
  cells <- gsub("[*,]","",parts[-(1:2)])
  numbers <- strsplit(gsub("−","-",cells,fixed=TRUE),"[^0-9.+-]+")
  unlist(numbers,use.names=FALSE)
}
record <- function(table,group,printed,values) {
  stopifnot(length(printed)==length(values),all(nzchar(printed)))
  digits <- ifelse(grepl(".",printed,fixed=TRUE),nchar(sub(".*[.]","",printed)),0)
  original <- as.numeric(printed)
  corrected <- round(values,digits)
  data.frame(table,group,field=names(values),original,computed=unname(values),digits,
     corrected=unname(corrected),changed=unname(corrected)!=original,sign_crossing=sign(corrected)!=sign(original),
     row.names=NULL)
}
regions <- grep("^\\| (Stable|Normal gain|Gain, |Normal loss|Loss, )",lines,value=TRUE)
regions <- regions[grepl("–",regions,fixed=TRUE)]
labels <- c("stable","gain","gain_both","gain_neither","gain_ac_loss","gain_ac","loss","loss_ac_loss","loss_ac")
stopifnot(length(regions)==length(labels))
regional <- lapply(seq_along(labels),function(i) {
  x <- levels[levels$group==labels[i],]
  pick <- function(sample,mark) x$value[x$sample==sample & x$outcome==mark]
  mutant <- "adult_mutant_minus_adult_control"
  values <- c(min_tiles=x$tiles_min[1],max_tiles=x$tiles_max[1],
      P12=pick("P12_control","T"),nanopore_T=pick("mice","T"),nanopore_H=pick("mice","H"),
      adult=pick("adult_control","T"),effect_T=pick(mutant,"T"),effect_M=pick(mutant,"M"),
      effect_H=pick(mutant,"H"),share=pick(mutant,"share_weighted"))
  record("regional",labels[i],read_cells(regions[i]),values)
})
groups <- labels[2:8]
rows <- grep("^\\| (Gain|Loss)(, | \\|)",lines,value=TRUE)
rows <- rows[!grepl("–",rows,fixed=TRUE)]
stopifnot(length(rows)==length(groups))
local <- lapply(seq_along(groups),function(i) {
  x <- slopes[slopes$group==groups[i],]
  values <- unlist(t(as.matrix(x[match(alignment,x$variable),c("value","lo","hi")])),use.names=FALSE)
  values <- c(as.vector(values),cv$value[cv$group==groups[i]])
  names(values) <- c("A","A_lo","A_hi","TET","TET_lo","TET_hi","increment")
  record("local",groups[i],read_cells(rows[i]),values)
})
all <- do.call(rbind,c(regional,local))
stopifnot(!anyNA(all))
print(subset(all,changed))
write_precise(all,"68_response/historical/report_numbers.tsv")
cat(nrow(all),"printed measures, counts and interval endpoints checked\n")
