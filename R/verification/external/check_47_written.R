# Rscript verification/external/check_47_written.R
# Verify rounded values stated in the age narrative. Preserve the
# manuscript strings and recompute the last place from the tables.
source("verification/core/compare.R")
source("shared/precision.R")
tables <- "47_progression/tables"
ref <- "../investigations/progression"
prose <- readLines(file.path(ref,"README.md"))
value <- function(description,printed,number,places=2L) {
  stopifnot(length(printed)==length(number))
  data.frame(description,printed,number,correct=sprintf(paste0("%.",places,"f"),number),
              agrees=round(number,places)==as.numeric(printed))
}
x <- read_tsv(file.path(tables,"second_study_effects.tsv"))
z <- subset(x,population=="early_calls" & side=="difference" & age=="adult")
one <- function(source,mark) {
  d <- subset(z,reference==source & metric==mark)
  c(d$delta,d$lo,d$hi)
}
terms <- list(value("P20 mc high minus low",c("2.51","1.99","3.02"),one("P20","mc")),
     value("P20 hmc high minus low",c("-2.21","-2.46","-1.97"),one("P20","hmc")),
     value("P20 assigned total",c("0.29","-0.08","0.66"),one("P20","total")),
     value("P21ratio mc",c("2.11","1.81","2.42"),one("P21ratio","mc")),
     value("P21ratio hmc",c("-1.66","-1.78","-1.53"),one("P21ratio","hmc")))
d <- subset(read_tsv(file.path(tables,"conditional_scores.tsv.gz")),panel=="selected" & target=="hmc")
printed <- list(early=c("0.105","0.119"),early_P20=c("0.296","0.325"),
                both_ages=c("0.435","0.485"),ages_P20=c("0.438","0.488"))
for (model in names(printed)) {
  x <- d[d$model==model,]
  terms[[model]] <- value(paste("Q2",model,"batch 2 then 1"),printed[[model]],x$q2[match(2:1,x$test_batch)],3L)
}
a <- subset(read_tsv(file.path(tables,"early_partition_contrasts.tsv")),reference=="P20" & cut==.5)
terms$M <- value("P20 split mc range",c("2.89","3.24"),range(a$adult_mc))
terms$H <- value("P20 split hmc range",c("-1.75","-1.61"),range(a$adult_hmc))
stopifnot(any(grepl("2.11 points",prose)),any(grepl(".105 and .119",prose,fixed=TRUE)),
          any(grepl("+2.89 to +3.24",prose,fixed=TRUE)))
test <- do.call(rbind,terms)
print(test[!test$agrees,])
write_precise(test,"verification/external/47_written.tsv")
# Link the original exchange to the repaired denominator branch.
results <- list.files(file.path(ref,"results"))
rebuilt <- file.path(tables,results)
stopifnot(all(file.exists(rebuilt)))
files <- data.frame(file=results,size=file.size(rebuilt))
get_hash <- function(x) vapply(x,function(f) digest::digest(file=f,algo="sha256"),"")
files$historical <- unname(get_hash(file.path(ref,"results",results)))
files$generated <- unname(get_hash(rebuilt))
write_precise(files,"verification/external/47_outputs.tsv")
cat(length(results),"tables re-exported. Quoting and precision differ. See individual numerical checks.\n")
