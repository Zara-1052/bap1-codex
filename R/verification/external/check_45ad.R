# Rscript verification/external/check_45ad.R
# Compare library records, hashes and the two historical stopping conditions.
source("verification/core/compare.R")
original <- "../investigations/acquisition/results/normal"
tables <- "45_acquisition/normal"
ev <- list()
for (file in c("H3K4me3_metadata.tsv","H3K4me3_samples.tsv"))
  ev[[file]] <- compare_tables(file.path(tables,file),file.path(original,file),file)
x <- read_tsv(file.path(tables,"run_aliases.tsv"))
stopifnot(sum(!x$first_check & startsWith(x$label,"H3K4me3"))==2L,
          all(endsWith(x$run_label[!x$first_check],".bed")))
logs <- readLines("../logs/acq_normal_roster.log")
space <- readLines("../logs/acq_normal_reads_part4.log")
stopifnot(any(grepl("AssertionError",logs)),any(grepl("59.85 GiB",space)),59.85<61,59.85>55)
versions <- jsonlite::fromJSON(file.path(original,"versions.json"))
old <- jsonlite::fromJSON(file.path(original,"first_metadata_attempt.json"))
hashes <- vapply(names(versions),function(f) digest::digest(file=f,algo="sha256"),"")
check <- data.frame(file=names(versions),now=hashes,recorded=unlist(versions),early=unlist(old),
                    stringsAsFactors=FALSE)
check$matches <- check$now==check$recorded
data.table::fwrite(check,"verification/external/45ad_versions.tsv",sep="\t")
print(check[!check$matches | check$early!=check$recorded, ])
stopifnot(all(check$matches))
save_comparison(do.call(rbind,ev),"verification/external/45ad.tsv")
