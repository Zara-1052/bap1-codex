# 29_regions/section_29i08_reversed_split_key.R
# Why did the disjoint replicate 4–5 versus 1–3 check lack its chromosome interval?
# Unit    one developmental split agreement at the center or outer region
# Inputs  29i07 original split estimates and full-precision site-level changes
# Outputs 29_regions/tables/ corrected concordance table and the six added intervals
# From research/R in mariner_env run
# Rscript 29_regions/section_29i08_reversed_split_key.R

library(data.table)
setDTthreads(1L)
source("29_reference/reference_alignment.R")
out <- "29_regions/tables"
source_table <- fread(file.path(out,"regional_age_concordance.tsv"),na.strings="NA",
                      colClasses=list(character=c("a","b")))
d <- readRDS(file.path(out,"regional_age_sites.rds"))

# 29i08.1  Locate the exact asymmetric test ----
# The original list places 45 before 123, so combinations of those
# labels never produce the ordered key 123/45. The correlation is
# symmetric. Match the unordered pair for its intended interval.
rows <- which((source_table$a=="45" & source_table$b=="123") |
              (source_table$a=="123" & source_table$b=="45"))
print(source_table[rows])
stopifnot(length(rows)==6L,all(is.na(source_table$low[rows])),all(is.na(source_table$high[rows])))

# 29i08.2  Use the same Fisher-transformed chromosome jackknife ----
# The same 4,752 summit identities and public libraries enter
# both calculations. Preserve the reported point estimates.
corrected <- copy(source_table)
for (i in rows) {
  q <- source_table[i]
  name <- paste(q$region,q$baseline,q$scale,sep="_")
  a <- d[[paste0(name,"_",q$a)]]
  b <- d[[paste0(name,"_",q$b)]]
  result <- rank_interval(a,b,d$chrom,TRUE)
  stopifnot(result$n==q$n,result$nchrom==q$nchrom,abs(result$rho-q$rho)<1e-14)
  corrected[i,c("low","high"):=list(result$low,result$high)]
}
print(corrected[rows])
write_precise(corrected,file.path(out,"regional_age_concordance_corrected.tsv"))
write_precise(corrected[rows],file.path(out,"regional_added_intervals.tsv"))
cat("Restored six missing chromosome intervals under",out,"\n")
