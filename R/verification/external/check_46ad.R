# Rscript verification/external/check_46ad.R
# Require raw summit eligibility and all depth counts exactly. The site
# release has 10 digits. Direct sample means fit to 1e-10 points.
source("verification/core/compare.R")
data.table::setDTthreads(1L)
tables <- "46_ring_dna/review"
ref <- "../reviews/ring_dna"
raw <- read_tsv(file.path(tables,"direct_summits.tsv.gz"))
source <- read_tsv("46_ring_dna/tables/group_summits.tsv.gz")
accepted <- subset(source,panel=="ub")
i <- match(raw$row,accepted$row)
stopifnot(!anyNA(i),!anyDuplicated(i),length(i)==nrow(accepted),all(raw$group==accepted$group[i]),
          all(raw$used==accepted$N_core[i]),all(raw$center==accepted$center[i]),all(raw$chrom==accepted$chrom[i]))
for (k in 1:4) {
  field <- paste0("total_",c("P12_ctrl","P12_mut","adult_ctrl","adult_mut")[k])
  direct <- rowMeans(raw[6L+4L*(k-1L)+1:4])
  stopifnot(max(abs(direct-accepted[[field]][i]))<1e-5)
}
ev <- list(candidates=compare_tables(file.path(tables,"candidates.tsv"),
    "verification/external/iterations/ring_source/candidates.tsv","candidate"),
    direct=compare_tables(raw,file.path(ref,"direct_summits.tsv.gz"),"direct",
       numeric_fields=names(raw)[-(1:6)],atol=1e-12,rtol=5.1e-10))
for (tag in c("effects","diagnostics")) {
  file <- paste0(tag,".tsv")
  actual <- read_tsv(file.path(tables,file))
  key <- c("summarize","weight","group",if (tag=="diagnostics") "contrast")
  ev[[tag]] <- compare_tables(actual,file.path(ref,file),tag,key,setdiff(names(actual),key),atol=1e-10)
}
effects <- subset(read_tsv(file.path(tables,"effects.tsv")),summarize=="equal_CGs" & weight=="equal_summits")
earlier <- subset(read_tsv("46_ring_dna/tables/group_interaction.tsv.gz"),
   region=="core" & panel=="ub" & metric=="mean" & mark=="total" & spec=="main")
v <- c("P12","adult","adult_lo","adult_hi")
ev$main <- compare_tables(effects[c("group",v)],earlier[match(effects$group,earlier$group),c("group",v)],
                           "independent","group",v,atol=2e-5)
save_comparison(do.call(rbind,ev),"verification/external/46ad.tsv")
