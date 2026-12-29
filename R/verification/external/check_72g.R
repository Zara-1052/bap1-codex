# Rscript verification/external/check_72g.R
# R dbinom versus SciPy probability sums, at most fifteen positive
# terms. Allow 5e-15 on the surface. The historical cumulative
# double sum can include over 400,000 terms before differencing and
# multiplying by 100. Allow 2e-7 points on the individual bias means,
# 2e-9 points on reported regional averages. Require exact empirical
# fractions, vertex percentages per region, coordinates and counts.
source("verification/core/compare.R")
source("72_tet_changes/gene_groups.R")
source("shared/precision.R")
old <- "verification/external/iterations/72_depth"
data <- readRDS(file.path(tet_tables,"depth_surface.rds"))
reference <- read_npz(file.path(old,"grid.npz"))
report <- do.call(rbind,lapply(names(data),function(name) {
  err <- abs(reference[[name]]-data[[name]])
  at <- which(err==max(err),arr.ind=TRUE)[1, ]
  data.frame(name,observations=length(err),max_abs=max(err),m=(at[1]-1)/500,s=(at[2]-1)/500,
        above_limit=sum(err>5e-15))
}))
print(report)
write_precise(report,"verification/external/72g_surface.tsv")
stopifnot(all(report$above_limit==0L))
x <- readRDS(file.path(tet_tables,"depth_regions.rds"))
y <- read_parquet(file.path(old,"regional.parquet"))
fields <- setdiff(grep("^b[0-9]",names(x),value=TRUE),"b1o1")
checks <- compare_tables(x,y,"depth regions",numeric_fields=fields,atol=2e-7)
save_comparison(checks,"verification/external/72g_regions.tsv")
summary <- read_tsv(file.path(tet_tables,"lowdepth.tsv"))
source <- read_tsv("../investigations/tet_reference/results/lowdepth.tsv")
keys <- c("group","window")
measures <- setdiff(names(summary),c(keys,"num"))
checks <- compare_tables(summary,source,"conditional bias",keys,measures,2e-9)
save_comparison(checks,"verification/external/72g.tsv")
stopifnot(all(sign(summary$observed_h)==sign(source$observed_h)))
