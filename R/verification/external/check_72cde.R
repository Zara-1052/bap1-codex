# Rscript verification/external/check_72cde.R
# Keep the 2e-11 percentage-point bound for means and the 2e-12
# correlation bound. Exact signs, ties, assignments and counts.
source("verification/core/compare.R")
source("72_tet_changes/gene_groups.R")
source("shared/precision.R")
old <- "../investigations/tet_reference/results"
replay <- "verification/external/iterations/72"
data.table::setDTthreads(1L)
result <- list()
cells <- read_tsv(file.path(tet_tables,"crossed_memberships.tsv.gz"))
stopifnot(identical(cells$id,seq_len(nrow(cells))-1L))
result$cell <- compare_tables(cells[-1],read_parquet(file.path(replay,"cells.parquet")),"joint history membership")
cross <- read_tsv(file.path(tet_tables,"crossed.tsv"))
for (label in c("initial","final")) {
  testing <- if (label=="initial") cross[cross$contrast!="pc_minus_gc", ] else cross
  path <- if (label=="initial") "verification/external/iterations/72_crossed/crossed.tsv" else
                     file.path(old,"crossed.tsv")
  fields <- grep("^stratum|^estimate$|^lo$|^hi$|^pool",names(cross),value=TRUE)
  result[[label]] <- compare_tables(testing,path,paste(label,"crossed"),
                c("anchor","pc_comparator","window","contrast","mark"),fields,2e-11)
}
# Rank calculations depend on exact ties in each response vector.
# Compare every shared profile and all pre-complete-case gene masks
# using independent replays of the historical source functions.
states <- gene_states()
panels <- selected_genes()
for (case in names(states)) {
  suffix <- switch(case,primary="",test_0="0",test_1="1")
  data <- states[[case]]
  ref <- read_parquet(file.path(replay,paste0("states",suffix,".parquet")))
  result[[paste(case,"measured")]] <- compare_tables(data,ref,paste(case,"gene states"),
                  numeric_fields=setdiff(names(ref),"n"),atol=3e-13)
  for (field in setdiff(names(ref),"n")) {
    x <- data[[field]]
    y <- ref[[field]]
    # Parquet supplies a quiet NaN for the R missing-real sentinel.
    # Compare the mask first and only rank the measured values.
    stopifnot(identical(is.na(x),is.na(y)))
    observed <- !is.na(x)
    stopifnot(identical(sign(x[observed]),sign(y[observed])),
              identical(rank(x[observed]),rank(y[observed])))
  }
  group <- read_parquet(file.path(replay,paste0(sub("_","",case),".parquet")))
  result[[paste(case,"masks")]] <- compare_tables(as.data.frame(panels[[case]]),group,paste(case,"membership"))
}
for (name in c("gene_groups.tsv.gz","gene_correlations.tsv.gz","examples.tsv")) {
  a <- read_tsv(file.path(tet_tables,name))
  b <- read_tsv(file.path(old,name))
  keys <- switch(name,"gene_groups.tsv.gz"=c("panel","group","term"),
      "gene_correlations.tsv.gz"=c("panel","group","met","x","y"),NULL)
  fields <- switch(name,"gene_groups.tsv.gz"=c("mean","median","lo","hi"),
      "gene_correlations.tsv.gz"=c("rho","lo","hi"),setdiff(names(b),names(b)[1:7]))
  result[[name]] <- compare_tables(a,b,name,keys,fields,if ("rho" %in% fields) 2e-12 else 2e-11)
  if (length(keys)) {
    decisions <- function(data) data.frame(data[keys],lo=data$lo>0,hi=data$hi<0)
    result[[paste(name,"decisions")]] <- compare_tables(decisions(a),decisions(b),
                                paste(name,"interval signs"),keys)
  }
}
# Identify the actual historical failure. Count empty bootstrap samples
# against the stored chromosome weights for the Hox-only subset.
failed <- read_tsv("72_tet_changes/historical/empty_resamples.tsv")
g <- gene_panel()
hox <- g$chrom[panels$primary$Hox & complete.cases(states$primary)]
absent <- which(rowSums(pc_draws()[,unique(hox)])==0L)
stopifnot(length(absent)>0,all(failed$draw[failed$group=="Hox"]==absent))
print(table(failed$group))
save_comparison(do.call(rbind,result),"verification/external/72cde.tsv")
