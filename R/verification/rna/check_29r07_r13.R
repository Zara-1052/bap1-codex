# Rscript verification/rna/check_29r07_r13.R
# Validate all 20 direct count, offset and detection matrices first, then
# the source rows, transformations and labels of the two new panels.
source("verification/rna/within_checks.R")
source("shared/formats.R")
results <- list()
for (dir in c(tables,historical)) {
  data <- readRDS(file.path(dir,"detection_inputs.rds"))
  for (strand in names(data)) for (measure in names(data[[strand]])) {
    file <- paste0(strand,"_",measure,".npz")
    target <- read_npz(file.path(within_replay,"sensitivity",file))$values
    current <- data[[strand]][[measure]]
    stopifnot(identical(dim(current),dim(target)))
    diff <- abs(target-current)
    i <- which.max(diff)
    item <- arrayInd(i,dim(current))
    # pbinom and scipy.stats.binom.sf both evaluate a binomial upper
    # tail. Scale by 100. Permit 1e-10 points in native evaluations.
    results[[length(results)+1L]] <- data.table(path=dir,file,n=length(diff),
           largest=max(diff),row=item[1L],library=colnames(current)[item[2L]],
           outside=sum(diff>if (dir==historical || measure=="any") 0 else 1e-10))
  }
}
all <- rbindlist(results)
write_precise(all,"verification/rna/29r07_inputs.tsv")
print(all[,.(matrices=.N,observations=sum(n),largest=max(largest),outside=sum(outside)),by=path])
stopifnot(!any(all$outside>0))

effects <- fread(file.path(raw_source,within_file("effects")))
sensitivity <- fread(file.path(raw_source,within_file("distribution")))
labels <- c("H3K36me2   ·   Mean log difference","H3K36me2   ·   Pooled log ratio",
            "H3K27me1   ·   Mean log difference","H3K27me1   ·   Pooled log ratio")
opposite <- c("Observed detection","Equal depth, at least 1 pair",
              "Equal depth, at least 2 pairs","Uniform opposite-strand rate")
measures <- c("any","old_assigned_at_least_1","old_assigned_at_least_2","constant_fraction")
checks <- list()
for (name in c("sense_positions","opposite_detection")) {
  x <- fread(file.path("29_within_rna/figures",paste0(name,".tsv")))
  if (name=="sense_positions") {
    y <- effects[source=="sense" & minimum_bp==10000L][order(driver,measure)]
    names <- labels
  } else {
    y <- sensitivity[source=="opposite" & driver=="k36" & exclude=="all"][match(measures,measure)]
    names <- opposite
  }
  for (type in c("Libraries","Chromosomes")) {
    observed <- x[unit==type]
    expected <- y[,.(driver,measure,n_genes,n_blocks,estimate,
              low=if (type=="Libraries") low else chr_low,
              high=if (type=="Libraries") high else chr_high)]
    expected[,label:=names]
    stopifnot(nrow(observed)==4L,nrow(expected)==4L)
    checks[[length(checks)+1L]] <- compare_sheet(as.data.frame(observed[,names(expected),with=FALSE]),
                   as.data.frame(expected),paste(name,type),atol=1e-9,rtol=1e-10,signed=c("estimate","low","high"))
  }
}
write_checks(do.call(rbind,checks),"verification/rna/29r13.tsv")
