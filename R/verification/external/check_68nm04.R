# Rscript verification/external/check_68nm04.R
# Check every coefficient before averaging screens or truncating tables.
# 2e-9 absolute in percentage points permits round-off in conditioned
# systems, with 2e-11 relative on the largest coefficients. For condition
# numbers themselves allow 1e-9 relative for SVD and input precision.
source("verification/core/compare.R")
source("68_amount/estimate_slopes.R")
archive <- "../investigations/nanopore"
ref <- file.path(archive,"results")
arrays <- "verification/external/iterations/68/projections"
reports <- tables <- list()
for (stage in names(stages)) {
  file <- paste0(stage,"_support.tsv.gz")
  tbl <- read_tsv(file.path(amount_tables,file))
  tables[[file]] <- compare_tables(tbl,file.path(ref,file),file,fit_fields)
  file <- paste0(stage,"_conditioning.tsv")
  tables[[file]] <- compare_tables(file.path(amount_tables,file),file.path(ref,file),file,
          c("version","kind","model"),c("maximum_condition","maximum_weighted_condition"),1e-8,1e-9)
  for (name in unique(paste(tbl$version,tbl$kind,sep="_"))) {
    actual <- readRDS(file.path("68_amount/fits",paste0(name,".rds")))
    expected <- read_npz(file.path(arrays,paste0(name,".npz")))
    meta <- read_tsv(file.path(arrays,paste0(name,".tsv")))
    key <- actual$meta
    key$split <- as.integer(key$split)
    meta$split <- as.integer(meta$split)
    tables[[name]] <- compare_tables(key,meta,name)
    stopifnot(identical(dimnames(actual$estimates[[1]])[[2]],expected$parameter),
              identical(nano_outcomes,expected$outcome))
    values <- simplify2array(actual$estimates)
    original <- aperm(expected$coefficients,c(2,3,4,1))
    stopifnot(identical(dim(original),dim(values)),all(is.finite(values)),all(is.finite(original)))
    error <- abs(values-original)
    worst <- arrayInd(which.max(error),dim(error))
    sign_changes <- sign(values)!=sign(original)
    reports[[name]] <- data.frame(stage,name,entries=length(error),changed=sum(error>0),
       failed=sum(error>2e-9+2e-11*abs(original)),max_abs=max(error),
       signs=sum(sign_changes),largest_switched=max(0,abs(original[sign_changes]),abs(values[sign_changes])),
       key[worst[4],fit_fields],omission=c("full",autosomes)[worst[1]],parameter=expected$parameter[worst[2]],
       outcome=nano_outcomes[worst[3]],actual=values[worst],expected=original[worst],row.names=NULL)
  }
}
# The initial diagnosis lists variance terms and all indices with a
# constant extra-CpG covariate, 0 being the full panel.
lines <- readLines(file.path(archive,"logs/palindrome_support.txt"))
v <- read_tsv(file.path(amount_tables,"palindrome_variance.tsv"))
for (line in lines) {
  tokens <- strsplit(line," ",fixed=TRUE)[[1]]
  x <- v[v$split==as.integer(tokens[1]) & v$sample==tokens[2],]
  value <- x[[tokens[3]]]
  expected <- as.integer(strsplit(sub(".*\\[([0-9, ]*)\\]","\\1",line),", ")[[1]])
  stopifnot(nrow(x)==20L,all(x$tiles==as.integer(tokens[4])),all(x$dyads==as.integer(tokens[5])),
    abs(value[1]-as.numeric(tokens[7]))<1e-10,abs(min(value)-as.numeric(tokens[9]))<1e-10,
    identical(which(abs(value)<1e-8)-1L,expected))
}
events <- do.call(rbind,reports)
write_precise(events,"verification/external/68nm04_fits.tsv")
print(aggregate(cbind(entries,failed,signs)~stage,events,sum))
print(events[which.max(events$max_abs),])
save_comparison(do.call(rbind,tables),"verification/external/68nm04.tsv")
stopifnot(sum(events$failed)==0)
