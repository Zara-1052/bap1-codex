source("verification/chromatin/compare_printed.R")
source("shared/formats.R")
source("shared/precision.R")
reference <- "../investigations/polycomb/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb")
record <- function(path,...,chars=character()) {
  t <- fread(file.path(path,...),sep="\t",dec=".",na.strings=c("NA",""),integer64="double",
             colClasses=if (length(chars)) list(character=chars) else NULL)
  for (q in names(t)[vapply(t,is.character,TRUE)]) set(t,i=which(t[[q]]==""),j=q,value=NA_character_)
  t
}
old <- function(name,...) record(reference,name,...)
new <- function(name,...) record(out,name,...)
out <- "29_trimethyl/tables"
replay <- Sys.getenv("BAP1_TRI_REPLAY")
proof <- "verification/chromatin"
# Independently verify both input inventories. The HDF5 files
# and generated text use new encodings in the R tree.
a <- old("tri_positions_inputs.tsv")
b <- new("tri_positions_inputs.tsv")
stopifnot(setequal(a$file,b$file),!anyDuplicated(b$file))
b[,path:=sub("^BAP1_BINS",Sys.getenv("BAP1_BINS"),path)]
for (recorded in list(a,b)) {
   paths <- recorded$path
   stopifnot(all(file.size(paths)==recorded$bytes),
      all(vapply(paths,digest::digest,"",algo="sha256",file=TRUE)==recorded$sha256))
}
cat("Both 40-file receipts verified\n")
# Prefix sums may differ from direct dot products by roundoff.
# Both implementations must meet the direct check during execution.
# Allow 1e-8 absolute for retained track means and direct-check maxima.
for (panel in c("genes","blocks")) {
  file <- paste0("tri_positions_",panel,".tsv.gz")
  x <- new(file)
  key <- if (panel=="genes") "id" else c("id","block")
  compare_tables(paste0("29tk01_",panel),x,old(file),key,grep("^adult_",names(x),value=TRUE),1e-8)
}
compare_tables("29tk01_direct",new("tri_positions_checks.tsv"),old("tri_positions_checks.tsv"),
     c("chrom","track"),"max_difference",1e-8)
# All slopes and their deletion intervals use the prior
# independent OLS bounds of 1e-8 plus 1e-10 relative.
# Forecasts, profile means and error rates require 1e-9.
trials <- list()
for (stage in c("initial","all")) {
  folder <- file.path(replay,stage)
  prior <- if (stage=="initial") reference else folder
  prefix <- paste0("tri_prediction_",stage,"_")
  tag <- paste0("29tk03_",stage,"_")
  key <- c("scope","outcome","version","proxy","subset")
  keys <- list(summary=c(key,"model"),coefficients=c(key,"model","feature"),folds=c(key,"model","chrom"),
               profile=c("scope","subset","proxy"),increments=c(key,"smaller","larger"),
               selection=c(key[1:4],"smaller","larger"))
  for (field in names(keys)) {
    file <- paste0(prefix,field,if (field %in% c("folds","coefficients")) ".tsv.gz" else ".tsv")
    x <- new(file)
    continuous <- setdiff(names(x)[vapply(x,is.numeric,TRUE)],c("n","genes","negative","n_features","better","worse"))
    thresholds <- intersect(continuous,c("Q2","delta","low","high","chr_lo","chr_hi"))
    compare_tables(paste0(tag,field),x,record(prior,file),keys[[field]],continuous,
        if (field=="coefficients") 1e-8 else 1e-9,1e-10,
        setNames(rep(list(0),length(thresholds)),thresholds))
  }
  captured <- record(folder,"predictions.tsv")
  details <- readRDS(file.path(out,paste0(prefix,"predictions.rds")))
  for (fit in details) {
    ids <- captured[fit$key,on=key]
    stopifnot(nrow(ids)==7L,setequal(ids$model,names(fit$features)))
    panel <- record(folder,paste0(ids[model=="core",index],".tsv.gz"))
    stopifnot(identical(panel$id,fit$units$id),identical(panel$chrom,fit$units$chrom),
          all(panel$block==fit$units$block),max(abs(panel$weight-fit$units$weight))<1e-12)
    for (i in seq_len(nrow(ids))) {
      model <- ids$model[i]
      stopifnot(identical(paste(fit$features[[model]],collapse=","),ids$predictors[i]))
      score <- readBin(file.path(folder,paste0(ids$index[i],".pred")),numeric(),n=nrow(panel)+1L,endian="little")
      stopifnot(length(score)==nrow(panel))
      trials[[length(trials)+1L]] <- cbind(stage=stage,fit$key,model=model,
           response_error=max(abs(panel$observed-fit$units$observed)),
           null_error=max(abs(panel$baseline-fit$units$baseline)),max_error=max(abs(score-fit$predicted[[model]])))
    }
  }
}
trace <- rbindlist(trials)
write_precise(trace,file.path(proof,"29tk03_predictions.tsv"))
print(trace[,.(models=.N,predictions=sum(n),worst=max(max_error),largest_null=max(null_error)),by=stage])
stopifnot(max(trace$max_error)<1e-9,max(trace$response_error)<1e-9,max(trace$null_error)<1e-9)

