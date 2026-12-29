source("verification/external/direction_checks.R")
recovery <- file.path("verification/external/iterations/59d",Sys.getenv("D59_RUN","recovery"))
cerebellar_reference <- "../investigations/cerebellar_dnmt/results"
recovered_table <- function(stage,file)
  read_parquet(file.path(recovery,stage,paste0(file,".parquet")))
dnmt_file <- function(file,stage,keys,fields,atol=0,rtol=0,folder=dnmt_tables,signs=character()) {
  name <- paste0(file,".tsv")
  if (file.exists(file.path(folder,paste0(name,".gz")))) name <- paste0(name,".gz")
  # Four numeric column names are age screens in splits.tsv.gz.
  x <- data.table::fread(file.path(folder,name),header=TRUE,sep="\t",na.strings="NA",
          check.names=FALSE,integer64="double",data.table=FALSE,nThread=1L)
  y <- if (is.null(stage)) read_tsv(file.path(cerebellar_reference,name)) else recovered_table(stage,file)
  for (key in keys) if (!is.numeric(x[[key]]) || !is.numeric(y[[key]])) {
    x[[key]] <- as.character(x[[key]])
    y[[key]] <- as.character(y[[key]])
  }
  stopifnot(!anyDuplicated(x[keys]),!anyDuplicated(y[keys]))
  tag <- function(d) do.call(paste,d[keys])
  j <- match(tag(x),tag(y))
  if (anyNA(j)) {print(head(x[is.na(j),keys]));stop("Unexpected row in ",file)}
  for (field in signs) {
    i <- which(sign(x[[field]])!=sign(y[[field]][j]))
    if (length(i)) {
      print(head(data.frame(x[i,keys],current=x[[field]][i],reference=y[[field]][j[i]])))
      stop("Sign difference in ",field)
    }
  }
  compare_tables(x,y,file,keys,fields,atol,rtol)
}
