# Shared comparisons for the adult EM screens. The Python capture stores
# unrounded results and confirms the corresponding archived TSV separately.
source("verification/core/compare.R")
source("57_em/strand_model.R")
data.table::setDTthreads(1L)
em_reference <- "../investigations/em_strands/results"
em_iterations <- "verification/external/iterations/57"
em_hash <- function(x) digest::digest(writeBin(as.integer(x),raw(),size=4L,endian="little"),
                                     algo="sha256",serialize=FALSE)
em_test <- function(name,stage,keys,atol=0,rtol=0,exact=character(),
                    directions=c("estimate","value","lo","hi","pool_lo","pool_hi","chr_lo","chr_hi")) {
  path <- paste0(name,".tsv")
  if (file.exists(file.path(em_reference,paste0(path,".gz")))) path <- paste0(path,".gz")
  a <- read_tsv(file.path(em_tables,path))
  b <- if (is.null(stage)) read_tsv(file.path(em_reference,path)) else
     read_parquet(file.path(em_iterations,stage,paste0(name,".parquet")))
  for (field in intersect(c("screen","assignment","age_pair"),keys)) {
    width <- if (field=="assignment") 4L else 2L
    standard <- function(x) sprintf("%0*d",width,as.integer(x))
    a[[field]] <- standard(a[[field]])
    b[[field]] <- standard(b[[field]])
  }
  key <- function(x) do.call(paste,c(x[keys],sep="|"))
  i <- match(key(b),key(a))
  if (anyNA(i) || anyDuplicated(a[keys]) || anyDuplicated(b[keys])) {
    print(head(b[is.na(i)|duplicated(b[keys]),keys]))
    print(head(a[duplicated(a[keys]),keys]))
    stop("Check keys for ",name)
  }
  # Counts, selections, explicit decisions, exclusions and omitted fields
  # have no tolerance. Record any zero crossing even in an accepted fit.
  for (field in intersect(names(b),directions)) {
    changed <- which(sign(a[[field]][i])!=sign(b[[field]]))
    if (length(changed)) {
      print(head(b[changed,c(keys,field)]))
      print(head(a[i[changed],c(keys,field)]))
      stop(name," sign discrepancy ",field," in ",length(changed)," cases")
    }
  }
  continuous <- setdiff(names(b)[vapply(b,is.numeric,TRUE)],c(keys,exact))
  compare_tables(a,b,name,keys,continuous,atol,rtol)
}
em_membership <- function(selection,stage,key) {
  old <- read_tsv(file.path(em_iterations,stage,"membership.tsv"))
  stopifnot(!anyDuplicated(selection[key]),!anyDuplicated(old[key]))
  compare_tables(selection,old,paste(stage,"ordered membership"),key)
}
