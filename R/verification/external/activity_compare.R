# Verification-only decoders and comparison of unrounded captures.
source("verification/core/compare.R")
source("87_activity_precision/date_measurements.R")
source("shared/retained_file.R")
data.table::setDTthreads(1L)
original <- "../investigations/discordance/results"
recorded <- "verification/external/iterations/87/precision"
earlier <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"scratch/discordance/activity_transfer")
capture <- function(name) read_parquet(file.path(recorded,paste0(name,".parquet")))
activity_result <- function(name) read_tsv(file.path(activity_tables,name))
check_source_files <- function(stem) {
  x <- read_tsv(file.path(original,paste0(stem,".tsv")))
  path <- vapply(file.path("..",x$file),local_object,"")
  sha <- function(f) digest::digest(file=f,algo="sha256",serialize=FALSE)
  d <- data.frame(file=x$file,bytes=file.size(path),sha256=unname(vapply(path,sha,"")))
  compare_tables(d,x,stem)
}

# Projection uses R cross-products and a symmetric pseudoinverse.
# Require all ordered design fingerprints and membership exactly,
# 1e-9 absolute on projected moments. Inversions allow 1e-8 +
# 1e-9 relative including condition numbers up to approximately 5e4.
compare_projections <- function(stage) {
  result <- list()
  ref <- capture("inputs")
  selected <- ref[startsWith(ref$model,paste0(stage,"_")), ]
  inputs <- activity_result(paste0(stage,"_inputs.tsv"))
  result$inputs <- compare_tables(inputs,selected,"input signatures","model")
  ids <- readRDS(file.path(activity_tables,paste0(stage,"_members.rds")))
  calculated <- readRDS(file.path(activity_tables,paste0(stage,"_grams.rds")))
  name <- if (stage=="main") "main_moments.npz" else "sensitivity_moments.npz"
  grams <- read_npz(file.path(recorded,name))
  stopifnot(setequal(names(grams),selected$model))
  for (label in names(ids)) {
    id <- paste(stage,label,sep="_")
    result[[id]] <- compare_tables(ids[[label]],capture(paste0("members_",id)),paste(id,"positions"))
    A <- aperm(simplify2array(calculated[[label]]),c(3,1,2))
    B <- grams[[id]]
    stopifnot(identical(dim(A),dim(B)))
    result[[paste0(id,"_projected")]] <- compare_tables(data.frame(value=c(A)),data.frame(value=c(B)),
                                         paste(id,"moments"),NULL,"value",1e-9)
  }
  result
}
check_associations <- function(name,keys,real=NULL,file=NULL) {
  x <- activity_result(if (is.null(file)) paste0(name,".tsv") else file)
  y <- capture(name)
  old <- read_tsv(file.path(original,if (is.null(file)) paste0(name,".tsv") else file))
  if ("valid" %in% names(old)) old$valid <- as.logical(old$valid)
  stopifnot(!anyDuplicated(x[keys]),!anyDuplicated(y[keys]))
  exact <- c(keys,"n","genome_ok","datetests","date_ok","n_valid","valid")
  if (is.null(real)) real <- setdiff(names(x),exact)
  if ("valid" %in% names(x)) {
    id <- match(do.call(paste,x[keys]),do.call(paste,y[keys]))
    for (field in intersect(c("slope","partial_r","slope_lo","slope_hi","partial_r_lo","partial_r_hi",
                               "std_effect_lo","std_effect_hi"),names(x))) {
      if (!all(sign(x[[field]])==sign(y[[field]][id]),na.rm=TRUE)) stop(name," changed sign in ",field)
    }
  }
  list(compare_tables(x,y,name,keys,real,1e-8,1e-9),
       compare_tables(x,old,paste(name,"text"),keys,real,1e-8,1e-9))
}
