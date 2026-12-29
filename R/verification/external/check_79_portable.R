# Rscript verification/external/check_79_portable.R
# Minimal file set, direct Rscript invocation. All files stay in private
# scratch. Negative control changes the donor map only in an isolated copy.
source("79_same_sites/laptop_data.R")
scratch <- tempfile("local79_",tmpdir=Sys.getenv("TMPDIR",tempdir()))
dir.create(scratch,recursive=TRUE)
run <- file.path(scratch,"R")
dir.create(run)
evidence <- "verification/external/iterations/79"
scripts <- c("shared/formats.R","shared/intervals.R","shared/measurements.R","shared/precision.R",
             "38_gene_contacts/sites.R","38_gene_contacts/strand_counts.R","45_acquisition/genomic_intervals.R",
             "79_same_sites/laptop_data.R","79_same_sites/laptop_estimates.R","79_same_sites/section_79h_laptop.R")
inputs <- c(unname(local_inputs),scripts)
stopifnot(!anyDuplicated(inputs))
paths <- file.path(run,inputs)
for (folder in unique(dirname(paths))) dir.create(folder,recursive=TRUE,showWarnings=FALSE)
stopifnot(all(file.copy(inputs,paths)))
sha <- function(files) unname(vapply(files,function(f) digest::digest(file=f,algo="sha256"),""))
before <- sha(inputs)
stopifnot(identical(before,sha(paths)))
cat("Staged",sum(file.size(local_inputs)),"bytes of data in",length(local_inputs),"files\n")
write_precise(data.frame(file=inputs,bytes=file.size(inputs),sha256=sha(inputs)),
              "verification/external/79_portable_inputs.tsv")
check_run <- function() {
  here <- setwd(run)
  on.exit(setwd(here))
  env <- c(paste0("BAP1_WORK=",scratch),paste0("BAP1_REPOS=",scratch),
        paste0("HOME=",scratch),paste0("TMPDIR=",scratch),paste0("RETICULATE_PYTHON=",scratch,"/none"))
  suppressWarnings(system2(file.path(R.home("bin"),"Rscript"),tail(scripts,1L),
              stdout=TRUE,stderr=TRUE,env=env))
}
good <- check_run()
writeLines(good,file.path(evidence,"isolated.log"))
if (!is.null(attr(good,"status"))) stop(tail(good,8))
files <- file.path(local_tables,c("local_estimates.tsv","local_sources.tsv","local_sites.tsv",
                                "local_support.tsv","local_profiles.rds","local_inputs.tsv"))
stopifnot(identical(sha(files),sha(file.path(run,files))))
cat("Isolated estimates, measurements, support, assignment arrays and input records identical\n")

# A file hash is insufficient to test that the donor link itself is checked.
# Swap ctrl_M1 with mut_M1, i.e. six donor records, after the positive test.
file <- file.path(run,local_inputs[["donors"]])
d <- read.delim(file)
i <- d$em_sample %in% c("ctrl_M1","mut_M1")
stopifnot(sum(i)==6L)
d$em_sample[i] <- ifelse(d$em_sample[i]=="ctrl_M1","mut_M1","ctrl_M1")
write.table(d,file,sep="\t",row.names=FALSE,quote=FALSE)
negative <- check_run()
writeLines(negative,file.path(evidence,"swapped.log"))
stopifnot(!is.null(attr(negative,"status")),any(grepl("Inconsistent adult EM assignment",negative,fixed=TRUE)),
          identical(sha(inputs),before))
cat("Swapping six donor-to-EM assignments was rejected for the expected reason\n")
