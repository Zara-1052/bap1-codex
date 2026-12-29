# Rscript verification/contacts/check_32r.R
# Reproduce the writable-open failure on a private read-only copy of
# the original adult map. Compare the observed native-factor rank
# correlations using the successful runs for all twelve samples.
source("verification/contacts/compare.R")
prior <- "../investigations/contacts/logs"
input <- fread("32_promoters/tables/cooler_sources.tsv")[age == "adult" & sample == "ctrl_M1",path]
path <- file.path(tempdir(),"original.cool")
hictk <- file.path(Sys.getenv("HICTK_PREFIX","/home/ubuntu/miniconda3/envs/hictk"),"bin/hictk")
stopifnot(length(input) == 1L,file.copy(input,path),file.size(input) == file.size(path))
Sys.chmod(path,"0444")
stopifnot(file.access(path,2) != 0)
args <- c("balance","ice","--mode","cis","--in-memory","--threads","2","--ignore-diags","2",
          "--mad-max","5","--min-nnz","10","--min-count","0","--tolerance","1e-5","--max-iters","500",
          "--stdout","--tmpdir",shQuote(tempdir()),shQuote(path))
cat(hictk,paste(args,collapse = " "),"\n")
output <- suppressWarnings(system2(hictk,args,stdout = TRUE,stderr = TRUE))
print(tail(output,12))
stopifnot(attr(output,"status") == 1L,any(grepl("Permission denied|Read-only file system",output)),
          any(grepl("Read-only file system",readLines(file.path(prior,"ice-test.log")))))
old <- rbindlist(lapply(c("adult","P13"),function(age) {
    text <- grep("native ICE rank correlation with coverage",readLines(file.path(prior,paste0("contact_data-",age,"_ice.log"))),value = TRUE)
    fields <- strsplit(text," ",fixed = TRUE)
    data.table(age = age, sample = vapply(fields,"[[","",2L),rho = as.numeric(vapply(fields,tail,"",1L)))
}))
current <- fread("32_promoters/historical/ice_convention.tsv")
stopifnot(!any(current$old_gate),all(current$current_gate),all(current$multiply_cv > current$raw_cv),
          all(current$divide_cv < current$raw_cv))
checks <- list(rho = check_columns(current,old,"ICE sign",c("age","sample"),tolerance = 1e-12))
write_comparisons(checks,"32r.tsv")
