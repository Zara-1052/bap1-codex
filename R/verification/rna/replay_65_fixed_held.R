# Rscript verification/rna/replay_65_fixed_held.R (mariner_env).
# Expose all selected weight vectors of the original held-control program.
source <- "../reviews/final/histone"
out <- "verification/rna/iterations/65_fixed/held"
stopifnot(!dir.exists(out))
dir.create(out,recursive=TRUE)
program <- readLines(file.path(source,"check_signal.R"))
program[startsWith(program,"w <-")] <- "w <- input"
program <- sub("write.table(x,file.path(w,file)","write.table(x,file.path(destination,file)",program,fixed=TRUE)
program <- sub("test_values <- crossprod(ww,v)","record(ww,parts,x$dev_id,key,training,spec,train,test)
                test_values <- crossprod(ww,v)",program,fixed=TRUE)
stopifnot(!any(grepl("Sys.getenv|write.table[(]x,file.path[(]w,",program)))
env <- new.env(parent=globalenv())
env$destination <- out
env$input <- source
env$record <- function(ww,parts,id,key,training,spec,train,test) {
  file <- file.path(out,paste0(key,"_",training,"_",spec,".rds"))
  saveRDS(list(dev_id=id,stratum=as.integer(parts),weights=ww,train=train,test=test),file)
}
eval(parse(text=program),envir=env)
saveRDS(list(summit=env$i,full=env$j),file.path(out,"paired_rows.rds"))
