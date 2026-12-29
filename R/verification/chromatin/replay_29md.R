# Compare unrounded original model parameters and output diagnostics.
# Set BAP1_ME1_REPLAY to a fresh directory below private TMPDIR.
# Use mariner_env R and BAP1_LAB_R pointing to joint_state Rscript.
folder <- Sys.getenv("BAP1_ME1_REPLAY")
lab <- Sys.getenv("BAP1_LAB_R")
local <- file.path(R.home("bin"),"Rscript")
archive <- normalizePath("../investigations/polycomb")
stopifnot(nzchar(folder),dir.create(folder,recursive=FALSE),file.exists(lab))
for (name in c("home","cache","config","library","data")) dir.create(file.path(folder,name))
Sys.setenv(HOME=file.path(folder,"home"),R_USER=file.path(folder,"home"),
      XDG_CACHE_HOME=file.path(folder,"cache"),XDG_CONFIG_HOME=file.path(folder,"config"),
      XDG_DATA_HOME=file.path(folder,"data"),R_LIBS_USER=file.path(folder,"library"),PC=archive)
root <- normalizePath("verification/chromatin")
old <- getwd()
setwd(folder)
run_source <- function(source,task) {
  path <- file.path(archive,"code",paste0(source,".R"))
  target <- file.path(folder,paste0(source,"_",task,".R"))
  cat(path,digest::digest(file=path,algo="sha256",serialize=FALSE),"\n")
  code <- readLines(path)
  dest <- file.path(folder,task)
  if (!dir.exists(dest)) dir.create(dest)
  Sys.setenv(CAPTURE=dest)
  if (source=="me1_variability") {
    leave <- "dst <- file.path(base,path)"
    replace <- 'dst <- file.path(Sys.getenv("CAPTURE"),path)
      saveRDS(v,paste0(dst,".rds"))'
    program <- local
  } else {
    leave <- "f<-file.path(root,name)"
    replace <- 'f <- file.path(Sys.getenv("CAPTURE"),name)
      saveRDS(d,paste0(f,".rds"))'
    program <- lab
  }
  stopifnot(sum(grepl(leave,code,fixed=TRUE))==1L)
  code <- sub(leave,replace,code,fixed=TRUE)
  writeLines(code,target)
  status <- system2(program,c(target,task))
  if (status!=0) stop("Original replay failed at ",task)
}
for (task in c("coding","ref_raw","labels_depth","labels_TMM")) run_source("me1_variability",task)
for (task in c("coding","ref_raw")) run_source("me1_independent",task)
setwd(old)
cat("Captured all unrounded edgeR and DESeq2 model outputs.\n")
