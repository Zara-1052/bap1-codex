# Compare every genotype assignment and its null contrast with
# the recorded fixed-membership source, using a fresh isolated
# destination for both the final table and diagnostic capture.
library(data.table)
setDTthreads(1L)
base <- normalizePath("../investigations/polycomb")
scratch <- file.path(Sys.getenv("BAP1_FOUR_REPLAY"),"labels")
stopifnot(dir.create(scratch,recursive=FALSE))
Sys.setenv(PC=base,BAP1_LABELS=scratch)
path <- file.path(base,"code/methyl_validate.R")
cat(path,digest::digest(file=path,algo="sha256",serialize=FALSE),"\n")
code <- readLines(path)
dest <- 'file.path(root,"results","methyl_validation.tsv")'
stopifnot(sum(grepl(dest,code,fixed=TRUE))==1L,sum(grepl("alt <- drop(perm%*%v)",code,fixed=TRUE))==1L)
code <- sub(dest,'file.path(Sys.getenv("BAP1_LABELS"),"methyl_validation.tsv")',code,fixed=TRUE)
capture <- 'alt <- drop(perm%*%v)
          tag <- paste(population,which,scale,scenario,contrast,sep="_")
          saveRDS(list(perm=perm,alt=alt,meta=info),
                  file.path(Sys.getenv("BAP1_LABELS"),paste0(tag,".rds")))'
code <- sub("alt <- drop(perm%*%v)",capture,code,fixed=TRUE)
copy <- file.path(scratch,"methyl_validate.R")
writeLines(code,copy)
source(copy,local=new.env(parent=globalenv()))

