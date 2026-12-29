# Verify all copy candidates, their digests and membership, and the
# chr19 grid checks. Correlations of over a million log intensities are
# compared at 1e-12. Discrete membership and candidate counts are exact.
library(data.table)
source("verification/chromatin/compare_tables.R")
out <- "24_offsets/tables"
origin <- "../reviews/opus_audit/offset_marks"
ref <- file.path(origin,"results")
check <- file.path(origin,"verify/results")
logs <- file.path(origin,"logs")
audit <- file.path(origin,"verify/logs")
read_results <- function(path,...,chars=character()) {
  x <- fread(file.path(path,...),na.strings=c("","NA"),colClasses=if(length(chars)) list(character=chars) else NULL,
             check.names=FALSE,integer64="double")
  for (k in names(x)[vapply(x,is.character,TRUE)]) {
    set(x,i=which(x[[k]]==""),j=k,value=NA_character_)
  }
  x
}

inventory <- fread(file.path(ref,"bw_inventory.tsv"),header=FALSE,col.names=c("size","path"))
current <- read_results(out,"bw_inventory.tsv")
# The synchronized H2A.Z controls moved into dev. Keep any new paths
# separate from the historical population before comparing the hashes.
relocate <- function(path) sub("/milo/h2az_methylation_analyses/bigwigs/(sorted_H2AZ[^/]+[.]bw)$",
                               "/milo/h2az_methylation_analyses/bigwigs/dev/\\1",path)
inventory[,original:=path]
inventory[,path:=relocate(path)]
stopifnot(!anyDuplicated(inventory$path))
prior <- current[path %in% inventory$path]
added <- current[!path %in% inventory$path]
compare_tables("24s_inventory",prior,inventory[,.(path,size)],"path")
old <- read_results(ref,"md5_copies.tsv")
fresh <- read_results(out,"md5_copies.tsv")
aliases <- old[copy_path!=relocate(copy_path),.(previous=copy_path,current=relocate(copy_path),copy_md5)]
old[,copy_path:=relocate(copy_path)]
compare_tables("24s_md5",fresh[copy_path %in% inventory$path],old,
               c("set_id","track","role","path","copy_path"))
moves <- inventory[path!=original,.(previous=original,current=path,size)]
moves[,copy_md5:=aliases$copy_md5[match(current,aliases$current)]]
fwrite(moves,"verification/chromatin/24s_moved.tsv",sep="\t")
fwrite(added,"verification/chromatin/24s_added.tsv",sep="\t")
fwrite(fresh[copy_path %in% added$path],"verification/chromatin/24s_extra_pairs.tsv",sep="\t")
cat("Moved and digest-verified",nrow(aliases),"new paths",nrow(added),
    "added identical candidates",fresh[copy_path %in% added$path,sum(identical)],"\n")
extra <- read_results(out,"subfolders.tsv")
report <- readLines(file.path(logs,"subfolder_check.log"))
folder <- grep("^ *[0-9]+ /",report,value=TRUE)
x <- extra[,.(n=.N),by=folder]
y <- fread(text=paste(trimws(folder),collapse="\n"),header=FALSE,col.names=c("n","folder"))
compare_tables("24s_subfolders",x,y,"folder")
stopifnot(setequal(extra[genotype_name==TRUE,path],grep("^/",report,value=TRUE)))

