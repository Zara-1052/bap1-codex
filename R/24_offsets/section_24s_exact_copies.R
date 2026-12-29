# 24_offsets/section_24s_exact_copies.R
# Are single-file plots independent samples or copies of earlier tracks?
# Unit is a candidate pair of same-length BigWig files.
# Inputs are the laboratory and synchronized BigWig directories and 24p.
# Outputs are tables/bw_inventory.tsv, md5_copies.tsv and subfolders.tsv.
# Working directory is research/R
# Rscript 24_offsets/section_24s_exact_copies.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "24_offsets/tables"
directories <- c("/data/rs_256","/data2/rs_256","/media/rs_256",Sys.getenv("BAP1_REPOS","/data2/codex/repos"))
norm <- "/media/rs_256/normalization"
catalog <- fread(file.path(out,"sets.tsv"),colClasses="character",na.strings="NA")

# 24s.1  Compare physical files of the same size ----
# The discovery pass covers all four roots and does not follow symlinks.
# File size narrows the search. MD5 tests identity as in the original audit.
lines <- system2("find",c(shQuote(directories),"-name","'*.bw'","-type","f","-printf","'%s\\t%p\\n'"),stdout=TRUE)
stopifnot(is.null(attr(lines,"status")))
inventory <- fread(text=paste(lines,collapse="\n"),sep="\t",header=FALSE,col.names=c("size","path"))
stopifnot(!anyDuplicated(inventory$path))
write_precise(inventory,file.path(out,"bw_inventory.tsv"))
base <- catalog[base_path!="",.(set_id,track,role="base",path=base_path)]
plotted <- catalog[,.(set_id,track,role="plotted",path)]
queries <- rbind(plotted,base)
queries[,size:=inventory$size[match(path,inventory$path)]]
stopifnot(!anyNA(queries$size))
pairs <- merge(queries,inventory[,.(size,copy_path=path)],by="size",allow.cartesian=TRUE)[copy_path!=path]
check <- unique(c(pairs$path,pairs$copy_path))
cat(nrow(inventory),"files,",nrow(pairs),"same-size pairs,",length(check),"hashes required\n")
checksum <- tools::md5sum(check)
stopifnot(!anyNA(checksum))
pairs[,md5:=unname(checksum[path])]
pairs[,copy_md5:=unname(checksum[copy_path])]
pairs[,identical:=md5==copy_md5]
pairs[,size:=NULL]
setcolorder(pairs,c("set_id","track","role","path","md5","copy_path","copy_md5","identical"))
print(pairs[, .N,by=.(role,identical)])
write_precise(pairs,file.path(out,"md5_copies.tsv"))

# 24s.2  Inspect omitted laboratory subdirectories ----
# File names containing a genotype label also occur in non-cerebellar
# comparisons. Print those names before deciding which runs are in scope.
extra <- inventory[startsWith(path,paste0(norm,"/")) & dirname(path)!=norm & endsWith(path,"_rnorm.bw")]
extra[,folder:=dirname(path)]
extra[,genotype_name:=grepl("ctrl|mut",basename(path),ignore.case=TRUE)]
print(extra[,.(n=.N,genotype_labels=sum(genotype_name)),by=folder])
print(extra[genotype_name==TRUE,path])
write_precise(extra,file.path(out,"subfolders.tsv"))
cat("Saved BigWig identity tests in",out,"\n")

