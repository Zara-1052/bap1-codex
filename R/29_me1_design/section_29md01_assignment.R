# 29_me1_design/section_29md01_assignment.R
# Can Bap1 genotype be separated from collection and sex among the eight H3K27me1 libraries?
# Unit    one preparation and one potential exchange of labels within collection and sex
# Inputs  29c07 coding and RefSeq rosters, 29c12 counts and depths, original fragment receipts
# Outputs 29_me1_design/tables/ sample roster, balances, all labelings and two count matrices
# From research/R in mariner_env run
# Rscript 29_me1_design/section_29md01_assignment.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_me1_design/tables"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
coding <- "29_coding/tables"
s <- fread(file.path(coding,"coding_me1_libraries.tsv"),colClasses=list(character="collection"))
counts <- fread(file.path(coding,"coding_me1_counts.tsv.gz"))[mode=="map30"]
origins <- "../investigations/fragments/results"
genes <- fread(file.path(coding,"coding_genes.tsv.gz"),dec=".")[eligible==TRUE]
unions <- fread(file.path(coding,"coding_references.tsv.gz"),dec=".")[reported==TRUE]

# 29md01.1  Inspect the library strata and measured depths ----
# Both genotypes have one male and one female at P63 and
# two males at P78. The sex contrast comes from P63 alone.
s[,group:=as.integer(condition=="mut")]
s[,date:=as.integer(collection=="2024-10-25")]
s[,female:=as.integer(sex=="female")]
s[,stratum:=paste(collection,sex,sep="_")]
stopifnot(identical(s$group,rep(0:1,each=4L)),identical(s$age,rep(c("P63","P63","P78","P78"),2L)),
   identical(s$date,rep(c(0L,0L,1L,1L),2L)),identical(s$female,rep(c(0L,1L,0L,0L),2L)),
   all(s$rep==rep(1:4,2L)))
balances <- s[,.(libraries=.N),by=.(age,collection,sex,condition)]
print(balances)
write_precise(balances,file.path(out,"me1_balanced_collection.tsv"))
receipts <- lapply(seq_len(nrow(s)),function(i) {
  x <- jsonlite::fromJSON(file.path(origins,paste0(s$key[i],"_complete.json")))
  stopifnot(x$sha256==s$sha256[i],x$label==s$label[i],x$autosomes==s$expected[i],x$mapq30==s$map30[i])
  as.data.table(x[c("source","raw_pairs","all_pairs","proper","autosomes","mapq30","median_length")])
})
meta <- cbind(s,rbindlist(receipts))
write_precise(meta,file.path(out,"library_records.tsv"))

# 29md01.2  Enumerate all valid assignments within these strata ----
# One of two, one of two and two of four mutant labels. The
# two P78 males in each genotype need no inferred pair IDs.
grid <- expand.grid(male63=c(1L,5L),female63=c(2L,6L),male78=1:6)
choices <- combn(c(3L,4L,7L,8L),2L)
labels <- matrix(0L,nrow(grid),8L,dimnames=list(NULL,s$key))
for (i in seq_len(nrow(grid))) {
  selected <- c(grid$male63[i],grid$female63[i],choices[,grid$male78[i]])
  labels[i,selected] <- 1L
  stopifnot(all(table(s$stratum,labels[i,])==table(s$stratum,s$group)))
}
observed <- apply(labels,1L,function(x)all(x==s$group))
stopifnot(sum(observed)==1L,!anyDuplicated(labels,MARGIN=1L))
label_key <- cbind(assignment=seq_len(nrow(grid)),original=observed,as.data.table(labels))
print(label_key[original==TRUE])
write_precise(label_key,file.path(out,"me1_label_design.tsv"))

# 29md01.3  Keep all rows for the FDR denominator ----
for (region in c("coding","ref_raw")) {
  d <- if (region=="coding") genes else unions
  width <- if (region=="coding") d$retained_bp else d$gene_bp
  z <- counts[scope==region]
  matched <- z[match(d$id,id)]
  stopifnot(!anyDuplicated(z$id),identical(matched$id,d$id),all(matched$bp==width))
  y <- as.matrix(matched[,s$key,with=FALSE])
  rownames(y) <- d$id
  storage.mode(y) <- "integer"
  stopifnot(min(y)>=0L)
  cat(region,nrow(y),"rows,",sum(rowSums(y)>=15L),"eligible for the eight-library fit\n")
  saveRDS(list(d=d,meta=meta,counts=y,labels=label_key),file.path(out,paste0(region,"_inputs.rds")))
}
cat("Saved sample identities and assignments in",out,"\n")
