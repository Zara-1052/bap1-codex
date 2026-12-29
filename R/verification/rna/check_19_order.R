# From research/R after the alternate 19d pass run   Rscript verification/rna/check_19_order.R
# Assign RNA_NETWORK=verification/contacts/network_order and
# RNA_CONTACT_OUTPUT=verification/rna/19_order when running 19d for this check.
source("verification/rna/check_table.R")
new <- "verification/rna/19_order"
old <- "verification/rna/iterations/19d_supplied"
evidence <- "verification/rna/19_order.tsv"
manifest <- read.delim(file.path(new,"contact_inputs.tsv"))
original <- read.delim(file.path(old,"contact_inputs.tsv"))
stopifnot(nrow(manifest) == 31L,all(startsWith(manifest$path,"verification/contacts/network_order/")),
          identical(manifest[c("tag","map","step","n_bins")],original[c("tag","map","step","n_bins")]))
checks <- list()
full <- list.files(new)
full <- setdiff(full,"contact_inputs.tsv")
sha <- function(folder) vapply(file.path(folder,full),function(p)
  digest::digest(file=p,algo="sha256",serialize=FALSE),"",USE.NAMES=FALSE)
hashes <- data.frame(file=full,current=sha(new),prior=sha(old))
hashes$same <- hashes$current==hashes$prior
write.table(hashes,"verification/rna/19_order_files.tsv",sep="\t",row.names=FALSE,quote=FALSE)
print(hashes[c("file","same")])
checks$segments <- compare_sheet(file.path(new,"contact_segments.tsv.gz"),
  file.path(old,"contact_segments.tsv.gz"),"contact_segments",atol=0,rtol=0)
for (tag in unique(manifest$tag)) {
  suffix <- paste0(tag,"_contacts.rds")
  a <- readRDS(file.path(new,suffix))
  b <- readRDS(file.path(old,suffix))
  checks[[tag]] <- compare_sheet(a,b,tag,atol = 0,rtol = 0)
  body <- paste0(tag,"_counts_unrounded.rds")
  checks[[body]] <- compare_sheet(readRDS(file.path(new,body)),readRDS(file.path(old,body)),body,atol=0,rtol=0)
  for (file in paste0(tag,c("_counts.tsv.gz","_transcript_unions.tsv"))) {
    if (tag == "public_extended" && endsWith(file,"unions.tsv")) next
    checks[[file]] <- compare_sheet(file.path(new,file),file.path(old,file),file,atol = 0,rtol = 0)
  }
}
write_checks(do.call(rbind,checks),evidence)
