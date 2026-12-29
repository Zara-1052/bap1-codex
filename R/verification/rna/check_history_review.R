# From research/R   Rscript verification/rna/check_history_review.R
# Check whether every earlier version has a current path and local evidence.
out <- "verification/rna"
read <- function(name) read.delim(file.path(out,paste0(name,".tsv")),quote="",check.names=FALSE)
review <- read("history_review")
programs <- read("history_programs")
receipts <- read("history_launches")
figures <- read("history_figure_versions")
edited <- read("history_edits")
map <- read("coverage")
inventory <- read.delim("verification/core/history/program_history.tsv",quote="")
owned <- grepl("^investigations/(rna|long_genes|composition)/|^reviews/opus_audit/snp_blocks/",inventory$example_path)
expected <- inventory[owned & inventory$same_bytes_now=="",]
stopifnot(!anyDuplicated(review$object),nrow(review)==nrow(expected),
          setequal(review$object,expected$object))
i <- match(review$object,expected$object)
j <- match(review$object,programs$object)
stopifnot(identical(review$source,expected$example_path[i]),
          identical(review$source,programs$source[j]),all(expected$sha256[i]==programs$sha256[j]),
          all(file.exists(review$section)),all(file.exists(review$evidence)))
for (k in seq_len(nrow(review))) {
  r <- review[k,]
  version <- programs[j[k],]
  matching <- map[map$source==r$source & map$section==r$section,]
  stopifnot(nrow(matching)>0L,any(grepl(substr(r$object,1,8),matching$responsibility,fixed=TRUE)),
            sum(edited$object==r$object)==version$edit_blocks,
            sum(receipts$object==r$object)==version$receipts)
}
prior <- subset(figures,version=="earlier" & grepl("\\.pdf$",source))
paths <- file.path(out,"iterations/history",basename(prior$source))
hashes <- vapply(paths,function(file) digest::digest(file=file,algo="sha256"),character(1))
stopifnot(nrow(prior)==3L,all(hashes==prior$sha256))
cat(nrow(review),"earlier objects,",nrow(receipts),"logged commands,",nrow(edited),"edits and",
    nrow(figures),"archived figure versions checked.\n")
