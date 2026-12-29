# Rscript verification/external/check_71abc.R
# Exact order for integer IDs, symbols, coordinate overlaps, exclusions
# and panel choices. Allow 5e-14 absolute plus 3e-14 relative for
# decimal interchange, including the upstream Sepp and RNA inputs.
source("verification/core/compare.R")
source("shared/precision.R")
root <- "71_purkinje_sites/tables"
old <- "../investigations/tet_reference"
ref <- file.path(old,"results")
checks <- list()
for (id in c("pc_rna","gene_regions","elements")) {
  file <- paste0(id,".tsv.gz")
  a <- read_tsv(file.path(root,file))
  b <- read_tsv(file.path(ref,file))
  float <- grep("^GSM|^pc(0|7|56|TK|FL|_flox_diff|_develop)|^supp3|^gc|_RNA$",
                names(b),value=TRUE)
  if (id=="elements") float <- character()
  checks[[id]] <- compare_tables(a,b,id,numeric_fields=float,atol=5e-14,rtol=3e-14)
  if (id=="gene_regions") {
    for (key in c("pc56","gc56","pc56_min","pc_develop","gc_develop","adult_RNA","p12_RNA")) {
      cut <- if (key=="pc56_min") 5 else if (key %in% c("pc56","gc56")) 10 else 0
      stopifnot(identical(a[[key]]>=cut,b[[key]]>=cut),identical(sign(a[[key]]),sign(b[[key]])))
    }
  }
}
# The old full-precision CPM table implies a unique integer count
# for every gene when scaled by the totals printed in panels_fixed.
libs <- read_tsv(file.path(root,"RNA_libraries.tsv"))
original <- readLines(file.path(old,"logs/panels_fixed.log"))
n <- grep("^RNA input",original)
d <- original[n+0:19]
numbers <- as.numeric(sub("^.* +([0-9]+[.]?[0-9]*) *$","\\1",d))
stopifnot(all(numbers[1:10]==libs$absent),all(numbers[11:20]==libs$assigned))
measure <- read_tsv(file.path(ref,"pc_rna.tsv.gz"))
raw <- read_tsv(file.path(root,"pc_counts.tsv.gz"))
counts <- sweep(as.matrix(measure[libs$sample]),2,libs$assigned,"*")/1e6
stopifnot(max(abs(counts-round(counts)),na.rm=TRUE)<1e-8)
checks$counts <- compare_tables(raw,data.frame(name=measure$name,round(counts)),"integer counts")
# Check all library correlations from the archived CPM values. Absent
# names are dropped pairwise before reranking the remaining values.
pairs <- cor(as.matrix(measure[libs$sample]),method="spearman",use="pairwise.complete.obs")
checks$rank <- compare_tables(file.path(root,"replicate_ranks.tsv"),
       data.frame(sample=rownames(pairs),pairs),"pairwise Spearman",numeric_fields=libs$sample,atol=5e-15)
research <- read_tsv(file.path(root,"RNA_agreement.tsv"))
statement <- grep("^published vs deposited",original,value=TRUE)
fields <- strsplit(statement," ")[[1]]
stopifnot(research$published==as.integer(fields[7]),research$with_both==as.integer(fields[8]),
          abs(research$rho-as.numeric(fields[6]))<5e-15)
# Derive the logged missing example from the named rows in the first
# script's traceback. Earlier failure preceded all panel output.
failure <- readLines(file.path(old,"logs/panels.log"))
line <- grep("print[(]out.loc",failure,value=TRUE)
wanted <- strsplit(gsub("'","",sub(".*\\[\\[(.*)\\]\\].*","\\1",line)),",",fixed=TRUE)[[1]]
lost <- setdiff(wanted,raw$name)
print(lost)
stopifnot(identical(lost,"Maco1"),any(grepl("KeyError:",failure)))
supp <- read_tsv(file.path(root,"publication_unmatched.tsv.gz"))
stopifnot(any(supp$name=="Maco1" & supp$reason=="supplement_only"))
write_precise(data.frame(name=wanted,present=wanted %in% raw$name),"verification/external/71a_display.tsv")
save_comparison(do.call(rbind,checks),"verification/external/71abc.tsv")
