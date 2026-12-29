# Rscript verification/external/check_68ns0203.R
# Check every eligible position against the separately retained arrays
# and against chapter 56. Check every selected example in draw order.
# The two biochemical scores were archived at 12 significant digits.
source("verification/core/compare.R")
source("68_sites/linked_counts.R")
source("56_direction/selected_sites.R")
source_dir <- "../investigations/nanopore"
results <- file.path(source_dir,"results")
cache <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"scratch/nanopore")
path <- file.path(cache,"age_sites.npz")
rows <- read_tsv(file.path(results,"age_sites.tsv"))
stopifnot(digest::digest(file=path,algo="sha256")==rows$sha256)
old <- read_npz(path)
now <- tail_sites()
now$group_matrix <- now$masks
now$order <- colnames(now$masks)
details <- lapply(names(old),function(field) {
  x <- now[[field]]
  y <- old[[field]]
  stopifnot(length(x)==length(y),identical(dim(x),dim(y)),!anyNA(x),!anyNA(y))
  j <- which(x!=y)
  at <- j[1]
  data.frame(field,n=length(x),errors=length(j),first=at,actual=x[at],expected=y[at])
})
details <- do.call(rbind,details)
print(details)
write_precise(details,"verification/external/68ns02_arrays.tsv")
stopifnot(sum(details$errors)==0L,length(now$pos)==rows$dyads)
for (chr in autosomes) {
  x <- read_selected(chr)
  a <- x$nano_main
  b <- now$chrom==match(chr,autosomes)
  stopifnot(identical(x$pos[a],now$pos[b]),all(x$nano[a,,,]==now$raw[b,,,]),
    all(x$masks[a,tail_labels]==now$masks[b,]))
}
lines <- grep(" sites [0-9]+ tiles ",readLines(file.path(source_dir,"logs/tails.log")),value=TRUE)
tab <- read.table(text=lines)
support <- data.frame(label=paste(tab$V1,tab$V2,sep="_"),sites=tab$V4,tiles=tab$V6)
ev <- list(compare_tables(file.path(nano_site_tables,"age_support.tsv"),support,"tail_groups"))
for (file in c("coverage.tsv","coverage_chrom.tsv.gz")) {
  keys <- c(if (grepl("chrom",file)) "chrom","group","split","stage")
  ev[[file]] <- compare_tables(file.path(nano_site_tables,file),file.path(results,file),file,keys)
}
file <- "example_counts.tsv.gz"
ev$examples <- compare_tables(file.path(nano_site_tables,file),file.path(results,file),"examples",
     numeric_fields=c("dA","dTM"),atol=1e-13,rtol=5.1e-12)
save_comparison(do.call(rbind,ev),"verification/external/68ns0203.tsv")
