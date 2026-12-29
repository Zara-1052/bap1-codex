# 71_purkinje_sites/section_71a_purkinje_RNA.R
# Which genes are expressed in normal adult Purkinje cells?
# Unit: a deposited gene symbol in one Purkinje RNA library.
# Inputs: GSE166423 RAW.tar, 41a GEO metadata and published supplement 3.
# Outputs: 71_purkinje_sites/tables/{pc_rna.tsv.gz,pc_counts.tsv.gz,
# RNA_libraries.tsv,RNA_discarded.tsv,publication_unmatched.tsv.gz,
# RNA_agreement.tsv,replicate_ranks.tsv}
# Working directory: research/R
# Rscript 71_purkinje_sites/section_71a_purkinje_RNA.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
tables <- "71_purkinje_sites/tables"
dir.create(tables,recursive=TRUE,showWarnings=FALSE)
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
archive <- file.path(work,"downloads/geo/GSE166423_RAW.tar")
supplement <- file.path(work,"downloads/tet_reference/supp3.xlsx")
samples <- read.delim("41_development/tables/GSE166423_samples.tsv")
labels <- c("pc0","pc7","pc56","pcTK","pcFL")
offset <- .5
data.table::setDTthreads(1L)

# 1. The normal developmental series ends at P56. Compare TKO RNA
# to its floxed controls separately. The merged adult WT DNA track
# has no equivalently labelled Cre-negative control in this deposit.
files <- untar(archive,list=TRUE)
libraries <- data.frame(sample=sub("_.*","",files),file=files) %>%
    left_join(filter(samples,library_strategy=="RNA-Seq") %>% select(sample,title),
              by="sample",relationship="one-to-one") %>%
    mutate(group=rep(labels,each=2L),replicate=rep(1:2,5))
expected <- paste0("GSM50709",c(35:40,73:76))
if (!identical(libraries$sample,expected) || anyNA(libraries$title)) {
  print(libraries)
  stop("Check the archive order and GEO accession table")
}
print(libraries[c("sample","title","group")])

# 2. Read counts without converting gene labels into missing values.
# The '__' rows summarize alignment status. They are useful diagnostics
# but cannot contribute to the denominator of assigned gene counts.
read_counts <- function(member) {
  command <- paste("tar -xOf",shQuote(archive),shQuote(member),"| gzip -dc")
  d <- data.table::fread(cmd=command,header=FALSE,sep="\t",na.strings=NULL,
         col.names=c("name","count"),colClasses=c("character","integer"),data.table=FALSE)
  stopifnot(!anyDuplicated(d$name),all(d$count>=0L))
  d
}
original <- setNames(lapply(libraries$file,read_counts),libraries$sample)
discarded <- bind_rows(lapply(original,function(d) filter(d,startsWith(name,"__"))),.id="sample")
counts <- lapply(original,function(d) filter(d,!startsWith(name,"__")))
symbols <- sort(unique(unlist(lapply(counts,"[[","name"),use.names=FALSE)),method="radix")
raw <- vapply(counts,function(d) d$count[match(symbols,d$name)],integer(length(symbols)))
rownames(raw) <- symbols
libraries$assigned <- colSums(raw,na.rm=TRUE)
libraries$absent <- colSums(is.na(raw))
stopifnot(all(libraries$assigned>0))
print(libraries[c("sample","assigned","absent")])
write_precise(libraries,file.path(tables,"RNA_libraries.tsv"))
write_precise(discarded,file.path(tables,"RNA_discarded.tsv"))
write_precise(data.frame(name=symbols,raw),file.path(tables,"pc_counts.tsv.gz"))

# 3. An absent gene remains missing, even if its partner library
# reports zero. All group summaries require both libraries. Inspect
# both the mean and the smaller value before calling a gene active.
cpm <- sweep(raw,2,libraries$assigned,"/")*1e6
ranks <- cor(log2(cpm+1),method="spearman",use="pairwise.complete.obs")
print(round(ranks,2))
write_precise(data.frame(sample=rownames(ranks),ranks),file.path(tables,"replicate_ranks.tsv"))
adult <- cpm[,libraries$group=="pc56",drop=FALSE]
print(adult[intersect(c("Tet1","Tet2","Tet3","Calb1","Grid2","Fbxw11"),symbols), ])
expression <- data.frame(name=symbols,cpm,row.names=NULL)
for (group in labels) {
  pair <- cpm[,libraries$group==group,drop=FALSE]
  expression[[group]] <- rowMeans(pair)
  expression[[paste0(group,"_min")]] <- pmin(pair[,1],pair[,2])
}
expression <- expression %>% mutate(
    pc_flox_diff=log2((pcTK+offset)/(pcFL+offset)),
    pc_develop=log2((pc56+offset)/(pc7+offset)))

# 4. Supplement 3 reports different estimates. Keep its original
# symbol as a key and its adjusted p separately from the CPM contrast.
# The earlier request for Maco1 failed during display because only
# the supplement contains that symbol. Do not assign it a zero.
published <- as.data.frame(readxl::read_excel(supplement,na=c("NA",""))) %>%
     transmute(name=SYMBOL,supp3_lfc=log2FoldChange,supp3_fdr=padj)
stopifnot(!anyDuplicated(published$name))
unmatched <- bind_rows(supplement_only=anti_join(published,expression,by="name"),
   counts_only=anti_join(expression,published,by="name") %>% select(name),.id="reason")
print(filter(unmatched,name=="Maco1"))
result <- left_join(expression,published,by="name",relationship="one-to-one")
print(result %>% filter(name %in% c("Calb1","Fbxw11","Grid2")) %>%
      select(name,pc7,pc56,pcTK,pcFL,pc_flox_diff,supp3_lfc))
matched <- filter(result,is.finite(pc_flox_diff),is.finite(supp3_lfc))
agreement <- data.frame(published=nrow(published),positive=sum(published$supp3_lfc>0),
     negative=sum(published$supp3_lfc<0),with_both=nrow(matched),
     opposite_sign=sum(matched$pc_flox_diff*matched$supp3_lfc<0),
     rho=cor(matched$pc_flox_diff,matched$supp3_lfc,method="spearman"))
print(agreement)
write_precise(unmatched,file.path(tables,"publication_unmatched.tsv.gz"))
write_precise(agreement,file.path(tables,"RNA_agreement.tsv"))
write_precise(result,file.path(tables,"pc_rna.tsv.gz"))
cat(nrow(result),"symbols and",nrow(libraries),"libraries in",tables,"\n")
