# 29_gene_timing/section_29gt01_normal_transcripts.R
# Which normal postnatal TRAP measurements can be linked to the timing genes without a symbol guess?
# Unit    one mouse GeneID, its public Ensembl links and the mean CPM for each selected group
# Inputs  29f01 GSE223486 TRAP count file and retained mouse gene_info table
# Outputs 29_gene_timing/tables/ trap_scores.tsv.gz, unresolved mappings, unmapped counts and library totals
# From research/R in mariner_env run
# Rscript 29_gene_timing/section_29gt01_normal_transcripts.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_gene_timing/tables"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
root <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained")
counts <- fread(file.path(root,"polycomb/specificity/GSE223486_RNAseq_counts.csv.gz"))
ref <- fread(file.path(root,"rna/reference/Mus_musculus_gene_info.gz"),
             select=c("#tax_id","GeneID","Symbol","dbXrefs"),quote="")
design <- c(P7_Math1=4L,P7_Neurod1=5L,P21_Neurod1=5L)

# 29gt01.1  Use only one-to-one mouse Ensembl–GeneID links ----
# The source contains several mouse taxa. Extract every Ensembl
# cross-reference before testing uniqueness in both directions.
setnames(ref,"#tax_id","taxon")
print(ref[,.N,by=taxon])
mouse <- ref[taxon==10090L]
ids <- regmatches(mouse$dbXrefs,gregexpr("ENSMUSG[0-9]+",mouse$dbXrefs,perl=TRUE))
mapping <- unique(cbind(mouse[rep(seq_len(.N),lengths(ids)),.(GeneID,Symbol)],
                        ensembl=unlist(ids,use.names=FALSE)))
mapping[,copies_gene:=.N,by=GeneID]
mapping[,copies_ensembl:=.N,by=ensembl]
links <- mapping[copies_gene==1L & copies_ensembl==1L]
ambiguous <- mapping[copies_gene!=1L | copies_ensembl!=1L]
stopifnot(!anyDuplicated(counts$geneID),!anyDuplicated(links$GeneID),!anyDuplicated(links$ensembl))
write_precise(ambiguous,file.path(out,"trap_conflicting_links.tsv.gz"))
cat(nrow(links),"one-to-one links and",nrow(ambiguous),"ambiguous pairs\n")

# 29gt01.2  Normalize over all counted genes before the identifier join ----
# Each library supplies its own depth. Give the replicates in each
# normal reference group equal weight, retaining the unlogged CPM.
expression <- counts[,.(geneID)]
depths <- list()
for (group in names(design)) {
  columns <- names(counts)[startsWith(names(counts),paste0(group,"_TRAP_rep"))]
  values <- as.matrix(counts[,..columns])
  depth <- colSums(values)
  stopifnot(length(columns)==design[[group]],min(values)>=0,min(depth)>0)
  cpm <- sweep(values,2L,depth,"/")*1e6
  expression[,(group):=rowMeans(cpm)]
  depths[[group]] <- data.table(group=group,library=columns,fragments=depth)
}
i <- match(expression$geneID,links$GeneID)
unmatched <- expression[is.na(i)]
matched <- cbind(expression[!is.na(i)],links[i[!is.na(i)],.(GeneID,Symbol,ensembl)])
stopifnot(all(matched$geneID==matched$GeneID),!anyDuplicated(matched$ensembl))
print(head(matched,3L))
write_precise(matched,file.path(out,"trap_scores.tsv.gz"))
write_precise(unmatched,file.path(out,"trap_unmatched.tsv.gz"))
write_precise(rbindlist(depths),file.path(out,"trap_depths.tsv"))
cat(nrow(matched),"of",nrow(counts),"GeneIDs matched. Saved in",out,"\n")
