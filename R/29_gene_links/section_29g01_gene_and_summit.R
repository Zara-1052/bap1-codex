# 29_gene_links/section_29g01_gene_and_summit.R
# Which active H2AK119ub summits lie in a single coding gene with interpretable RNA?
# Unit    a summit at one unambiguous vM25 gene and one held-out RNA comparison
# Inputs  29d1 matched summits, 29b1–2 genes, 10e adult exon model, 11 workbook and column matches
# Outputs 29_gene_links/tables/ RNA crosswalk, inclusion decisions, full links and representatives
# From research/R in mariner_env run
# Rscript 29_gene_links/section_29g01_gene_and_summit.R

library(data.table)
setDTthreads(1L)
source("29_gene_links/gene_links.R")
out <- link_root
dir.create(out,showWarnings=FALSE,recursive=TRUE)
d <- matching_population("all")
all_genes <- landmark_set("genes","body","all",eligible_only=FALSE)
samples <- fread(file.path(book_root,"adult_workbook_te_library_matches.tsv"))
workbook <- read_genes(file.path(book_root,"adult_genes.tsv"))
adjusted <- te_by_id()

# 29g01.1  Connect individual RNA columns to their library numbers ----
# Three control libraries measure baseline. Four other control and
# mutant library numbers supply the test contrast. The excluded
# workbook symbols are worth inspecting before joining on name.
stopifnot(!anyDuplicated(all_genes$ensembl),all(samples$mutual_best),
           !anyDuplicated(samples$te_sample),!anyDuplicated(samples$workbook_sample))
map <- samples[match(rna_names,te_sample)]
stopifnot(identical(map$te_sample,rna_names))
map[,role:=rep(ifelse(1:7 %in% rna_fit,"baseline","test"),2)]
map[genotype=="mut" & role=="baseline",role:="unused"]
print(map[,.(te_sample,workbook_sample,genotype,role,age_days,sex)])
write_precise(map,file.path(out,"rna_libraries.tsv"))
ambiguous <- workbook[duplicated(gene_symbol) | duplicated(gene_symbol,fromLast=TRUE)]
wb <- unique_symbols(workbook)
z <- all_genes[clean & !ambiguous_symbol]
i <- match(z$name,wb$gene_symbol)
j <- match(z$ensembl,adjusted$gene_id_unversioned)
links <- z[,.(name,ensembl,chrom,start,end)]
links[,workbook:=!is.na(i)]
links[,exon:=!is.na(j)]
links[,multiple_workbook:=name %in% ambiguous$gene_symbol]
print(links[,.(genes=.N),by=.(workbook,exon,multiple_workbook)])
write_precise(links,file.path(out,"gene_assignment.tsv.gz"))

# 29g01.2  Keep the amplitude threshold on the original scale ----
# Mean baseline of at least 100 uses the workbook counts. Matching
# and held-out outcomes use the mean log2(1 + count) separately.
# A symbol join and the stable-ID exon fit are distinct checks.
counts <- as.matrix(wb[i,map$workbook_sample,with=FALSE])
logged <- signal_log(counts)
z[,gene_bp:=end-start]
z[,loglength:=log2(gene_bp)]
z[,wb_base:=ordered_mean(counts[,rna_fit])]
z[,wb_start:=ordered_mean(logged[,rna_fit])]
z[,wb_test_c:=ordered_mean(logged[,rna_held])]
z[,wb_test_m:=ordered_mean(logged[,7L+rna_held])]
z[,wb_test_d:=wb_test_m-wb_test_c]
z[,wb_d:=wb$log2FoldChange[i]]
z[,wb_fdr:=wb$padj[i]]
z[,te_d:=adjusted$log2FoldChange[j]]
z[,te_fdr:=adjusted$padj[j]]
library_fields <- paste0("wb_",rep(c("ctrl","mut"),each=7L),1:7)
z[,(library_fields):=as.data.table(logged)]

# 29g01.3  Count all overlapping gene bodies before excluding dirty intervals ----
# A summit overlapping two coding genes is ambiguous even if one
# gene fails the mask. Require a single hit first, then match to the
# clean, uniquely named set. Track full window and full peak separately.
point <- centered_region(d,0L)
multiplicity <- touching(point,all_genes)
pairs <- matches(point,z)
pairs <- pairs[multiplicity[i]==1L]
stopifnot(!anyDuplicated(pairs$i))
site <- d[pairs$i]
g <- z[pairs$j]
metadata <- c("ensembl","name","strand","tss","gene_bp","loglength","overlapping_gene","te_d","te_fdr",
              grep("^wb_",names(g),value=TRUE))
genes <- g[,gene_changes,with=FALSE]
setnames(genes,paste0("gene_",gene_changes))
q <- cbind(site,g[,..metadata],genes)
inside <- q$center>=g$start+2000L & q$center+2001L<=g$end
unambiguous <- touching(centered_region(q,2000L),all_genes)==1L
q[,strict_inside:=inside & unambiguous]
q[,pos:=abs(center-tss)/gene_bp]
q[,number:=.N,by=ensembl]
q[,same_peak:=start>=g$start & end<=g$end]
stopifnot(!anyDuplicated(names(q)),all(q$chrom==g$chrom),all(q$pos>=0 & q$pos<=1))
eligibility <- d[,.(landmark,chrom,center)]
eligibility[,body_hits:=multiplicity]
eligibility[,assigned:=landmark %in% q$landmark]
eligibility[,reason:=fcase(body_hits==0L,"outside",body_hits>1L,"multiple genes",
         !assigned,"mask or ambiguous symbol",default="assigned")]
print(eligibility[,.N,by=reason])
print(q[1:3,.(landmark,name,ensembl,pos,strict_inside,same_peak,number,wb_base,wb_test_d,te_d)])
write_precise(eligibility,file.path(out,"site_inclusion.tsv.gz"))
saveRDS(q,file.path(out,"linked_sites.rds"))

# 29g01.4  Pick one summit per gene without using the RNA outcome ----
# Adult control H3K27ac orders the candidates unless the rule
# explicitly uses P12. Break a tie by increasing summit coordinate.
report <- c("chrom","start","end","center","landmark","name","ensembl","strict_inside","same_peak","number",
       "wb_base","wb_start","wb_test_d","te_d","gene_bp","pos","Fold","me3_d","k36me2_d","k36me3_d",
       "ac_d","ub_d","pc_d")
for (scope in c("training","holdout","all")) {
  linked <- q[chrom %in% chromosome_set(scope)]
  representatives <- rbindlist(lapply(setNames(site_definitions,site_definitions),function(key)
    representative_sites(linked,key)[,.(landmark,ensembl,name,ac_c,e_ac_c,wb_base,strict_inside,number)]),
    idcol="definition")
  stopifnot(!anyDuplicated(representatives,by=c("definition","ensembl")))
  cat(scope,nrow(linked),"linked sites in",uniqueN(linked$ensembl),"genes\n")
  print(representatives[,.(n=.N),by=definition])
  prefix <- file.path(out,paste0("genelink_",scope,"_"))
  write_precise(linked[,..report],paste0(prefix,"sites.tsv.gz"))
  write_precise(representatives,paste0(prefix,"representatives.tsv.gz"))
}
cat("Saved single-gene links and RNA assignments in",out,"\n")
